/**
 * renderer.js
 * 半导体 AOI 明场干涉图样与辅助诊断图表渲染器
 *
 * 包含 4 个渲染模块：
 *   1. 主干涉视场（WebGL1/2 通用 GLSL ES 1.00 + 显式 VBO，含安全 Canvas 2D 回退）
 *      - 单色光：按绝对反射率 × 入射光强输出 0–255 纯线性灰度
 *      - 复色白光：按 D65 光谱积分输出真实 RGB 彩色
 *   2. 交互叠加层（自适应微米比例尺、测微十字丝、开口轮廓、拖拽卡尺、悬停探针）
 *   3. 薄膜纵向截面示意图（严格线性纵轴：全景 0–250μm / 开口 0–10μm）
 *   4. 径向绝对反射率分布曲线 R(x)（无归一化，纵轴自适应百分比缩放）
 */

(function (global) {
  'use strict';
  const NR = global.NewtonsRings;
  const {
    WHITE_LUT_SIZE,
    MAX_WHITE_H_NM,
    FIXED_STAGE_DIAMETER_UM,
    getSubstrateOptics,
    getEllipsoidParams,
    isParaxialFallback,
    wavelengthToRGB,
    getWhiteLightBundle,
    sampleWhiteBundle,
    evaluateAiryReflectance,
    evaluateIncoherentReflectance,
    evaluateFilmThickness,
  } = NR;

  const GEO_INDEX = { spherical: 0, ellipsoidal: 1, cylindrical: 2, saddle: 3, wedge: 4 };

  // =========================================================================
  // 1. WebGL1/2 通用着色器（GLSL ES 1.00，兼顾桌面与手机 GPU）
  // =========================================================================

  const VERT_SRC = `
attribute vec2 aPos;
void main() {
  gl_Position = vec4(aPos, 0.0, 1.0);
}
`;

  const FRAG_SRC = `
#ifdef GL_FRAGMENT_PRECISION_HIGH
precision highp float;
#else
precision mediump float;
#endif

uniform vec2 uResolution;
uniform float uUmPerPx;
uniform float uDiameter;
uniform float uWavelength;
uniform float uRefractiveIndex;
uniform float uRadiusR;
uniform float uAspectRatio;
uniform float uWedgeAngle;
uniform float uAngleRad;
uniform float uGapH0;
uniform int uGeometry;
uniform int uIsConvex;
uniform int uLightMode;
uniform int uUseParaxial;

// 三层吸收艾里模型参数与 AOI 曝光增益
uniform float uR01Mag;
uniform float uR01Sq;
uniform float uR12Mag;
uniform float uPhaseNum;
uniform float uPhaseDen;
uniform float uAlphaPerNm;
uniform float uROuter;
uniform float uIncidentGain;

// D65 白光吸收艾里 RGB 查找表（厚度 0..MAX_WHITE_H nm）
uniform vec3 uWhiteOuterSRGB;
uniform vec3 uWhiteMeanSRGB;
uniform sampler2D uWhiteLut;

const float PI = 3.14159265358979323846;
const float UM_TO_NM = 1000.0;
const float MAX_WHITE_H = ${MAX_WHITE_H_NM.toFixed(1)};

// 白光 RGB 在线性光强空间施加曝光增益，保持色相准确
vec3 scaleSRGBExposure(vec3 srgb, float gain) {
  vec3 lin = pow(max(srgb, vec3(0.0)), vec3(2.2)) * gain;
  return pow(clamp(lin, 0.0, 1.0), vec3(1.0 / 2.2));
}

// 计算椭球残胶半轴 (bx, by) 与峰值高度 hPeak（μm）
vec3 getEllipsoidInfo() {
  float halfD = uDiameter * 0.5;
  float Rum = uRadiusR * 1000.0;
  float ratio = max(0.3, uAspectRatio);
  if (ratio >= 1.0) {
    return vec3(halfD / sqrt(ratio), halfD, (halfD * halfD) / (2.0 * Rum * ratio));
  }
  return vec3(halfD, halfD * sqrt(ratio), (halfD * halfD) / (2.0 * Rum));
}

// 开口边界有符号像素距离（<0 位于开口内，>0 位于开口外厚胶区）
float footprintEdgePx(vec2 pUm) {
  float halfD = uDiameter * 0.5;
  if (uGeometry == 1) {
    float cosA = cos(uAngleRad);
    float sinA = sin(uAngleRad);
    float u = pUm.x * cosA + pUm.y * sinA;
    float v = -pUm.x * sinA + pUm.y * cosA;
    vec3 ell = getEllipsoidInfo();
    float rho = length(vec2(u / ell.x, v / ell.y));
    float gradNorm = length(vec2(u / (ell.x * ell.x), v / (ell.y * ell.y)));
    float distUm = (rho > 1e-5 && gradNorm > 1e-6) ? ((rho - 1.0) * rho / gradNorm) : -min(ell.x, ell.y);
    return distUm / uUmPerPx;
  }
  return (length(pUm) - halfD) / uUmPerPx;
}

// 计算开口内任意点的残胶厚度与空间梯度：vec3(hNm, dhdx, dhdy)
vec3 evalThickness(vec2 pUm) {
  float halfD = uDiameter * 0.5;
  float a2 = halfD * halfD;
  float cosA = cos(uAngleRad);
  float sinA = sin(uAngleRad);
  float u = pUm.x * cosA + pUm.y * sinA;
  float v = -pUm.x * sinA + pUm.y * cosA;
  float Rum = uRadiusR * 1000.0;

  if (uGeometry == 0) {
    float r2 = min(a2, dot(pUm, pUm));
    float sUm, sEdgeUm;
    vec2 ds;
    if (uUseParaxial == 1) {
      sUm = r2 / (2.0 * Rum); sEdgeUm = a2 / (2.0 * Rum); ds = pUm / Rum;
    } else {
      float root = sqrt(max(1e-6, Rum * Rum - r2));
      float rootEdge = sqrt(max(1e-6, Rum * Rum - a2));
      sUm = r2 / (Rum + root); sEdgeUm = a2 / (Rum + rootEdge); ds = pUm / root;
    }
    float signDir = (uIsConvex == 1) ? -1.0 : 1.0;
    float sagUm = (uIsConvex == 1) ? max(0.0, sEdgeUm - sUm) : sUm;
    return vec3(sagUm * UM_TO_NM + uGapH0, signDir * ds.x * UM_TO_NM, signDir * ds.y * UM_TO_NM);
  } else if (uGeometry == 1) {
    vec3 ell = getEllipsoidInfo();
    float rho2 = min(1.0, (u * u) / (ell.x * ell.x) + (v * v) / (ell.y * ell.y));
    float signDir = (uIsConvex == 1) ? -1.0 : 1.0;
    float sagUm = (uIsConvex == 1) ? (ell.z * (1.0 - rho2)) : (ell.z * rho2);
    float dhdu = signDir * (2.0 * ell.z * u / (ell.x * ell.x)) * UM_TO_NM;
    float dhdv = signDir * (2.0 * ell.z * v / (ell.y * ell.y)) * UM_TO_NM;
    return vec3(max(0.0, sagUm) * UM_TO_NM + uGapH0, dhdu * cosA - dhdv * sinA, dhdu * sinA + dhdv * cosA);
  } else if (uGeometry == 2) {
    float u2 = min(a2, u * u);
    float sUm, sEdgeUm, dsu;
    if (uUseParaxial == 1) {
      sUm = u2 / (2.0 * Rum); sEdgeUm = a2 / (2.0 * Rum); dsu = u / Rum;
    } else {
      float root = sqrt(max(1e-6, Rum * Rum - u2));
      float rootEdge = sqrt(max(1e-6, Rum * Rum - a2));
      sUm = u2 / (Rum + root); sEdgeUm = a2 / (Rum + rootEdge); dsu = u / root;
    }
    float signDir = (uIsConvex == 1) ? -1.0 : 1.0;
    float sagUm = (uIsConvex == 1) ? max(0.0, sEdgeUm - sUm) : sUm;
    float dhdu = signDir * dsu * UM_TO_NM;
    return vec3(sagUm * UM_TO_NM + uGapH0, dhdu * cosA, dhdu * sinA);
  } else if (uGeometry == 3) {
    float signDir = (uIsConvex == 1) ? 1.0 : -1.0;
    float sagUm = (a2 + signDir * (u * u - v * v)) / (2.0 * Rum);
    float dhdu = signDir * (u / Rum) * UM_TO_NM;
    float dhdv = -signDir * (v / Rum) * UM_TO_NM;
    return vec3(max(0.0, sagUm) * UM_TO_NM + uGapH0, dhdu * cosA - dhdv * sinA, dhdu * sinA + dhdv * cosA);
  } else {
    float tanA = tan(uWedgeAngle * 0.001);
    float distUm = (uIsConvex == 1) ? max(0.0, u + halfD) : max(0.0, halfD - u);
    float dhdu = ((uIsConvex == 1) ? 1.0 : -1.0) * tanA * UM_TO_NM;
    return vec3(distUm * tanA * UM_TO_NM + uGapH0, dhdu * cosA, dhdu * sinA);
  }
}

// 精确三层吸收相干艾里反射率
float airyReflAt(vec2 pUm) {
  float hNm = max(0.0, evalThickness(pUm).x);
  float beta = (4.0 * PI * uRefractiveIndex * hNm) / uWavelength;
  float rho = uR12Mag * exp(-uAlphaPerNm * hNm);
  float rho2 = rho * rho;
  float twoR01Rho = 2.0 * uR01Mag * rho;
  float num = uR01Sq + rho2 + twoR01Rho * cos(beta + uPhaseNum);
  float den = 1.0 + uR01Sq * rho2 + twoR01Rho * cos(beta + uPhaseDen);
  return clamp(num / max(1e-8, den), 0.0, 1.0);
}

// 含吸收非相干多反射均值（用于极密条纹抗锯齿收敛）
float incoherentReflAt(float hNm) {
  float R12t = (uR12Mag * uR12Mag) * exp(-2.0 * uAlphaPerNm * max(0.0, hNm));
  return clamp(uR01Sq + ((1.0 - uR01Sq) * (1.0 - uR01Sq) * R12t) / max(1e-8, 1.0 - uR01Sq * R12t), 0.0, 1.0);
}

vec3 evalWhiteTap(vec2 pUm) {
  float t = clamp(max(0.0, evalThickness(pUm).x) / MAX_WHITE_H, 0.0, 1.0);
  return texture2D(uWhiteLut, vec2(t, 0.5)).rgb;
}

void main() {
  vec2 pUm = (gl_FragCoord.xy - uResolution * 0.5) * uUmPerPx;
  float edgePx = footprintEdgePx(pUm);

  // 1) 开口外侧厚光刻胶区域（10–240 μm）：单色光同步 0–255 灰阶，白光同步 RGB 彩色
  vec3 outerBase = (uLightMode == 0)
    ? vec3(clamp(uROuter * uIncidentGain, 0.0, 1.0))
    : scaleSRGBExposure(uWhiteOuterSRGB, uIncidentGain);
  vec2 gridCoord = abs(fract(pUm * 0.05 + 0.5) - 0.5) / (0.05 * uUmPerPx);
  float gridLine = 1.0 - smoothstep(0.0, 1.25, min(gridCoord.x, gridCoord.y));
  vec3 bgCol = mix(outerBase, vec3(0.55), gridLine * 0.045);

  if (edgePx > 2.5) {
    gl_FragColor = vec4(bgCol, 1.0);
    return;
  }

  // 2) 开口内部残胶干涉区域（4-tap 旋转网格超采样 + 无旁瓣高斯 PSF 消除摩尔纹）
  vec3 filmColor;
  vec3 thC = evalThickness(pUm);
  if (uLightMode == 0) {
    float rExact = 0.25 * (
      airyReflAt(pUm + vec2(-0.375, -0.125) * uUmPerPx) +
      airyReflAt(pUm + vec2( 0.125, -0.375) * uUmPerPx) +
      airyReflAt(pUm + vec2( 0.375,  0.125) * uUmPerPx) +
      airyReflAt(pUm + vec2(-0.125,  0.375) * uUmPerPx)
    );
    float gx = (4.0 * PI * uRefractiveIndex * thC.y * uUmPerPx) / uWavelength;
    float gy = (4.0 * PI * uRefractiveIndex * thC.z * uUmPerPx) / uWavelength;
    float aa = exp(-0.5 * 0.22 * (gx * gx + gy * gy));
    float refl = mix(incoherentReflAt(thC.x), rExact, aa);
    filmColor = vec3(clamp(refl * uIncidentGain, 0.0, 1.0));
  } else {
    vec3 rgbWhite = 0.25 * (
      evalWhiteTap(pUm + vec2(-0.375, -0.125) * uUmPerPx) +
      evalWhiteTap(pUm + vec2( 0.125, -0.375) * uUmPerPx) +
      evalWhiteTap(pUm + vec2( 0.375,  0.125) * uUmPerPx) +
      evalWhiteTap(pUm + vec2(-0.125,  0.375) * uUmPerPx)
    );
    float opdGradPx = 2.0 * uRefractiveIndex * length(thC.yz) * uUmPerPx;
    float washout = smoothstep(140.0, 420.0, opdGradPx);
    filmColor = scaleSRGBExposure(mix(rgbWhite, uWhiteMeanSRGB, washout), uIncidentGain);
  }

  // 3) 开口垂直侧壁柔和抗锯齿边界与微弱侧壁阴影
  float insideMask = 1.0 - smoothstep(-0.75, 0.75, edgePx);
  float wallShadow = exp(-pow(edgePx / 0.85, 2.0)) * 0.32;
  gl_FragColor = vec4(mix(bgCol, filmColor, insideMask) * (1.0 - wallShadow), 1.0);
}
`;

  // =========================================================================
  // 2. 主渲染器类
  // =========================================================================

  class InterferogramRenderer {
    constructor(glCanvas, overlayCanvas, profileCanvas, intensityCanvas) {
      this.glCanvas = glCanvas;
      this.overlayCanvas = overlayCanvas;
      this.profileCanvas = profileCanvas;
      this.intensityCanvas = intensityCanvas;

      this.gl = null;
      this.program = null;
      this.uniforms = {};
      this.texWhite = null;
      this.uploadedWhiteKey = '';
      this.useWebGL = false;
      this.layout = { cssWidth: 600, cssHeight: 400, dpr: 1, umPerPxCss: 0.5 };

      this._initWebGL();
    }

    /** 初始化 WebGL2/WebGL1 上下文与显式全屏四边形 VBO；失败时安全替换为 2D 画布 */
    _initWebGL() {
      let acquired = false;
      try {
        const opts = { antialias: false, preserveDrawingBuffer: true, powerPreference: 'high-performance' };
        const gl = this.glCanvas.getContext('webgl2', opts)
          || this.glCanvas.getContext('webgl', opts)
          || this.glCanvas.getContext('experimental-webgl', opts);
        if (!gl) return;
        acquired = true;

        const vs = this._compileShader(gl, gl.VERTEX_SHADER, VERT_SRC);
        const fs = this._compileShader(gl, gl.FRAGMENT_SHADER, FRAG_SRC);
        if (!vs || !fs) { this._resetCanvasFor2DFallback(); return; }

        const prog = gl.createProgram();
        gl.attachShader(prog, vs);
        gl.attachShader(prog, fs);
        gl.linkProgram(prog);
        if (!gl.getProgramParameter(prog, gl.LINK_STATUS)) {
          console.warn('WebGL link error:', gl.getProgramInfoLog(prog));
          this._resetCanvasFor2DFallback();
          return;
        }

        // 绑定全屏四边形顶点缓冲（避免移动端 GPU 无属性 drawArrays 黑屏）
        const vbo = gl.createBuffer();
        gl.bindBuffer(gl.ARRAY_BUFFER, vbo);
        gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-1, -1, 1, -1, -1, 1, 1, 1]), gl.STATIC_DRAW);
        const aPosLoc = gl.getAttribLocation(prog, 'aPos');
        gl.enableVertexAttribArray(aPosLoc);
        gl.vertexAttribPointer(aPosLoc, 2, gl.FLOAT, false, 0, 0);

        this.gl = gl;
        this.program = prog;
        this.vbo = vbo;
        this.aPosLoc = aPosLoc;
        this.useWebGL = true;

        const uNames = [
          'uResolution', 'uUmPerPx', 'uDiameter', 'uWavelength', 'uRefractiveIndex',
          'uRadiusR', 'uAspectRatio', 'uWedgeAngle', 'uAngleRad', 'uGapH0',
          'uGeometry', 'uIsConvex', 'uLightMode', 'uUseParaxial',
          'uR01Mag', 'uR01Sq', 'uR12Mag', 'uPhaseNum', 'uPhaseDen',
          'uAlphaPerNm', 'uROuter', 'uIncidentGain',
          'uWhiteOuterSRGB', 'uWhiteMeanSRGB', 'uWhiteLut',
        ];
        for (let i = 0; i < uNames.length; i++) {
          this.uniforms[uNames[i]] = gl.getUniformLocation(prog, uNames[i]);
        }

        this.texWhite = gl.createTexture();
        gl.bindTexture(gl.TEXTURE_2D, this.texWhite);
        gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR);
        gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.LINEAR);
        gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE);
        gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
      } catch (err) {
        console.warn('WebGL unavailable, falling back to Canvas 2D:', err);
        this.useWebGL = false;
        if (acquired) this._resetCanvasFor2DFallback();
      }
    }

    /** 若 WebGL 上下文已锁定画布但编译失败，替换全新 <canvas> 以保证 2D 上下文可用 */
    _resetCanvasFor2DFallback() {
      this.useWebGL = false;
      this.gl = null;
      const old = this.glCanvas;
      if (!old || !old.parentNode) return;
      const fresh = document.createElement('canvas');
      fresh.id = old.id;
      fresh.setAttribute('aria-label', old.getAttribute('aria-label') || '');
      old.parentNode.replaceChild(fresh, old);
      this.glCanvas = fresh;
    }

    _compileShader(gl, type, src) {
      const shader = gl.createShader(type);
      gl.shaderSource(shader, src);
      gl.compileShader(shader);
      if (!gl.getShaderParameter(shader, gl.COMPILE_STATUS)) {
        console.warn('Shader compile error:', gl.getShaderInfoLog(shader));
        return null;
      }
      return shader;
    }

    /** 同步所有画布的高 DPI 像素尺寸与物理缩放比例 (μm/px) */
    resize(params) {
      const dpr = Math.min(window.devicePixelRatio || 1, 2);
      const rect = this.glCanvas.parentElement.getBoundingClientRect();
      const cssW = Math.max(240, Math.round(rect.width));
      const cssH = Math.max(240, Math.round(rect.height));
      const pxW = Math.round(cssW * dpr);
      const pxH = Math.round(cssH * dpr);

      for (const c of [this.glCanvas, this.overlayCanvas]) {
        if (c.width !== pxW || c.height !== pxH) { c.width = pxW; c.height = pxH; }
      }

      const stageUm = params.fitMode === 'fixed' ? FIXED_STAGE_DIAMETER_UM : params.diameter * 1.18;
      const umPerPxCss = stageUm / (Math.min(cssW, cssH) * 0.90);
      this.layout = { cssWidth: cssW, cssHeight: cssH, pxWidth: pxW, pxHeight: pxH, dpr, umPerPxCss, umPerPxDevice: umPerPxCss / dpr };

      for (const c of [this.profileCanvas, this.intensityCanvas]) {
        const r = c.parentElement.getBoundingClientRect();
        const w = Math.max(180, Math.round(r.width * dpr));
        const h = Math.max(120, Math.round(r.height * dpr));
        if (c.width !== w || c.height !== h) { c.width = w; c.height = h; }
      }
    }

    cssToPhysical(cssX, cssY) {
      const { cssWidth, cssHeight, umPerPxCss } = this.layout;
      return { xUm: (cssX - cssWidth * 0.5) * umPerPxCss, yUm: (cssHeight * 0.5 - cssY) * umPerPxCss };
    }

    physicalToCss(xUm, yUm) {
      const { cssWidth, cssHeight, umPerPxCss } = this.layout;
      return { x: cssWidth * 0.5 + xUm / umPerPxCss, y: cssHeight * 0.5 - yUm / umPerPxCss };
    }

    /** 统一触发全部 4 个视图的重绘 */
    renderAll(params, interactionState) {
      this.resize(params);
      if (this.useWebGL) this._renderWebGL(params);
      else this._renderCanvas2DFallback(params);
      this._renderOverlay(params, interactionState);
      this._renderCrossSection(params);
      this._renderReflectanceCurve(params, interactionState);
    }

    // -----------------------------------------------------------------------
    // 2.1 主干涉视场渲染（WebGL GPU 加速 + Canvas 2D 回退）
    // -----------------------------------------------------------------------

    _renderWebGL(params) {
      const gl = this.gl;
      const { pxWidth, pxHeight, umPerPxDevice } = this.layout;
      gl.viewport(0, 0, pxWidth, pxHeight);
      gl.useProgram(this.program);

      const sub = getSubstrateOptics(params);
      const wb = getWhiteLightBundle(params.refractiveIndex, params.substrate, params.absorptionPct, params.outerThickness);
      const u = this.uniforms;

      // 仅在白光缓存键变化时重新上传 1D 光谱查找表纹理
      if (this.uploadedWhiteKey !== wb.key) {
        gl.activeTexture(gl.TEXTURE0);
        gl.bindTexture(gl.TEXTURE_2D, this.texWhite);
        gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, WHITE_LUT_SIZE, 1, 0, gl.RGBA, gl.UNSIGNED_BYTE, wb.lut);
        this.uploadedWhiteKey = wb.key;
      }

      gl.uniform2f(u.uResolution, pxWidth, pxHeight);
      gl.uniform1f(u.uUmPerPx, umPerPxDevice);
      gl.uniform1f(u.uDiameter, params.diameter);
      gl.uniform1f(u.uWavelength, params.wavelength);
      gl.uniform1f(u.uRefractiveIndex, params.refractiveIndex);
      gl.uniform1f(u.uRadiusR, params.radiusR);
      gl.uniform1f(u.uAspectRatio, params.aspectRatio);
      gl.uniform1f(u.uWedgeAngle, params.wedgeAngle);
      gl.uniform1f(u.uAngleRad, (params.angleDeg * Math.PI) / 180);
      gl.uniform1f(u.uGapH0, params.gapH0);

      gl.uniform1i(u.uGeometry, GEO_INDEX[params.geometry] !== undefined ? GEO_INDEX[params.geometry] : 0);
      gl.uniform1i(u.uIsConvex, params.profileDir !== 'concave' ? 1 : 0);
      gl.uniform1i(u.uLightMode, params.lightMode === 'white' ? 1 : 0);
      gl.uniform1i(u.uUseParaxial, isParaxialFallback(params) ? 1 : 0);

      gl.uniform1f(u.uR01Mag, sub.r01Mag);
      gl.uniform1f(u.uR01Sq, sub.R01);
      gl.uniform1f(u.uR12Mag, sub.r12Mag);
      gl.uniform1f(u.uPhaseNum, sub.phaseNum);
      gl.uniform1f(u.uPhaseDen, sub.phaseDen);
      gl.uniform1f(u.uAlphaPerNm, sub.alphaPerNm);
      gl.uniform1f(u.uROuter, sub.rOuterMono);
      gl.uniform1f(u.uIncidentGain, params.incidentIntensity || 1.0);
      gl.uniform3f(u.uWhiteOuterSRGB, wb.outerSRGB[0], wb.outerSRGB[1], wb.outerSRGB[2]);
      gl.uniform3f(u.uWhiteMeanSRGB, wb.meanSRGB[0], wb.meanSRGB[1], wb.meanSRGB[2]);

      gl.activeTexture(gl.TEXTURE0);
      gl.bindTexture(gl.TEXTURE_2D, this.texWhite);
      gl.uniform1i(u.uWhiteLut, 0);

      gl.bindBuffer(gl.ARRAY_BUFFER, this.vbo);
      gl.enableVertexAttribArray(this.aPosLoc);
      gl.vertexAttribPointer(this.aPosLoc, 2, gl.FLOAT, false, 0, 0);
      gl.drawArrays(gl.TRIANGLE_STRIP, 0, 4);
    }

    _renderCanvas2DFallback(params) {
      const ctx = this.glCanvas.getContext('2d');
      if (!ctx) return;
      const { pxWidth: w, pxHeight: h, umPerPxDevice } = this.layout;
      const img = ctx.createImageData(w, h);
      const data = img.data;
      const sub = getSubstrateOptics(params);
      const wb = getWhiteLightBundle(params.refractiveIndex, params.substrate, params.absorptionPct, params.outerThickness);
      const isWhite = params.lightMode === 'white';
      const gain = params.incidentIntensity || 1.0;
      const cx = w * 0.5, cy = h * 0.5;
      const kPhase = (4 * Math.PI * params.refractiveIndex) / params.wavelength;
      const scaleCh = (c255) => Math.round(Math.pow(Math.min(1, Math.max(0, Math.pow(Math.max(0, c255 / 255), 2.2) * gain)), 1 / 2.2) * 255);

      const extMono = Math.round(Math.max(0, Math.min(1, sub.rOuterMono * gain)) * 255);
      const extRGB = isWhite
        ? [scaleCh(wb.outerSRGB[0] * 255), scaleCh(wb.outerSRGB[1] * 255), scaleCh(wb.outerSRGB[2] * 255)]
        : [extMono, extMono, extMono];

      for (let py = 0; py < h; py++) {
        const yUm = (cy - py) * umPerPxDevice;
        for (let px = 0; px < w; px++) {
          const xUm = (px - cx) * umPerPxDevice;
          const idx = (py * w + px) * 4;
          const th = evaluateFilmThickness(xUm, yUm, params);

          if (!th.inside) {
            data[idx] = extRGB[0]; data[idx + 1] = extRGB[1]; data[idx + 2] = extRGB[2]; data[idx + 3] = 255;
          } else if (!isWhite) {
            const rExact = evaluateAiryReflectance(th.hNm, params.refractiveIndex, params.wavelength, sub);
            const gx = kPhase * th.dhdx * umPerPxDevice;
            const gy = kPhase * th.dhdy * umPerPxDevice;
            const aa = Math.exp(-0.5 * 0.22 * (gx * gx + gy * gy));
            const rLocalMean = evaluateIncoherentReflectance(th.hNm, sub);
            const g255 = Math.round(Math.max(0, Math.min(1, (rLocalMean + (rExact - rLocalMean) * aa) * gain)) * 255);
            data[idx] = g255; data[idx + 1] = g255; data[idx + 2] = g255; data[idx + 3] = 255;
          } else {
            const s = sampleWhiteBundle(th.hNm, params.refractiveIndex, params.substrate, params.absorptionPct, params.outerThickness);
            data[idx] = scaleCh(s.r); data[idx + 1] = scaleCh(s.g); data[idx + 2] = scaleCh(s.b); data[idx + 3] = 255;
          }
        }
      }
      ctx.putImageData(img, 0, 0);
    }

    // -----------------------------------------------------------------------
    // 2.2 视场测微叠加层（十字丝、开口虚线框、比例尺、卡尺、探针光标）
    // -----------------------------------------------------------------------

    _renderOverlay(params, interaction) {
      const ctx = this.overlayCanvas.getContext('2d');
      const { cssWidth: w, cssHeight: h, dpr, umPerPxCss } = this.layout;
      ctx.save();
      ctx.scale(dpr, dpr);
      ctx.clearRect(0, 0, w, h);

      const cx = w * 0.5, cy = h * 0.5;
      const radiusPx = (params.diameter * 0.5) / umPerPxCss;

      // 1) 自适应微米测微十字丝
      if (params.showReticle) {
        ctx.save();
        ctx.strokeStyle = 'rgba(255, 255, 255, 0.26)';
        ctx.lineWidth = 1;
        const ext = radiusPx + 14;
        ctx.beginPath();
        ctx.moveTo(cx - ext, cy); ctx.lineTo(cx + ext, cy);
        ctx.moveTo(cx, cy - ext); ctx.lineTo(cx, cy + ext);
        ctx.stroke();

        const minorStepUm = [1, 2, 5, 10, 20, 50].find((s) => s / umPerPxCss >= 12) || 10;
        const maxSteps = Math.floor((params.diameter * 0.5) / minorStepUm);
        for (let i = -maxSteps; i <= maxSteps; i++) {
          if (i === 0) continue;
          const off = (i * minorStepUm) / umPerPxCss;
          const len = i % 5 === 0 ? 6 : 3.5;
          ctx.strokeStyle = i % 5 === 0 ? 'rgba(255, 255, 255, 0.52)' : 'rgba(255, 255, 255, 0.28)';
          ctx.beginPath();
          ctx.moveTo(cx + off, cy - len); ctx.lineTo(cx + off, cy + len);
          ctx.moveTo(cx - len, cy + off); ctx.lineTo(cx + len, cy + off);
          ctx.stroke();
        }
        ctx.restore();
      }

      // 2) 开口边缘轮廓虚线与直径标注胶囊
      ctx.save();
      ctx.strokeStyle = 'rgba(248, 250, 252, 0.42)';
      ctx.setLineDash([4, 4]);
      ctx.lineWidth = 1;
      if (params.geometry === 'ellipsoidal') {
        const { bx, by } = getEllipsoidParams(params);
        ctx.save();
        ctx.translate(cx, cy);
        ctx.rotate(-(params.angleDeg * Math.PI) / 180);
        ctx.beginPath();
        ctx.ellipse(0, 0, bx / umPerPxCss, by / umPerPxCss, 0, 0, Math.PI * 2);
        ctx.stroke();
        ctx.restore();
      } else {
        ctx.beginPath();
        ctx.arc(cx, cy, radiusPx + 0.5, 0, Math.PI * 2);
        ctx.stroke();
      }
      ctx.setLineDash([]);

      const labelY = Math.max(22, cy - radiusPx - 14);
      const dimLabel = `⌀ D = ${Math.round(params.diameter)} μm`;
      ctx.font = '600 11px "Cascadia Code", Consolas, monospace';
      const tw = ctx.measureText(dimLabel).width;
      ctx.fillStyle = 'rgba(7, 11, 19, 0.72)';
      this._roundRect(ctx, cx - tw * 0.5 - 7, labelY - 11, tw + 14, 17, 5);
      ctx.fill();
      ctx.textAlign = 'center';
      ctx.fillStyle = '#e2e8f0';
      ctx.fillText(dimLabel, cx, labelY + 1);
      ctx.restore();

      // 3) 左上角自适应比例尺
      if (params.showScale) {
        const chosenUm = [1, 2, 5, 10, 20, 50, 100].find((c) => {
          const px = c / umPerPxCss;
          return px >= 56 && px <= 135;
        }) || 20;
        const barPx = chosenUm / umPerPxCss;
        const sx = 16, sy = 26;

        ctx.save();
        ctx.fillStyle = 'rgba(7, 11, 19, 0.78)';
        ctx.strokeStyle = 'rgba(148, 163, 184, 0.28)';
        ctx.lineWidth = 1;
        this._roundRect(ctx, sx - 6, sy - 16, barPx + 18, 32, 6);
        ctx.fill(); ctx.stroke();

        ctx.strokeStyle = '#f8fafc';
        ctx.lineWidth = 2;
        ctx.beginPath();
        ctx.moveTo(sx + 3, sy + 6); ctx.lineTo(sx + 3 + barPx, sy + 6);
        ctx.moveTo(sx + 3, sy + 2); ctx.lineTo(sx + 3, sy + 10);
        ctx.moveTo(sx + 3 + barPx, sy + 2); ctx.lineTo(sx + 3 + barPx, sy + 10);
        ctx.stroke();

        ctx.fillStyle = '#e2e8f0';
        ctx.font = '600 11px "Cascadia Code", Consolas, monospace';
        ctx.textAlign = 'center';
        ctx.fillText(`${chosenUm} μm`, sx + 3 + barPx * 0.5, sy - 3);
        ctx.restore();
      }

      // 4) 鼠标拖拽测微卡尺
      if (interaction && interaction.caliperStart && interaction.caliperEnd) {
        const p1 = this.physicalToCss(interaction.caliperStart.xUm, interaction.caliperStart.yUm);
        const p2 = this.physicalToCss(interaction.caliperEnd.xUm, interaction.caliperEnd.yUm);
        const distUm = Math.hypot(
          interaction.caliperEnd.xUm - interaction.caliperStart.xUm,
          interaction.caliperEnd.yUm - interaction.caliperStart.yUm
        );

        ctx.save();
        ctx.strokeStyle = '#38bdf8';
        ctx.lineWidth = 1.75;
        ctx.beginPath(); ctx.moveTo(p1.x, p1.y); ctx.lineTo(p2.x, p2.y); ctx.stroke();
        for (const pt of [p1, p2]) {
          ctx.fillStyle = '#38bdf8'; ctx.strokeStyle = '#070b13'; ctx.lineWidth = 1.5;
          ctx.beginPath(); ctx.arc(pt.x, pt.y, 4, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
        }
        const mx = (p1.x + p2.x) * 0.5, my = (p1.y + p2.y) * 0.5 - 10;
        const label = `${distUm.toFixed(2)} μm`;
        ctx.font = '600 11.5px "Cascadia Code", Consolas, monospace';
        const ltw = ctx.measureText(label).width;
        ctx.fillStyle = 'rgba(7, 11, 19, 0.90)'; ctx.strokeStyle = 'rgba(56, 189, 248, 0.75)'; ctx.lineWidth = 1;
        this._roundRect(ctx, mx - ltw * 0.5 - 6, my - 11, ltw + 12, 18, 5);
        ctx.fill(); ctx.stroke();
        ctx.fillStyle = '#7dd3fc'; ctx.textAlign = 'center';
        ctx.fillText(label, mx, my + 2);
        ctx.restore();
      }

      // 5) 悬停探针光标
      if (interaction && interaction.hover) {
        const pt = this.physicalToCss(interaction.hover.xUm, interaction.hover.yUm);
        ctx.save();
        ctx.strokeStyle = 'rgba(15, 23, 42, 0.85)'; ctx.lineWidth = 2.5;
        ctx.beginPath(); ctx.arc(pt.x, pt.y, 6, 0, Math.PI * 2); ctx.stroke();
        ctx.strokeStyle = 'rgba(255, 255, 255, 0.95)'; ctx.lineWidth = 1.25;
        ctx.beginPath(); ctx.arc(pt.x, pt.y, 6, 0, Math.PI * 2); ctx.stroke();
        ctx.fillStyle = '#ffffff';
        ctx.beginPath(); ctx.arc(pt.x, pt.y, 2, 0, Math.PI * 2); ctx.fill();
        ctx.restore();
      }

      ctx.restore();
    }

    // -----------------------------------------------------------------------
    // 2.3 薄膜纵向截面示意图（全景固定 0–250μm / 开口局部横向随 D 缩放 + 纵向严格线性分档）
    // -----------------------------------------------------------------------

    _renderCrossSection(params) {
      const ctx = this.profileCanvas.getContext('2d');
      const dpr = this.layout.dpr;
      const w = this.profileCanvas.width / dpr;
      const h = this.profileCanvas.height / dpr;
      ctx.save();
      ctx.scale(dpr, dpr);
      ctx.clearRect(0, 0, w, h);

      const padL = 44, padR = 12, topY = 18, baseY = h - 26;
      const plotW = w - padL - padR, plotH = baseY - topY;
      const isZoom = params.crossScale === 'zoom';
      const hOuterUm = Math.max(10, Math.min(240, params.outerThickness || 50));
      const halfD = params.diameter * 0.5;

      // 1) 先沿 y=0（及正交 x=0）采样开口内残胶轮廓，用于确定局部视图的线性纵轴分档
      const spanHalf = params.geometry === 'ellipsoidal'
        ? Math.max(getEllipsoidParams(params).bx, getEllipsoidParams(params).by)
        : halfD;
      const ptsX = [], ptsY = [];
      let maxH = 0;
      const showOrtho = params.geometry === 'ellipsoidal' || params.geometry === 'saddle';
      for (let i = 0; i <= 180; i++) {
        const coord = -spanHalf + (i / 180) * (2 * spanHalf);
        const thX = evaluateFilmThickness(coord, 0, params);
        if (thX.inside) { ptsX.push({ coord, hUm: thX.hNm / 1000 }); if (thX.hNm > maxH) maxH = thX.hNm; }
        if (showOrtho) {
          const thY = evaluateFilmThickness(0, coord, params);
          if (thY.inside) { ptsY.push({ coord, hUm: thY.hNm / 1000 }); if (thY.hNm > maxH) maxH = thY.hNm; }
        }
      }

      // 2) 计算严格线性纵轴与横向视窗跨度：
      //    - 全景模式：固定 260 μm × 250 μm 全局比例参照
      //    - 开口局部：横向动态跟踪 ±1.35×spanHalf（开口始终占 ~74% 宽度），纵向按示波器式线性分档
      const maxHUm = maxH / 1000;
      const zoomTiers = [1, 2, 5, 10, 20, 50];
      const targetZoomY = Math.max(0.8, maxHUm * 1.18);
      const zoomYMax = zoomTiers.find((t) => t >= targetZoomY) || Math.ceil(targetZoomY / 10) * 10;

      const zoomBtn = document.getElementById('btn-cross-zoom');
      if (zoomBtn) zoomBtn.textContent = `开口 0–${zoomYMax}μm`;

      const yMaxUm = isZoom ? zoomYMax : 250.0;
      const xHalfSpan = isZoom ? Math.max(5.0, spanHalf * 1.35) : 130.0;
      const yToPx = (hUm) => baseY - (hUm / yMaxUm) * plotH;
      const xToPx = (xUm) => padL + plotW * 0.5 + (xUm / (2.0 * xHalfSpan)) * plotW;
      const outerTopY = yToPx(hOuterUm);

      // 3) 绘制严格线性纵轴网格与刻度标签
      let tickValues;
      if (!isZoom) {
        tickValues = [0, 50, 100, 150, 200, 250];
      } else if (zoomYMax === 1) {
        tickValues = [0, 0.25, 0.5, 0.75, 1];
      } else if (zoomYMax === 2) {
        tickValues = [0, 0.5, 1, 1.5, 2];
      } else if (zoomYMax === 5) {
        tickValues = [0, 1, 2, 3, 4, 5];
      } else if (zoomYMax === 10) {
        tickValues = [0, 2, 4, 6, 8, 10];
      } else if (zoomYMax === 20) {
        tickValues = [0, 5, 10, 15, 20];
      } else if (zoomYMax === 50) {
        tickValues = [0, 10, 20, 30, 40, 50];
      } else {
        tickValues = [0, 0.25, 0.5, 0.75, 1].map((f) => Number((f * zoomYMax).toFixed(1)));
      }

      ctx.strokeStyle = 'rgba(148, 163, 184, 0.14)';
      ctx.fillStyle = '#64748b';
      ctx.font = '500 9px "Cascadia Code", Consolas, monospace';
      ctx.textAlign = 'right';
      ctx.lineWidth = 1;
      for (const tv of tickValues) {
        const ty = yToPx(tv);
        if (tv > 0) { ctx.beginPath(); ctx.moveTo(padL, ty); ctx.lineTo(padL + plotW, ty); ctx.stroke(); }
        ctx.fillText(tv === 0 ? '0' : `${tv}μm`, padL - 5, ty + 3);
      }

      const xWallL = xToPx(ptsX.length >= 2 ? ptsX[0].coord : -halfD);
      const xWallR = xToPx(ptsX.length >= 2 ? ptsX[ptsX.length - 1].coord : halfD);
      const accent = params.lightMode === 'white' ? '#f8fafc' : wavelengthToRGB(params.wavelength).hex;

      // 4) 裁切到绘图区，绘制外围厚胶（垂直侧壁）与开口内残胶实体
      ctx.save();
      ctx.beginPath(); ctx.rect(padL, topY, plotW, plotH); ctx.clip();

      const absBoost = Math.min(0.32, ((params.absorptionPct || 0) / 100) * 0.65);
      const wallTopDraw = Math.max(topY - 2, outerTopY);
      const leftW = Math.max(0, xWallL - padL);
      const rightW = Math.max(0, padL + plotW - xWallR);

      const wallGrad = ctx.createLinearGradient(0, Math.max(topY, outerTopY), 0, baseY);
      wallGrad.addColorStop(0, `rgba(56, 189, 248, ${(0.34 + absBoost).toFixed(3)})`);
      wallGrad.addColorStop(1, `rgba(30, 64, 175, ${(0.20 + absBoost * 0.9).toFixed(3)})`);
      ctx.fillStyle = wallGrad;
      if (leftW > 0.5) ctx.fillRect(padL, wallTopDraw, leftW, baseY - wallTopDraw);
      if (rightW > 0.5) ctx.fillRect(xWallR, wallTopDraw, rightW, baseY - wallTopDraw);

      // 外围厚胶 45° 斜线剖面填充
      ctx.save();
      ctx.beginPath();
      if (leftW > 0.5) ctx.rect(padL, wallTopDraw, leftW, baseY - wallTopDraw);
      if (rightW > 0.5) ctx.rect(xWallR, wallTopDraw, rightW, baseY - wallTopDraw);
      ctx.clip();
      ctx.strokeStyle = 'rgba(186, 230, 253, 0.14)'; ctx.lineWidth = 1;
      for (let sx = padL - plotH; sx < padL + plotW + plotH; sx += 9) {
        ctx.beginPath(); ctx.moveTo(sx, baseY); ctx.lineTo(sx + plotH, topY); ctx.stroke();
      }
      ctx.restore();

      // 外围厚胶顶面与垂直侧壁轮廓线（若局部视窗下 H_out 超出纵轴，顶部绘虚线截断提示）
      ctx.strokeStyle = 'rgba(125, 211, 252, 0.88)'; ctx.lineWidth = 1.6;
      ctx.beginPath();
      ctx.moveTo(padL, outerTopY); ctx.lineTo(xWallL, outerTopY); ctx.lineTo(xWallL, baseY);
      ctx.moveTo(padL + plotW, outerTopY); ctx.lineTo(xWallR, outerTopY); ctx.lineTo(xWallR, baseY);
      ctx.stroke();

      if (hOuterUm > yMaxUm) {
        ctx.save();
        ctx.strokeStyle = 'rgba(125, 211, 252, 0.72)'; ctx.setLineDash([4, 3]); ctx.lineWidth = 1.25;
        ctx.beginPath();
        if (leftW > 0.5) { ctx.moveTo(padL, topY + 1); ctx.lineTo(xWallL, topY + 1); }
        if (rightW > 0.5) { ctx.moveTo(xWallR, topY + 1); ctx.lineTo(padL + plotW, topY + 1); }
        ctx.stroke();
        ctx.restore();
      }

      // 开口内残胶实体与顶面轮廓
      if (ptsX.length >= 2) {
        const fillGrad = ctx.createLinearGradient(0, topY, 0, baseY);
        fillGrad.addColorStop(0, `rgba(56, 189, 248, ${(0.38 + absBoost).toFixed(3)})`);
        fillGrad.addColorStop(1, `rgba(56, 189, 248, ${(0.20 + absBoost * 0.7).toFixed(3)})`);
        ctx.beginPath();
        ctx.moveTo(xToPx(ptsX[0].coord), baseY);
        for (const p of ptsX) ctx.lineTo(xToPx(p.coord), yToPx(p.hUm));
        ctx.lineTo(xToPx(ptsX[ptsX.length - 1].coord), baseY);
        ctx.closePath();
        ctx.fillStyle = fillGrad; ctx.fill();

        ctx.strokeStyle = accent; ctx.lineWidth = 2;
        ctx.beginPath();
        ptsX.forEach((p, i) => (i === 0 ? ctx.moveTo(xToPx(p.coord), yToPx(p.hUm)) : ctx.lineTo(xToPx(p.coord), yToPx(p.hUm))));
        ctx.stroke();
      }
      if (showOrtho && ptsY.length >= 2) {
        ctx.save();
        ctx.strokeStyle = 'rgba(125, 211, 252, 0.85)'; ctx.setLineDash([4, 3]); ctx.lineWidth = 1.5;
        ctx.beginPath();
        ptsY.forEach((p, i) => (i === 0 ? ctx.moveTo(xToPx(p.coord), yToPx(p.hUm)) : ctx.lineTo(xToPx(p.coord), yToPx(p.hUm))));
        ctx.stroke();
        ctx.restore();
      }
      ctx.restore(); // 结束绘图区裁切

      // 5) 开口上方垂直入射光箭头
      ctx.save();
      ctx.strokeStyle = 'rgba(226, 232, 240, 0.28)'; ctx.fillStyle = 'rgba(226, 232, 240, 0.34)'; ctx.lineWidth = 1;
      const openW = xWallR - xWallL;
      for (const f of openW > 54 ? [0.25, 0.5, 0.75] : [0.5]) {
        const ax = xWallL + openW * f;
        ctx.beginPath(); ctx.moveTo(ax, topY + 2); ctx.lineTo(ax, topY + 13); ctx.stroke();
        ctx.beginPath(); ctx.moveTo(ax - 2.2, topY + 9.5); ctx.lineTo(ax + 2.2, topY + 9.5); ctx.lineTo(ax, topY + 14); ctx.closePath(); ctx.fill();
      }
      ctx.restore();

      // 6) 底部晶圆基底与文字标注（局部模式下同步显示横向视野跨度）
      const sub = getSubstrateOptics(params);
      const mat = sub.material;
      const plateGrad = ctx.createLinearGradient(0, baseY, 0, h);
      plateGrad.addColorStop(0, mat.plateTop); plateGrad.addColorStop(1, mat.plateBottom);
      ctx.fillStyle = plateGrad; ctx.fillRect(padL, baseY, plotW, h - baseY - 2);
      ctx.strokeStyle = mat.plateBorder; ctx.lineWidth = 1.75;
      ctx.beginPath(); ctx.moveTo(padL, baseY); ctx.lineTo(padL + plotW, baseY); ctx.stroke();

      ctx.font = '500 9.5px "Segoe UI", "PingFang SC", sans-serif';
      ctx.fillStyle = '#e2e8f0'; ctx.textAlign = 'center';
      const spanTag = isZoom ? ` · 视野 ±${xHalfSpan.toFixed(1)}μm` : '';
      ctx.fillText(`${mat.name}基底 (${mat.formula}, nₛ=${sub.indexStr}) · 开口 D=${Math.round(params.diameter)}μm${spanTag}`, padL + plotW * 0.5, h - 7);

      ctx.font = '500 9.5px "Cascadia Code", Consolas, monospace';
      ctx.textAlign = 'left'; ctx.fillStyle = '#7dd3fc';
      ctx.fillText(hOuterUm > yMaxUm ? `外围厚胶 H=${hOuterUm.toFixed(1)}μm ↑` : `外围厚胶 H=${hOuterUm.toFixed(1)}μm`, padL + 3, 11);
      ctx.textAlign = 'right'; ctx.fillStyle = '#cbd5e1';
      ctx.fillText(
        params.gapH0 > 0 ? `残胶 hₘₐₓ=${maxHUm.toFixed(2)}μm (h₀=${Math.round(params.gapH0)}nm)` : `残胶 hₘₐₓ=${maxHUm.toFixed(2)}μm`,
        padL + plotW, 11
      );
      ctx.restore();
    }

    // -----------------------------------------------------------------------
    // 2.4 径向绝对反射率分布曲线 R(x)（无归一化，纵轴自适应百分比缩放）
    // -----------------------------------------------------------------------

    _renderReflectanceCurve(params, interaction) {
      const ctx = this.intensityCanvas.getContext('2d');
      const dpr = this.layout.dpr;
      const w = this.intensityCanvas.width / dpr;
      const h = this.intensityCanvas.height / dpr;
      ctx.save();
      ctx.scale(dpr, dpr);
      ctx.clearRect(0, 0, w, h);

      const padL = 42, padR = 14, padT = 18, padB = 24;
      const plotW = w - padL - padR, plotH = h - padT - padB;
      const halfD = params.diameter * 0.5;
      const halfSpan = halfD * 1.35; // 两侧各留 35% 展示外围厚胶平台
      const fullSpan = halfSpan * 2.0;
      const samples = Math.min(480, Math.max(240, Math.round(plotW * 1.5)));
      const stepUm = fullSpan / samples;

      const isWhite = params.lightMode === 'white';
      const sub = getSubstrateOptics(params);
      const wb = getWhiteLightBundle(params.refractiveIndex, params.substrate, params.absorptionPct, params.outerThickness);
      const kPhase = (4 * Math.PI * params.refractiveIndex) / params.wavelength;
      const outerR = isWhite ? wb.outerPhotopicR : sub.rOuterMono;
      const outerCol = wb.outerSRGB.map((c) => Math.round(c * 255));

      // 1) 沿 y=0 采样全跨度绝对反射率 R(x)
      const dataR = new Float32Array(samples + 1);
      const dataCol = isWhite ? new Array(samples + 1) : null;
      let minR = outerR, maxR = outerR;
      let openLeftX = -halfD, openRightX = halfD, foundOpen = false;

      for (let i = 0; i <= samples; i++) {
        const xUm = -halfSpan + (i / samples) * fullSpan;
        const th = evaluateFilmThickness(xUm, 0, params);
        let rVal;

        if (!th.inside) {
          rVal = outerR;
          if (isWhite) dataCol[i] = outerCol;
        } else {
          if (!foundOpen) { openLeftX = xUm; foundOpen = true; }
          openRightX = xUm;
          if (!isWhite) {
            const rExact = evaluateAiryReflectance(th.hNm, params.refractiveIndex, params.wavelength, sub);
            const gx = kPhase * th.dhdx * stepUm;
            const aa = Math.exp(-0.5 * 0.22 * gx * gx);
            const rMean = evaluateIncoherentReflectance(th.hNm, sub);
            rVal = rMean + (rExact - rMean) * aa;
          } else {
            const s = sampleWhiteBundle(th.hNm, params.refractiveIndex, params.substrate, params.absorptionPct, params.outerThickness);
            rVal = s.reflectance;
            dataCol[i] = [s.r, s.g, s.b];
          }
        }
        dataR[i] = rVal;
        if (rVal < minR) minR = rVal;
        if (rVal > maxR) maxR = rVal;
      }

      // 2) 自适应绝对百分比纵轴范围（平缓曲线保留至少 ±2% 视窗防除零）
      const rawSpan = maxR - minR;
      const padRVal = rawSpan < 0.015 ? 0.02 : Math.max(0.006, rawSpan * 0.16);
      let yMin = Math.max(0.0, minR - padRVal);
      let yMax = Math.min(1.0, maxR + padRVal);
      if (yMax - yMin < 0.01) { yMin = Math.max(0.0, outerR - 0.01); yMax = Math.min(1.0, outerR + 0.01); }

      const rToY = (rVal) => padT + (1.0 - (rVal - yMin) / Math.max(1e-6, yMax - yMin)) * plotH;
      const xToPx = (xUm) => padL + ((xUm + halfSpan) / fullSpan) * plotW;

      // 3) 绘制外围厚胶浅蓝底带、坐标网格、开口侧壁蓝虚线与外围参考虚线
      const pxOpenL = xToPx(openLeftX), pxOpenR = xToPx(openRightX);
      ctx.fillStyle = 'rgba(56, 189, 248, 0.06)';
      ctx.fillRect(padL, padT, Math.max(0, pxOpenL - padL), plotH);
      ctx.fillRect(pxOpenR, padT, Math.max(0, padL + plotW - pxOpenR), plotH);

      ctx.strokeStyle = 'rgba(148, 163, 184, 0.14)'; ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(padL, padT); ctx.lineTo(padL + plotW, padT);
      ctx.moveTo(padL, padT + plotH * 0.5); ctx.lineTo(padL + plotW, padT + plotH * 0.5);
      ctx.moveTo(padL, padT + plotH); ctx.lineTo(padL + plotW, padT + plotH);
      ctx.moveTo(padL + plotW * 0.5, padT); ctx.lineTo(padL + plotW * 0.5, padT + plotH);
      ctx.stroke();

      ctx.save();
      ctx.strokeStyle = 'rgba(125, 211, 252, 0.45)'; ctx.setLineDash([3, 3]); ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(pxOpenL, padT); ctx.lineTo(pxOpenL, padT + plotH);
      ctx.moveTo(pxOpenR, padT); ctx.lineTo(pxOpenR, padT + plotH);
      ctx.stroke();
      ctx.strokeStyle = 'rgba(248, 250, 252, 0.32)'; ctx.setLineDash([4, 3]);
      ctx.beginPath(); ctx.moveTo(padL, rToY(outerR)); ctx.lineTo(padL + plotW, rToY(outerR)); ctx.stroke();
      ctx.restore();

      // 4) 纵轴百分比刻度、横轴 μm 刻度与图例
      const fmtPct = (v) => ((yMax - yMin) < 0.08 ? `${(v * 100).toFixed(1)}%` : `${(v * 100).toFixed(0)}%`);
      ctx.font = '500 9.5px "Cascadia Code", Consolas, monospace';
      ctx.fillStyle = '#94a3b8'; ctx.textAlign = 'right';
      ctx.fillText(fmtPct(yMax), padL - 5, padT + 4);
      ctx.fillText(fmtPct((yMin + yMax) * 0.5), padL - 5, padT + plotH * 0.5 + 3);
      ctx.fillText(fmtPct(yMin), padL - 5, padT + plotH + 3);

      ctx.fillStyle = '#64748b'; ctx.textAlign = 'center';
      ctx.fillText(`-${Math.round(halfSpan)}`, padL, h - 7);
      ctx.fillText('0 μm', padL + plotW * 0.5, h - 7);
      ctx.fillText(`+${Math.round(halfSpan)}`, padL + plotW - 4, h - 7);

      const dnOut = Math.round(Math.min(1, outerR * (params.incidentIntensity || 1.0)) * 255);
      ctx.textAlign = 'left'; ctx.fillStyle = '#cbd5e1';
      ctx.fillText(`虚线: 外围厚胶 R_out=${(outerR * 100).toFixed(1)}% (DN ${dnOut}) · 蓝线: 开口侧壁`, padL + 3, 12);

      // 5) 绘制波形曲线（单色模式灰白渐变，白光模式光谱彩色填充）
      if (!isWhite) {
        const grad = ctx.createLinearGradient(0, padT, 0, padT + plotH);
        grad.addColorStop(0, 'rgba(226, 232, 240, 0.34)');
        grad.addColorStop(1, 'rgba(226, 232, 240, 0.03)');
        ctx.beginPath();
        ctx.moveTo(padL, padT + plotH);
        for (let i = 0; i <= samples; i++) ctx.lineTo(padL + (i / samples) * plotW, rToY(dataR[i]));
        ctx.lineTo(padL + plotW, padT + plotH);
        ctx.closePath();
        ctx.fillStyle = grad; ctx.fill();

        ctx.beginPath();
        for (let i = 0; i <= samples; i++) {
          const px = padL + (i / samples) * plotW, py = rToY(dataR[i]);
          if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
        }
        ctx.strokeStyle = '#f1f5f9'; ctx.lineWidth = 1.65; ctx.stroke();
      } else {
        ctx.beginPath();
        const barW = Math.max(1.2, plotW / samples + 0.4);
        for (let i = 0; i <= samples; i++) {
          const px = padL + (i / samples) * plotW, py = rToY(dataR[i]);
          const col = dataCol[i];
          ctx.fillStyle = `rgba(${col[0]}, ${col[1]}, ${col[2]}, 0.72)`;
          ctx.fillRect(px, py, barW, padT + plotH - py);
          if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
        }
        ctx.strokeStyle = 'rgba(255, 255, 255, 0.88)'; ctx.lineWidth = 1.3; ctx.stroke();
      }

      // 6) 同步主视场悬停 X 坐标竖虚线
      if (interaction && interaction.hover && Math.abs(interaction.hover.xUm) <= halfSpan) {
        const px = xToPx(interaction.hover.xUm);
        ctx.save();
        ctx.strokeStyle = 'rgba(255, 255, 255, 0.78)'; ctx.setLineDash([3, 3]); ctx.lineWidth = 1;
        ctx.beginPath(); ctx.moveTo(px, padT); ctx.lineTo(px, padT + plotH); ctx.stroke();
        ctx.restore();
      }
      ctx.restore();
    }

    _roundRect(ctx, x, y, w, h, r) {
      ctx.beginPath();
      ctx.moveTo(x + r, y); ctx.lineTo(x + w - r, y); ctx.quadraticCurveTo(x + w, y, x + w, y + r);
      ctx.lineTo(x + w, y + h - r); ctx.quadraticCurveTo(x + w, y + h, x + w - r, y + h);
      ctx.lineTo(x + r, y + h); ctx.quadraticCurveTo(x, y + h, x, y + h - r);
      ctx.lineTo(x, y + r); ctx.quadraticCurveTo(x, y, x + r, y);
      ctx.closePath();
    }

    /** 合并干涉主画布与测微叠加层，导出高分辨率 PNG */
    exportPNG(params) {
      const out = document.createElement('canvas');
      out.width = this.glCanvas.width;
      out.height = this.glCanvas.height;
      const ctx = out.getContext('2d');
      ctx.drawImage(this.glCanvas, 0, 0);
      ctx.drawImage(this.overlayCanvas, 0, 0);

      const link = document.createElement('a');
      const waveTag = params.lightMode === 'white' ? 'white' : `${params.wavelength}nm`;
      link.download = `aoi-photoresist-${params.substrate}-${params.geometry}-${waveTag}-D${Math.round(params.diameter)}um-n${params.refractiveIndex.toFixed(2)}.png`;
      link.href = out.toDataURL('image/png');
      link.click();
    }
  }

  NR.InterferogramRenderer = InterferogramRenderer;
})(window);
