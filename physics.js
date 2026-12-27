/**
 * physics.js
 * 半导体 AOI 明场厚光刻胶残胶牛顿环仿真 —— 物理与光学计算引擎
 *
 * 物理膜系结构（光自上方空气垂直入射）：
 *   第 0 层（入射介质）：空气，n₀ = 1.00
 *   第 1 层（薄膜介质）：光刻胶 / 残胶层，复折射率 ñ_f = n_f + i·k_f，厚度 h(x, y)
 *   第 2 层（晶圆基底）：硅 / 氧化硅 / 铜 / 钛 / 氮化硅，色散复折射率 ñ_s(λ) = n_s + i·k_s
 *   开口外侧（|r| > D/2）：垂直侧壁外围厚光刻胶层，厚度 H_out ∈ [10, 240] μm
 *
 * 内部单位约定：
 *   - 空间坐标 (x, y, r)、开口直径 D、外围厚胶 H_out：微米 (μm)
 *   - 波长 λ、残胶厚度 h(x, y)、底膜厚度 h₀：纳米 (nm)
 *   - 曲率半径 R：毫米 (mm)（1 mm = 1000 μm）
 *   - 劈尖倾角 α：毫弧度 (mrad)
 */

(function (global) {
  'use strict';
  const NR = (global.NewtonsRings = global.NewtonsRings || {});

  // =========================================================================
  // 1. 常量配置、预设参数与晶圆基底色散光学数据库
  // =========================================================================

  /** 支持的 5 种残胶几何形貌定义 */
  const GEOMETRIES = {
    spherical: {
      id: 'spherical',
      name: '球面（球冠残胶）',
      shortName: '球面',
      english: 'Spherical Cap',
      patternDesc: '球冠液滴状残胶，呈现经典内疏外密同心圆环',
      formulaConvex: 'h(r) = √(R² − r²) − √(R² − (D/2)²) + h₀',
      formulaConcave: 'h(r) = R − √(R² − r²) + h₀',
      subParams: ['radiusR'],
    },
    ellipsoidal: {
      id: 'ellipsoidal',
      name: '椭球（椭圆残胶）',
      shortName: '椭球',
      english: 'Ellipsoidal Dome',
      patternDesc: '拉长椭圆残胶液滴，边缘光滑收薄，呈现同心椭圆环',
      formulaConvex: 'h(u,v) = Hₘₐₓ·(1 − u²/a² − v²/b²) + h₀',
      formulaConcave: 'h(u,v) = Hₘₐₓ·(u²/a² + v²/b²) + h₀',
      subParams: ['radiusR', 'aspectRatio', 'angleDeg'],
    },
    cylindrical: {
      id: 'cylindrical',
      name: '柱面（条状残胶）',
      shortName: '柱面',
      english: 'Cylindrical Ridge',
      patternDesc: '条状隆起残胶，呈现由中心向外逐渐变密的平行直条纹',
      formulaConvex: 'h(u) = √(R² − u²) − √(R² − (D/2)²) + h₀',
      formulaConcave: 'h(u) = R − √(R² − u²) + h₀',
      subParams: ['radiusR', 'angleDeg'],
    },
    saddle: {
      id: 'saddle',
      name: '马鞍面（双曲残胶）',
      shortName: '马鞍面',
      english: 'Hyperbolic Saddle',
      patternDesc: '双曲抛物面形貌残胶，呈现对称双曲线干涉条纹',
      formulaConvex: 'h(u,v) = (D²/8 + (u² − v²)/2)/R + h₀',
      formulaConcave: 'h(u,v) = (D²/8 + (v² − u²)/2)/R + h₀',
      subParams: ['radiusR', 'angleDeg'],
    },
    wedge: {
      id: 'wedge',
      name: '劈尖（斜坡残胶）',
      shortName: '劈尖',
      english: 'Wedge Ramp',
      patternDesc: '台阶边楔形斜坡残胶，呈现等间距平行直条纹',
      formulaConvex: 'h(u) = (u + D/2)·tan(α) + h₀',
      formulaConcave: 'h(u) = (D/2 − u)·tan(α) + h₀',
      subParams: ['wedgeAngle', 'angleDeg'],
    },
  };

  /** 常用 AOI 光源、封装光刻胶与几何尺寸快捷预设 */
  const WAVELENGTH_PRESETS = [
    { label: '紫 405', val: 405, desc: '405 nm 紫光（g/h-line 附近）' },
    { label: '蓝 473', val: 473, desc: '473 nm 蓝光 LED/激光' },
    { label: '绿 532', val: 532, desc: '532 nm 绿光 AOI 常用光源' },
    { label: '黄 589', val: 589, desc: '589 nm 钠 D 线' },
    { label: '红 633', val: 633, desc: '633 nm 红光 AOI 光源' },
    { label: '深红 650', val: 650, desc: '650 nm 深红光' },
  ];

  const INTENSITY_PRESETS = [
    { label: '0.5×', val: 0.5 },
    { label: '1.0× 标准', val: 1.0 },
    { label: '2.0×', val: 2.0 },
    { label: '4.0×', val: 4.0 },
    { label: '8.0×', val: 8.0 },
    { label: '12.0×', val: 12.0 },
  ];

  const REFRACTIVE_PRESETS = [
    { label: 'SiO₂ 1.46', val: 1.46 },
    { label: '环氧胶 1.52', val: 1.52 },
    { label: '正性光刻胶 1.56', val: 1.56 },
    { label: '负胶/SU-8 1.60', val: 1.60 },
    { label: '聚酰亚胺 PI 1.66', val: 1.66 },
    { label: '高折射胶 1.75', val: 1.75 },
  ];

  const ABSORPTION_PRESETS = [
    { label: '0% 无吸收', val: 0 },
    { label: '2% 透明胶', val: 2 },
    { label: '5% 常规胶', val: 5 },
    { label: '15% 中吸收', val: 15 },
    { label: '35% 强吸收', val: 35 },
  ];

  const DIAMETER_PRESETS = [20, 50, 100, 150, 200].map((v) => ({ label: `${v} μm`, val: v }));
  const OUTER_THICKNESS_PRESETS = [10, 30, 50, 100, 180, 240].map((v) => ({ label: `${v} μm`, val: v }));

  /**
   * 按薄膜直径 D (μm) 动态计算曲率半径 R 的合理量程、步长、小数位与快捷预设
   * 物理依据：残胶矢高 h_max ≈ D² / (8R)，总条纹级数 k_max ∝ D² / R；
   * 令上限 R_max ∝ (D/100)² 使任意直径右端均对应 ~1.5 级稀疏条纹，下限兼顾半球极限与高密条纹。
   */
  function getRadiusRConfig(diameterUm) {
    const D = Math.max(10, Math.min(200, diameterUm || 100));
    const scale = (D / 100) * (D / 100);
    const rawMax = 5.0 * scale;
    const rawMin = Math.max(0.003, 0.0002 * D, 0.02 * scale);

    let step, decimals;
    if (rawMax <= 0.10)      { step = 0.001; decimals = 3; }
    else if (rawMax <= 0.50) { step = 0.002; decimals = 3; }
    else if (rawMax <= 2.00) { step = 0.005; decimals = 3; }
    else if (rawMax <= 8.00) { step = 0.01;  decimals = 2; }
    else                     { step = 0.05;  decimals = 2; }

    const min = Number(rawMin.toFixed(decimals));
    const max = Number(rawMax.toFixed(decimals));

    // 生成 5 个对数均匀分布的快捷预设（D = 100 μm 保持经典默认值）
    let rawPresets;
    if (Math.abs(D - 100) < 0.5) {
      rawPresets = [0.05, 0.15, 0.30, 1.00, 3.00];
    } else {
      const pLow = Math.max(min, D / 2000);
      const pHigh = Math.min(max, max * (D <= 25 ? 0.78 : 0.70));
      const ratio = Math.max(1.01, pHigh / pLow);
      rawPresets = [];
      for (let i = 0; i < 5; i++) {
        const v = pLow * Math.pow(ratio, i / 4);
        // 圆整到约 2 位有效数字且对齐步长，保证数值简洁美观
        const mag = Math.pow(10, Math.floor(Math.log10(Math.max(v, 1e-6))) - 1);
        const niceUnit = Math.max(step, mag);
        const snapped = Math.max(min, Math.min(max, Math.round(v / niceUnit) * niceUnit));
        const fixed = Number(snapped.toFixed(decimals));
        if (rawPresets.length === 0 || fixed > rawPresets[rawPresets.length - 1]) {
          rawPresets.push(fixed);
        }
      }
    }

    const presets = rawPresets.map((v) => ({ label: `${v.toFixed(decimals)} mm`, val: v }));
    const key = `${min}|${max}|${presets.map((p) => p.label).join(',')}`;
    return { min, max, step, decimals, presets, key };
  }

  const RADIUS_R_PRESETS = getRadiusRConfig(100).presets;

  /**
   * 常见晶圆基底材料可见光色散复折射率表：[波长(nm), n_s, k_s]
   * 数据参考 Palik / Johnson & Christy / Aspnes 光学手册
   */
  const SUBSTRATE_MATERIALS = {
    si: {
      id: 'si', name: '硅', formula: 'Si', type: '半导体', swatch: '#607394',
      plateTop: 'rgba(82, 102, 138, 0.62)', plateBottom: 'rgba(30, 41, 59, 0.45)', plateBorder: 'rgba(147, 174, 219, 0.78)',
      table: [[380, 6.55, 0.88], [405, 5.42, 0.33], [450, 4.67, 0.15], [473, 4.46, 0.09], [532, 4.15, 0.04], [589, 3.97, 0.03], [633, 3.88, 0.02], [700, 3.78, 0.01], [780, 3.71, 0.01]],
    },
    sio2: {
      id: 'sio2', name: '氧化硅', formula: 'SiO₂', type: '电介质', swatch: '#94a3b8',
      plateTop: 'rgba(148, 163, 184, 0.36)', plateBottom: 'rgba(71, 85, 105, 0.16)', plateBorder: 'rgba(203, 213, 225, 0.68)',
      table: [[380, 1.472, 0], [450, 1.466, 0], [532, 1.461, 0], [589, 1.458, 0], [650, 1.456, 0], [780, 1.454, 0]],
    },
    cu: {
      id: 'cu', name: '铜', formula: 'Cu', type: '金属', swatch: '#d97745',
      plateTop: 'rgba(217, 119, 69, 0.62)', plateBottom: 'rgba(124, 58, 30, 0.38)', plateBorder: 'rgba(251, 169, 120, 0.85)',
      table: [[380, 1.36, 2.02], [450, 1.17, 2.40], [532, 1.12, 2.59], [589, 0.62, 2.63], [633, 0.27, 3.41], [700, 0.21, 4.15], [780, 0.24, 4.86]],
    },
    ti: {
      id: 'ti', name: '钛', formula: 'Ti', type: '金属', swatch: '#a1a8b3',
      plateTop: 'rgba(161, 168, 179, 0.56)', plateBottom: 'rgba(82, 89, 102, 0.36)', plateBorder: 'rgba(218, 224, 232, 0.82)',
      table: [[380, 2.01, 2.86], [450, 2.26, 3.09], [532, 2.49, 3.36], [589, 2.61, 3.55], [633, 2.70, 3.77], [700, 2.84, 3.96], [780, 3.02, 4.10]],
    },
    si3n4: {
      id: 'si3n4', name: '氮化硅', formula: 'Si₃N₄', type: '电介质', swatch: '#38a3a5',
      plateTop: 'rgba(56, 163, 165, 0.48)', plateBottom: 'rgba(23, 78, 92, 0.28)', plateBorder: 'rgba(110, 215, 217, 0.78)',
      table: [[380, 2.08, 0], [450, 2.05, 0], [532, 2.03, 0], [589, 2.02, 0], [650, 2.01, 0], [780, 2.00, 0]],
    },
  };

  /** 默认仿真状态参数 */
  const DEFAULT_PARAMS = {
    lightMode: 'mono',      // 'mono' 单色光 | 'white' 复色白光
    wavelength: 532,        // AOI 光源波长 (nm)
    incidentIntensity: 1.0, // 入射光强 / 曝光增益 I₀ (0.2× – 12.0×)
    geometry: 'spherical',  // 残胶几何形貌
    profileDir: 'convex',   // 'convex' 凸起残胶 | 'concave' 凹陷坑洞
    diameter: 100,          // 开口 / 残胶直径 D (μm)
    refractiveIndex: 1.56,  // 光刻胶折射率 n_f
    absorptionPct: 5.0,     // 光刻胶单程吸收率 (%/10μm)
    substrate: 'si',        // 晶圆基底材料 ID
    radiusR: 0.30,          // 曲率半径 R (mm)
    aspectRatio: 2.0,       // 椭球曲率比 R_y / R_x
    wedgeAngle: 45,         // 劈尖倾角 α (mrad)
    angleDeg: 0,            // 方向旋转角 θ (°)
    gapH0: 0,               // 开口内残胶底膜厚度 h₀ (nm)
    outerThickness: 50.0,   // 开口外围厚光刻胶厚度 H_out (μm)
    crossScale: 'full',     // 截面图纵轴模式：'full'(0-250μm) | 'zoom'(0-10μm)
    fitMode: 'fixed',       // 主视场缩放模式：'fixed'(220μm) | 'fit'(充满视口)
    showReticle: true,      // 是否显示测微十字丝
    showScale: true,        // 是否显示比例尺
  };

  const FIXED_STAGE_DIAMETER_UM = 220.0;
  const WHITE_LUT_SIZE = 1024;
  const MAX_WHITE_H_NM = 5000; // 白光光谱查找表覆盖 0–5 μm 厚度

  // =========================================================================
  // 2. 三层吸收膜系光学计算（复菲涅尔系数、相干艾里与非相干多反射）
  // =========================================================================

  /** 按波长线性插值获取基底复折射率 ñ_s(λ) = n_s + i·k_s */
  function sampleSubstrateNK(substrateId, waveNm) {
    const mat = SUBSTRATE_MATERIALS[substrateId] || SUBSTRATE_MATERIALS.si;
    const tbl = mat.table;
    if (waveNm <= tbl[0][0]) return { ns: tbl[0][1], ks: tbl[0][2], material: mat };
    const last = tbl[tbl.length - 1];
    if (waveNm >= last[0]) return { ns: last[1], ks: last[2], material: mat };

    for (let i = 0; i < tbl.length - 1; i++) {
      if (waveNm >= tbl[i][0] && waveNm <= tbl[i + 1][0]) {
        const t = (waveNm - tbl[i][0]) / (tbl[i + 1][0] - tbl[i][0]);
        return {
          ns: tbl[i][1] + t * (tbl[i + 1][1] - tbl[i][1]),
          ks: tbl[i][2] + t * (tbl[i + 1][2] - tbl[i][2]),
          material: mat,
        };
      }
    }
    return { ns: tbl[0][1], ks: tbl[0][2], material: mat };
  }

  /**
   * 将「单程每 10 μm 吸收率 (%)」换算为比尔-朗伯吸收系数 α 与消光系数 k_f
   * 关系：1 - A₁₀ = exp(-α · 10 μm)，k_f = α · λ / (4π)
   */
  function absorptionToOptical(absorptionPct, waveNm) {
    const pct = Math.max(0, Math.min(95, absorptionPct || 0));
    const t10 = Math.max(1e-6, 1.0 - pct / 100.0);
    const alphaPerUm = -Math.log(t10) / 10.0;
    const alphaPerNm = alphaPerUm * 1e-3;
    const kf = (alphaPerNm * waveNm) / (4.0 * Math.PI);
    return { alphaPerUm, alphaPerNm, kf };
  }

  /** 计算垂直入射复菲涅尔反射系数 r = (ñ₁ − ñ₂) / (ñ₁ + ñ₂) 的模与相位 */
  function complexFresnel(n1, k1, n2, k2) {
    const a = n1 - n2;
    const b = k1 - k2;
    const c = n1 + n2;
    const d = k1 + k2;
    const den = Math.max(1e-12, c * c + d * d);
    const re = (a * c + b * d) / den;
    const im = (b * c - a * d) / den;
    let phase = Math.atan2(im, re);
    if (phase < 0) phase += Math.PI * 2;
    if (Math.abs(im) < 1e-8) phase = re < 0 ? Math.PI : 0;
    return { mag: Math.hypot(re, im), phase };
  }

  /** 计算三层膜系（空气 → 吸收光刻胶 → 晶圆基底）上下界面菲涅尔参数 */
  function computeAiryCoefficients(nf, kf, ns, ks, alphaPerNm) {
    const f01 = complexFresnel(1.0, 0.0, nf, kf); // 上界面：空气 -> 光刻胶
    const f12 = complexFresnel(nf, kf, ns, ks);   // 下界面：光刻胶 -> 基底
    return {
      r01Mag: f01.mag,
      r12Mag: f12.mag,
      R01: f01.mag * f01.mag,
      R12: f12.mag * f12.mag,
      phaseNum: f12.phase - f01.phase,
      phaseDen: f12.phase + f01.phase,
      alphaPerNm: alphaPerNm || 0,
    };
  }

  /**
   * 严格三层吸收相干艾里（Airy）反射率 R(h) ∈ [0, 1]（用于开口内残胶干涉）
   * 考虑双程相位 β = 4π·n_f·h / λ 与双程振幅衰减 τ(h) = exp(-α·h)
   */
  function evaluateAiryReflectance(hNm, nf, waveNm, coeffs) {
    const h = Math.max(0, hNm);
    const beta = (4.0 * Math.PI * nf * h) / waveNm;
    const tau = coeffs.alphaPerNm > 0 ? Math.exp(-coeffs.alphaPerNm * h) : 1.0;
    const rho = coeffs.r12Mag * tau;
    const rho2 = rho * rho;
    const twoR01Rho = 2.0 * coeffs.r01Mag * rho;
    const num = coeffs.R01 + rho2 + twoR01Rho * Math.cos(beta + coeffs.phaseNum);
    const den = 1.0 + coeffs.R01 * rho2 + twoR01Rho * Math.cos(beta + coeffs.phaseDen);
    return Math.max(0, Math.min(1, num / Math.max(1e-12, den)));
  }

  /**
   * 含吸收非相干多反射解析反射率 R_incoh(H)（用于 10–240 μm 开口外围厚胶及高频抗锯齿均值）
   * 公式：R = R₀₁ + (1 − R₀₁)² · R₁₂·e^(-2αH) / (1 − R₀₁·R₁₂·e^(-2αH))
   */
  function evaluateIncoherentReflectance(hNm, coeffs) {
    const tRt = coeffs.alphaPerNm > 0 ? Math.exp(-2.0 * coeffs.alphaPerNm * Math.max(0, hNm)) : 1.0;
    const R01 = coeffs.R01;
    const R12t = coeffs.R12 * tRt;
    const r = R01 + ((1.0 - R01) * (1.0 - R01) * R12t) / Math.max(1e-12, 1.0 - R01 * R12t);
    return Math.max(0, Math.min(1, r));
  }

  /** 汇总当前参数下的基底光学常数、光刻胶吸收系数与外围厚胶反射率 */
  function getSubstrateOptics(params) {
    const wave = params.lightMode === 'white' ? 550 : params.wavelength;
    const { ns, ks, material } = sampleSubstrateNK(params.substrate, wave);
    const absOpt = absorptionToOptical(params.absorptionPct, wave);
    const coeffs = computeAiryCoefficients(params.refractiveIndex, absOpt.kf, ns, ks, absOpt.alphaPerNm);

    const hasK = ks > 0.004;
    const outerThicknessNm = (params.outerThickness || 50.0) * 1000.0;
    return {
      material,
      ns,
      ks,
      hasK,
      indexStr: hasK ? `${ns.toFixed(2)} + ${ks.toFixed(2)}i` : ns.toFixed(2),
      alphaPerUm: absOpt.alphaPerUm,
      alphaPerNm: absOpt.alphaPerNm,
      kf: absOpt.kf,
      rOuterMono: evaluateIncoherentReflectance(outerThicknessNm, coeffs),
      outerRoundTripTrans: Math.exp(-2.0 * absOpt.alphaPerNm * outerThicknessNm),
      ...coeffs,
    };
  }

  // =========================================================================
  // 3. CIE 1931 光谱色度与 D65 复色白光查找表（带参数缓存）
  // =========================================================================

  /** CIE 1931 XYZ 光谱三刺激值解析拟合（Wyman-Sloan-Shirley 2013） */
  function cie1931XYZ(wave) {
    const t1 = (wave - 442.0) * (wave < 442.0 ? 0.0624 : 0.0374);
    const t2 = (wave - 599.8) * (wave < 599.8 ? 0.0264 : 0.0323);
    const t3 = (wave - 501.1) * (wave < 501.1 ? 0.0490 : 0.0382);
    const x = 0.362 * Math.exp(-0.5 * t1 * t1) + 1.056 * Math.exp(-0.5 * t2 * t2) - 0.065 * Math.exp(-0.5 * t3 * t3);

    const u1 = (wave - 568.8) * (wave < 568.8 ? 0.0213 : 0.0247);
    const u2 = (wave - 530.9) * (wave < 530.9 ? 0.0613 : 0.0322);
    const y = 0.821 * Math.exp(-0.5 * u1 * u1) + 0.286 * Math.exp(-0.5 * u2 * u2);

    const v1 = (wave - 437.0) * (wave < 437.0 ? 0.0845 : 0.0278);
    const v2 = (wave - 459.0) * (wave < 459.0 ? 0.0385 : 0.0725);
    const z = 1.217 * Math.exp(-0.5 * v1 * v1) + 0.681 * Math.exp(-0.5 * v2 * v2);

    return [Math.max(0, x), Math.max(0, y), Math.max(0, z)];
  }

  function xyzToLinearSRGB(X, Y, Z) {
    return [
       3.2406 * X - 1.5372 * Y - 0.4986 * Z,
      -0.9689 * X + 1.8758 * Y + 0.0415 * Z,
       0.0557 * X - 0.2040 * Y + 1.0570 * Z,
    ];
  }

  function linearToSRGB(c) {
    const v = Math.max(0, Math.min(1, c));
    return v <= 0.0031308 ? 12.92 * v : 1.055 * Math.pow(v, 1 / 2.4) - 0.055;
  }

  /** 将单色光波长 (380–780 nm) 映射为 UI 主题色与光谱色块 sRGB */
  function wavelengthToRGB(nm) {
    const w = Math.max(380, Math.min(780, nm));
    const [X, Y, Z] = cie1931XYZ(w);
    let [r, g, b] = xyzToLinearSRGB(X, Y, Z);

    // 柔和色域裁切，避免负通道生硬截断
    const minC = Math.min(r, g, b);
    if (minC < 0) {
      const luma = Math.max(1e-4, 0.2126 * r + 0.7152 * g + 0.0722 * b);
      const blend = Math.min(0.35, -minC / (luma - minC + 0.05));
      r += blend * (luma - r);
      g += blend * (luma - g);
      b += blend * (luma - b);
    }
    const maxC = Math.max(r, g, b, 1e-6);
    const edge = w < 420 ? 0.55 + 0.45 * ((w - 380) / 40)
      : w > 700 ? 0.45 + 0.55 * ((780 - w) / 80) : 1.0;

    const sr = linearToSRGB(Math.max(0, r / maxC) * edge);
    const sg = linearToSRGB(Math.max(0, g / maxC) * edge);
    const sb = linearToSRGB(Math.max(0, b / maxC) * edge);
    const hex = '#' + [sr, sg, sb].map((v) => Math.round(v * 255).toString(16).padStart(2, '0')).join('');

    return { r255: Math.round(sr * 255), g255: Math.round(sg * 255), b255: Math.round(sb * 255), hex };
  }

  // 预计算 D65 可见光谱采样波段（390–710 nm，步长 8 nm，共 41 波段）
  const D65_BANDS = [];
  let D65_SUM_X = 0, D65_SUM_Y = 0, D65_SUM_Z = 0;
  for (let w = 390; w <= 710; w += 8) {
    const [x, y, z] = cie1931XYZ(w);
    const d65 = 0.78 + 0.28 * Math.exp(-Math.pow((w - 470) / 140, 2));
    const band = { w, wx: x * d65, wy: y * d65, wz: z * d65 };
    D65_BANDS.push(band);
    D65_SUM_X += band.wx;
    D65_SUM_Y += band.wy;
    D65_SUM_Z += band.wz;
  }
  const [D65_REF_R, D65_REF_G, D65_REF_B] = xyzToLinearSRGB(D65_SUM_X, D65_SUM_Y, D65_SUM_Z);
  const D65_SCALE = [
    D65_REF_R > 1e-6 ? 1 / D65_REF_R : 1,
    D65_REF_G > 1e-6 ? 1 / D65_REF_G : 1,
    D65_REF_B > 1e-6 ? 1 / D65_REF_B : 1,
  ];

  let cachedWhiteKey = '';
  let cachedWhiteBundle = null;

  /**
   * 动态构建并缓存 D65 复色白光三层吸收艾里查找表（按厚度 0–5000 nm 索引），
   * 同时积分外围厚光刻胶层（10–240 μm）的非相干 RGB 色彩与明视觉反射率。
   */
  function getWhiteLightBundle(nf, substrateId, absorptionPct, outerThicknessUm) {
    const absP = absorptionPct || 0;
    const hOutUm = outerThicknessUm || 50.0;
    const key = `${substrateId}|${nf.toFixed(3)}|${absP.toFixed(2)}|${hOutUm.toFixed(1)}`;
    if (cachedWhiteKey === key && cachedWhiteBundle) return cachedWhiteBundle;

    const lut = new Uint8Array(WHITE_LUT_SIZE * 4);
    const photopicRefl = new Float32Array(WHITE_LUT_SIZE);
    const bandData = new Array(D65_BANDS.length);
    const hOutNm = hOutUm * 1000.0;

    let meanX = 0, meanY = 0, meanZ = 0;
    let outerX = 0, outerY = 0, outerZ = 0;

    // 1) 为 41 个光谱波段预计算各自的复菲涅尔参数及外围厚胶反射贡献
    for (let j = 0; j < D65_BANDS.length; j++) {
      const b = D65_BANDS[j];
      const { ns, ks } = sampleSubstrateNK(substrateId, b.w);
      const absOpt = absorptionToOptical(absP, b.w);
      const c = computeAiryCoefficients(nf, absOpt.kf, ns, ks, absOpt.alphaPerNm);
      bandData[j] = { w: b.w, wx: b.wx, wy: b.wy, wz: b.wz, c };

      const rMid = evaluateIncoherentReflectance(2000.0, c);
      meanX += b.wx * rMid; meanY += b.wy * rMid; meanZ += b.wz * rMid;

      const rOut = evaluateIncoherentReflectance(hOutNm, c);
      outerX += b.wx * rOut; outerY += b.wy * rOut; outerZ += b.wz * rOut;
    }

    const xyzToSRGB = (X, Y, Z) => {
      const [lr, lg, lb] = xyzToLinearSRGB(X, Y, Z);
      return [
        linearToSRGB(Math.max(0, lr * D65_SCALE[0])),
        linearToSRGB(Math.max(0, lg * D65_SCALE[1])),
        linearToSRGB(Math.max(0, lb * D65_SCALE[2])),
      ];
    };

    // 2) 对 0–5000 nm 厚度区间逐点积分三层吸收艾里反射光谱 -> sRGB 纹理
    for (let i = 0; i < WHITE_LUT_SIZE; i++) {
      const hNm = (i / (WHITE_LUT_SIZE - 1)) * MAX_WHITE_H_NM;
      let X = 0, Y = 0, Z = 0;
      for (let j = 0; j < bandData.length; j++) {
        const bd = bandData[j];
        const R = evaluateAiryReflectance(hNm, nf, bd.w, bd.c);
        X += bd.wx * R; Y += bd.wy * R; Z += bd.wz * R;
      }
      const [sr, sg, sb] = xyzToSRGB(X, Y, Z);
      lut[i * 4 + 0] = Math.round(sr * 255);
      lut[i * 4 + 1] = Math.round(sg * 255);
      lut[i * 4 + 2] = Math.round(sb * 255);
      lut[i * 4 + 3] = 255;
      photopicRefl[i] = Math.max(0, Math.min(1, Y / Math.max(1e-9, D65_SUM_Y)));
    }

    cachedWhiteKey = key;
    cachedWhiteBundle = {
      key,
      lut,
      photopicRefl,
      meanSRGB: xyzToSRGB(meanX, meanY, meanZ),
      outerSRGB: xyzToSRGB(outerX, outerY, outerZ),
      outerPhotopicR: outerY / Math.max(1e-9, D65_SUM_Y),
    };
    return cachedWhiteBundle;
  }

  /** 从白光查找表中线性插值采样给定厚度 hNm 对应的 RGB 与反射率 */
  function sampleWhiteBundle(hNm, nf, substrateId, absorptionPct, outerThicknessUm) {
    const bundle = getWhiteLightBundle(nf, substrateId, absorptionPct, outerThicknessUm);
    const idxFloat = Math.min(1, Math.max(0, hNm / MAX_WHITE_H_NM)) * (WHITE_LUT_SIZE - 1);
    const i0 = Math.floor(idxFloat);
    const i1 = Math.min(WHITE_LUT_SIZE - 1, i0 + 1);
    const f = idxFloat - i0;
    const lut = bundle.lut;
    return {
      r: Math.round(lut[i0 * 4 + 0] * (1 - f) + lut[i1 * 4 + 0] * f),
      g: Math.round(lut[i0 * 4 + 1] * (1 - f) + lut[i1 * 4 + 1] * f),
      b: Math.round(lut[i0 * 4 + 2] * (1 - f) + lut[i1 * 4 + 2] * f),
      reflectance: bundle.photopicRefl[i0] * (1 - f) + bundle.photopicRefl[i1] * f,
    };
  }

  // =========================================================================
  // 4. 开口内残胶几何形貌（厚度场与空间梯度）
  // =========================================================================

  /** 判断球面/柱面是否满足 D/2 ≥ 0.98·R（超出球冠极限时平滑切换抛物面近似） */
  function isParaxialFallback(params) {
    if (params.geometry !== 'spherical' && params.geometry !== 'cylindrical') return false;
    return params.diameter * 0.5 >= params.radiusR * 1000.0 * 0.98;
  }

  /** 计算椭球残胶液滴的半轴 (bx, by) 与峰值高度 hPeakUm（单位：μm） */
  function getEllipsoidParams(params) {
    const halfD = params.diameter * 0.5;
    const Rum = params.radiusR * 1000.0;
    const ratio = Math.max(0.3, params.aspectRatio);
    if (ratio >= 1.0) {
      return { bx: halfD / Math.sqrt(ratio), by: halfD, hPeakUm: (halfD * halfD) / (2.0 * Rum * ratio) };
    }
    return { bx: halfD, by: halfD * Math.sqrt(ratio), hPeakUm: (halfD * halfD) / (2.0 * Rum) };
  }

  /** 无相消误差的球冠/柱冠矢高计算：R − √(R² − c²) ≡ c² / (R + √(R² − c²)) */
  function computeCapSag(coord2, edge2, Rum, useParaxial) {
    if (useParaxial) {
      return { s: coord2 / (2.0 * Rum), sEdge: edge2 / (2.0 * Rum), denom: Rum };
    }
    const root = Math.sqrt(Math.max(1e-6, Rum * Rum - coord2));
    const rootEdge = Math.sqrt(Math.max(1e-6, Rum * Rum - edge2));
    return { s: coord2 / (Rum + root), sEdge: edge2 / (Rum + rootEdge), denom: root };
  }

  /**
   * 计算任意坐标 (xUm, yUm) 处的开口归属、残胶厚度 hNm (nm) 及梯度 (dhdx, dhdy) (nm/μm)
   */
  function evaluateFilmThickness(xUm, yUm, params) {
    const { geometry, profileDir, diameter, radiusR, wedgeAngle, angleDeg, gapH0 } = params;
    const isConvex = profileDir !== 'concave';
    const halfD = diameter * 0.5;
    const a2 = halfD * halfD;
    const rad = (angleDeg * Math.PI) / 180;
    const cosA = Math.cos(rad);
    const sinA = Math.sin(rad);
    const u = xUm * cosA + yUm * sinA;
    const v = -xUm * sinA + yUm * cosA;
    const Rum = radiusR * 1000.0;
    const UM_TO_NM = 1000.0;

    // 椭球形貌使用真实椭圆边界，其余 4 种形貌使用直径 D 的圆形开口边界
    if (geometry === 'ellipsoidal') {
      const { bx, by, hPeakUm } = getEllipsoidParams(params);
      const rho2 = (u * u) / (bx * bx) + (v * v) / (by * by);
      if (rho2 > 1.0) return { inside: false, hNm: 0, dhdx: 0, dhdy: 0 };

      const sign = isConvex ? -1 : 1;
      const sagUm = isConvex ? hPeakUm * (1.0 - rho2) : hPeakUm * rho2;
      const dhdu = sign * (2.0 * hPeakUm * u / (bx * bx)) * UM_TO_NM;
      const dhdv = sign * (2.0 * hPeakUm * v / (by * by)) * UM_TO_NM;
      return {
        inside: true,
        hNm: Math.max(0, sagUm) * UM_TO_NM + gapH0,
        dhdx: dhdu * cosA - dhdv * sinA,
        dhdy: dhdu * sinA + dhdv * cosA,
      };
    }

    const r2 = xUm * xUm + yUm * yUm;
    if (r2 > a2) return { inside: false, hNm: 0, dhdx: 0, dhdy: 0 };

    const useParaxial = isParaxialFallback(params);
    if (geometry === 'spherical') {
      const { s, sEdge, denom } = computeCapSag(r2, a2, Rum, useParaxial);
      const sign = isConvex ? -1 : 1;
      const sagUm = isConvex ? Math.max(0, sEdge - s) : s;
      return {
        inside: true,
        hNm: sagUm * UM_TO_NM + gapH0,
        dhdx: sign * (xUm / denom) * UM_TO_NM,
        dhdy: sign * (yUm / denom) * UM_TO_NM,
      };
    }

    if (geometry === 'cylindrical') {
      const u2 = Math.min(a2, u * u);
      const { s, sEdge, denom } = computeCapSag(u2, a2, Rum, useParaxial);
      const sign = isConvex ? -1 : 1;
      const sagUm = isConvex ? Math.max(0, sEdge - s) : s;
      const dhdu = sign * (u / denom) * UM_TO_NM;
      return { inside: true, hNm: sagUm * UM_TO_NM + gapH0, dhdx: dhdu * cosA, dhdy: dhdu * sinA };
    }

    if (geometry === 'saddle') {
      const sign = isConvex ? 1 : -1;
      const sagUm = (a2 + sign * (u * u - v * v)) / (2.0 * Rum);
      const dhdu = sign * (u / Rum) * UM_TO_NM;
      const dhdv = -sign * (v / Rum) * UM_TO_NM;
      return {
        inside: true,
        hNm: Math.max(0, sagUm) * UM_TO_NM + gapH0,
        dhdx: dhdu * cosA - dhdv * sinA,
        dhdy: dhdu * sinA + dhdv * cosA,
      };
    }

    // 劈尖（线性斜坡残胶）
    const tanA = Math.tan(wedgeAngle * 1e-3);
    const distUm = isConvex ? Math.max(0, u + halfD) : Math.max(0, halfD - u);
    const dhdu = (isConvex ? 1 : -1) * tanA * UM_TO_NM;
    return { inside: true, hNm: distUm * tanA * UM_TO_NM + gapH0, dhdx: dhdu * cosA, dhdy: dhdu * sinA };
  }

  // =========================================================================
  // 5. 单点探针探测与全局 AOI 指标汇总
  // =========================================================================

  /** 计算视场任意点（含开口内残胶区与开口外厚胶区）的实时物理量 */
  function evaluatePointTelemetry(xUm, yUm, params) {
    const th = evaluateFilmThickness(xUm, yUm, params);
    const sub = getSubstrateOptics(params);
    const lambda = params.lightMode === 'white' ? 550 : params.wavelength;

    // 开口外侧：10–240 μm 厚光刻胶层（非相干吸收多反射）
    if (!th.inside) {
      const hOutUm = params.outerThickness || 50.0;
      const hOutNm = hOutUm * 1000.0;
      const opdOutNm = 2.0 * params.refractiveIndex * hOutNm;
      const rOut = params.lightMode === 'white'
        ? getWhiteLightBundle(params.refractiveIndex, params.substrate, params.absorptionPct, hOutUm).outerPhotopicR
        : sub.rOuterMono;
      return { inside: false, xUm, yUm, rUm: Math.hypot(xUm, yUm), hUm: hOutUm, opdNm: opdOutNm, orderK: opdOutNm / lambda, reflectance: rOut };
    }

    // 开口内部：相干三层吸收艾里反射
    const opdNm = 2.0 * params.refractiveIndex * th.hNm;
    const reflectance = params.lightMode === 'white'
      ? sampleWhiteBundle(th.hNm, params.refractiveIndex, params.substrate, params.absorptionPct, params.outerThickness).reflectance
      : evaluateAiryReflectance(th.hNm, params.refractiveIndex, params.wavelength, sub);

    return { inside: true, xUm, yUm, rUm: Math.hypot(xUm, yUm), hUm: th.hNm / 1000.0, opdNm, orderK: opdNm / lambda, reflectance };
  }

  /** 汇总当前参数下开口内的峰值胶厚、总干涉级数、反射率极值与 Michelson 条纹对比度 V */
  function computeOpticalMetrics(params) {
    const sub = getSubstrateOptics(params);
    const halfD = params.diameter * 0.5;
    const lambdaNm = params.lightMode === 'white' ? 550 : params.wavelength;

    // 1) 在中心与径向圆环采样，确定开口内厚度范围 [hMinNm, hMaxNm]
    let hMaxNm = 0;
    let hMinNm = Infinity;
    const probeH = (x, y) => {
      const t = evaluateFilmThickness(x, y, params);
      if (t.inside) {
        if (t.hNm > hMaxNm) hMaxNm = t.hNm;
        if (t.hNm < hMinNm) hMinNm = t.hNm;
      }
    };
    probeH(0, 0);
    for (let i = 0; i < 24; i++) {
      const a = (i / 24) * Math.PI * 2;
      for (const frac of [0.25, 0.5, 0.75, 0.995]) {
        probeH(halfD * frac * Math.cos(a), halfD * frac * Math.sin(a));
      }
    }
    if (!Number.isFinite(hMinNm)) hMinNm = 0;

    // 2) 在实际厚度区间内扫描精确反射率极值 [R_min, R_max] 与可见度 V
    const deltaHNm = Math.max(0, hMaxNm - hMinNm);
    const totalOrders = (2.0 * params.refractiveIndex * deltaHNm) / lambdaNm;
    let rMinVal = 1.0, rMaxVal = 0.0;
    for (let i = 0; i <= 160; i++) {
      const hTest = hMinNm + (i / 160) * deltaHNm;
      const rTest = params.lightMode === 'white'
        ? sampleWhiteBundle(hTest, params.refractiveIndex, params.substrate, params.absorptionPct, params.outerThickness).reflectance
        : evaluateAiryReflectance(hTest, params.refractiveIndex, params.wavelength, sub);
      if (rTest < rMinVal) rMinVal = rTest;
      if (rTest > rMaxVal) rMaxVal = rTest;
    }

    const vis = (rMaxVal + rMinVal) > 1e-6 ? ((rMaxVal - rMinVal) / (rMaxVal + rMinVal)) * 100 : 0;
    return {
      hMaxUm: `${(hMaxNm / 1000).toFixed(2)} μm`,
      totalOrders: `${totalOrders.toFixed(1)} 级`,
      reflRange: `${(rMinVal * 100).toFixed(1)}% ~ ${(rMaxVal * 100).toFixed(1)}%`,
      visibility: `${vis.toFixed(1)}%`,
    };
  }

  Object.assign(NR, {
    GEOMETRIES,
    WAVELENGTH_PRESETS,
    INTENSITY_PRESETS,
    REFRACTIVE_PRESETS,
    ABSORPTION_PRESETS,
    DIAMETER_PRESETS,
    RADIUS_R_PRESETS,
    OUTER_THICKNESS_PRESETS,
    getRadiusRConfig,
    SUBSTRATE_MATERIALS,
    DEFAULT_PARAMS,
    FIXED_STAGE_DIAMETER_UM,
    WHITE_LUT_SIZE,
    MAX_WHITE_H_NM,
    getSubstrateOptics,
    getEllipsoidParams,
    isParaxialFallback,
    wavelengthToRGB,
    getWhiteLightBundle,
    sampleWhiteBundle,
    evaluateAiryReflectance,
    evaluateIncoherentReflectance,
    evaluateFilmThickness,
    evaluatePointTelemetry,
    computeOpticalMetrics,
  });
})(window);
