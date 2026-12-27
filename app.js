/**
 * app.js
 * 半导体 AOI 残胶牛顿环仿真 —— 主控制器
 *
 * 职责划分：
 *   1. 声明式配置：集中管理滑块/数值输入框双向绑定、快捷预设与分段按钮映射
 *   2. 交互控制：悬停探针探测、鼠标拖拽测微卡尺、底膜厚度扫描动画、PNG 导出
 *   3. 状态同步：将 params 统一同步到 DOM 控件、动态波长主题色与物理指标卡片
 */

(function (global) {
  'use strict';
  const {
    GEOMETRIES,
    WAVELENGTH_PRESETS,
    INTENSITY_PRESETS,
    REFRACTIVE_PRESETS,
    ABSORPTION_PRESETS,
    DIAMETER_PRESETS,
    OUTER_THICKNESS_PRESETS,
    getRadiusRConfig,
    SUBSTRATE_MATERIALS,
    DEFAULT_PARAMS,
    getSubstrateOptics,
    getWhiteLightBundle,
    isParaxialFallback,
    wavelengthToRGB,
    evaluatePointTelemetry,
    computeOpticalMetrics,
    InterferogramRenderer,
  } = global.NewtonsRings;

  /** 5 种残胶几何形貌的矢量示意图标 */
  const GEO_ICONS = {
    spherical: `<svg viewBox="0 0 36 28" aria-hidden="true"><circle cx="18" cy="14" r="3"/><circle cx="18" cy="14" r="7.5" opacity="0.8"/><circle cx="18" cy="14" r="11.5" opacity="0.5"/></svg>`,
    ellipsoidal: `<svg viewBox="0 0 36 28" aria-hidden="true"><ellipse cx="18" cy="14" rx="4.5" ry="2.5"/><ellipse cx="18" cy="14" rx="10" ry="6" opacity="0.8"/><ellipse cx="18" cy="14" rx="14.5" ry="9.5" opacity="0.5"/></svg>`,
    cylindrical: `<svg viewBox="0 0 36 28" aria-hidden="true"><line x1="18" y1="3" x2="18" y2="25"/><line x1="12.5" y1="3" x2="12.5" y2="25" opacity="0.85"/><line x1="23.5" y1="3" x2="23.5" y2="25" opacity="0.85"/><line x1="8.5" y1="3" x2="8.5" y2="25" opacity="0.6"/><line x1="27.5" y1="3" x2="27.5" y2="25" opacity="0.6"/><line x1="5.5" y1="3" x2="5.5" y2="25" opacity="0.35"/><line x1="30.5" y1="3" x2="30.5" y2="25" opacity="0.35"/></svg>`,
    saddle: `<svg viewBox="0 0 36 28" aria-hidden="true"><path d="M5 4 Q18 14 5 24"/><path d="M31 4 Q18 14 31 24"/><path d="M8 3 Q18 11 28 3" opacity="0.65"/><path d="M8 25 Q18 17 28 25" opacity="0.65"/></svg>`,
    wedge: `<svg viewBox="0 0 36 28" aria-hidden="true"><line x1="6" y1="4" x2="6" y2="24"/><line x1="12" y1="4" x2="12" y2="24"/><line x1="18" y1="4" x2="18" y2="24"/><line x1="24" y1="4" x2="24" y2="24"/><line x1="30" y1="4" x2="30" y2="24"/></svg>`,
  };

  /** 曲率半径对数滑块刻度换算（使 k_max ∝ 1/R 在整条滑块上响应均匀灵敏） */
  const R_SLIDER_MAX = 1000;
  function radiusToSlider(val, min, max) {
    const ratio = Math.max(1.0001, max / Math.max(1e-6, min));
    const clamped = Math.max(min, Math.min(max, val));
    return Math.round((Math.log(clamped / min) / Math.log(ratio)) * R_SLIDER_MAX);
  }
  function sliderToRadius(t, min, max, step, decimals) {
    const ratio = Math.max(1.0001, max / Math.max(1e-6, min));
    const frac = Math.max(0, Math.min(1, t / R_SLIDER_MAX));
    const raw = min * Math.pow(ratio, frac);
    const snapped = Math.max(min, Math.min(max, Math.round(raw / step) * step));
    return Number(snapped.toFixed(decimals));
  }

  /** 滑块与数值输入框双向绑定清单：[滑块ID, 数值框ID, 参数键, 最小值, 最大值, 显示小数位] */
  const SLIDER_BINDINGS = [
    ['range-wavelength',     'input-wavelength',     'wavelength',        380,  780,  0],
    ['range-intensity',      'input-intensity',      'incidentIntensity', 0.2,  12.0, 1],
    ['range-diameter',       'input-diameter',       'diameter',          10,   200,  0],
    ['range-index',          'input-index',          'refractiveIndex',   1.0,  2.2,  2],
    ['range-absorption',     'input-absorption',     'absorptionPct',     0,    50,   1],
    ['range-aspectRatio',    'input-aspectRatio',    'aspectRatio',       0.3,  3.5,  2],
    ['range-wedgeAngle',     'input-wedgeAngle',     'wedgeAngle',        5,    250,  0],
    ['range-angleDeg',       'input-angleDeg',       'angleDeg',          -90,  90,   0],
    ['range-gapH0',          'input-gapH0',          'gapH0',             0,    3000, 0],
    ['range-outerThickness', 'input-outerThickness', 'outerThickness',    10,   240,  1],
  ];

  /** 快捷预设胶囊清单：[容器ID, 预设数组, 参数键, 匹配容差, 是否附带色点] */
  const PRESET_GROUPS = [
    { id: 'wavelength-presets',     items: WAVELENGTH_PRESETS,      key: 'wavelength',        tol: 0.5,   colorDot: true, forceMono: true },
    { id: 'intensity-presets',      items: INTENSITY_PRESETS,       key: 'incidentIntensity', tol: 0.05 },
    { id: 'diameter-presets',       items: DIAMETER_PRESETS,        key: 'diameter',          tol: 0.5 },
    { id: 'index-presets',          items: REFRACTIVE_PRESETS,      key: 'refractiveIndex',   tol: 0.005 },
    { id: 'absorption-presets',     items: ABSORPTION_PRESETS,      key: 'absorptionPct',     tol: 0.2 },
    { id: 'outerThickness-presets', items: OUTER_THICKNESS_PRESETS, key: 'outerThickness',    tol: 0.2 },
  ];

  const SUBSTRATE_ORDER = ['si', 'sio2', 'cu', 'ti', 'si3n4'];

  class NewtonsRingsApp {
    constructor() {
      this.params = { ...DEFAULT_PARAMS };
      this.interaction = { hover: null, dragging: false, caliperStart: null, caliperEnd: null };
      this.animating = false;
      this.animRafId = null;
      this.lastFrameTs = 0;
      this.radiusRConfigKey = '';

      // 脚本正常启动后立即隐藏「预览环境禁用 JS」提示
      const blockedHint = document.getElementById('js-blocked-hint');
      if (blockedHint) blockedHint.classList.add('hidden');

      this.renderer = new InterferogramRenderer(
        document.getElementById('gl-canvas'),
        document.getElementById('overlay-canvas'),
        document.getElementById('profile-canvas'),
        document.getElementById('intensity-canvas')
      );

      this._buildDynamicButtons();
      this._bindEvents();
      this._syncUI();
      this._render();
    }

    // -----------------------------------------------------------------------
    // 1. 动态控件构建（快捷预设、几何卡片、基底选择）
    // -----------------------------------------------------------------------

    _buildDynamicButtons() {
      // 1) 批量构建全部快捷预设胶囊按钮
      for (const group of PRESET_GROUPS) {
        const wrap = document.getElementById(group.id);
        for (const item of group.items) {
          const btn = document.createElement('button');
          btn.type = 'button';
          btn.className = 'chip';
          btn.dataset.val = String(item.val);
          if (item.desc) btn.title = item.desc;
          if (group.colorDot) {
            const rgb = wavelengthToRGB(item.val);
            btn.innerHTML = `<span class="chip-dot" style="background:${rgb.hex};box-shadow:0 0 6px ${rgb.hex};"></span>${item.label}`;
          } else {
            btn.textContent = item.label;
          }
          btn.addEventListener('click', () => {
            if (group.forceMono) this.params.lightMode = 'mono';
            this.params[group.key] = item.val;
            this._commitChange();
          });
          wrap.appendChild(btn);
        }
      }

      // 2) 构建 5 种几何形貌选择卡片
      const geoGrid = document.getElementById('geometry-grid');
      for (const key of Object.keys(GEOMETRIES)) {
        const geo = GEOMETRIES[key];
        const btn = document.createElement('button');
        btn.type = 'button';
        btn.className = 'geo-btn';
        btn.role = 'radio';
        btn.dataset.geometry = key;
        btn.title = `${geo.name} (${geo.english})`;
        btn.innerHTML = `${GEO_ICONS[key]}<span>${geo.shortName}</span>`;
        btn.addEventListener('click', () => { this.params.geometry = key; this._commitChange(); });
        geoGrid.appendChild(btn);
      }

      // 3) 构建截面图内的 5 种晶圆基底按钮
      const subWrap = document.getElementById('substrate-selector');
      for (const key of SUBSTRATE_ORDER) {
        const mat = SUBSTRATE_MATERIALS[key];
        const btn = document.createElement('button');
        btn.type = 'button';
        btn.className = 'substrate-btn';
        btn.role = 'radio';
        btn.dataset.substrate = key;
        btn.title = `${mat.name} (${mat.formula}) · ${mat.type}`;
        btn.innerHTML = `<span class="substrate-swatch" style="background:${mat.swatch};"></span>${mat.name}`;
        btn.addEventListener('click', () => { this.params.substrate = key; this._commitChange(); });
        subWrap.appendChild(btn);
      }
    }

    // -----------------------------------------------------------------------
    // 2. 事件绑定（双向输入、分段开关、视场探针与测微卡尺）
    // -----------------------------------------------------------------------

    _bindEvents() {
      // 1) 滑块与数值框双向绑定
      for (const [rangeId, inputId, key, min, max, dec] of SLIDER_BINDINGS) {
        const rangeEl = document.getElementById(rangeId);
        const inputEl = document.getElementById(inputId);
        const apply = (raw, keepTyping) => {
          const parsed = parseFloat(raw);
          if (Number.isNaN(parsed)) return;
          const clamped = Math.max(min, Math.min(max, parsed));
          this.params[key] = clamped;
          rangeEl.value = String(clamped);
          if (!keepTyping) inputEl.value = dec === 0 ? String(Math.round(clamped)) : clamped.toFixed(dec);
          this._commitChange(keepTyping ? inputEl : null);
        };
        rangeEl.addEventListener('input', (e) => apply(e.target.value, false));
        inputEl.addEventListener('input', (e) => apply(e.target.value, true));
        inputEl.addEventListener('change', (e) => apply(e.target.value, false));
      }

      // 1b) 曲率半径 R 动态量程对数滑块与数值框联动
      const rRangeEl = document.getElementById('range-radiusR');
      const rInputEl = document.getElementById('input-radiusR');
      rRangeEl.addEventListener('input', (e) => {
        const cfg = getRadiusRConfig(this.params.diameter);
        this.params.radiusR = sliderToRadius(parseFloat(e.target.value), cfg.min, cfg.max, cfg.step, cfg.decimals);
        this._commitChange();
      });
      const applyRadiusInput = (raw, keepTyping) => {
        const parsed = parseFloat(raw);
        if (Number.isNaN(parsed)) return;
        const cfg = getRadiusRConfig(this.params.diameter);
        const clamped = Math.max(cfg.min, Math.min(cfg.max, parsed));
        this.params.radiusR = clamped;
        if (!keepTyping) rInputEl.value = clamped.toFixed(cfg.decimals);
        this._commitChange(keepTyping ? rInputEl : null);
      };
      rInputEl.addEventListener('input', (e) => applyRadiusInput(e.target.value, true));
      rInputEl.addEventListener('change', (e) => applyRadiusInput(e.target.value, false));

      // 2) 分段切换按钮组（光源模式、凹凸形态、视场缩放、截面纵轴量程）
      const bindSegmented = (attr, paramKey) => {
        document.querySelectorAll(`[data-${attr}]`).forEach((btn) => {
          btn.addEventListener('click', () => { this.params[paramKey] = btn.dataset[attr]; this._commitChange(); });
        });
      };
      bindSegmented('light', 'lightMode');
      bindSegmented('profile', 'profileDir');
      bindSegmented('fit', 'fitMode');
      bindSegmented('crossscale', 'crossScale');

      // 3) 独立工具按钮（十字丝、比例尺、动画、导出、重置、清除卡尺）
      document.getElementById('btn-reticle').addEventListener('click', () => { this.params.showReticle = !this.params.showReticle; this._commitChange(); });
      document.getElementById('btn-scale').addEventListener('click', () => { this.params.showScale = !this.params.showScale; this._commitChange(); });
      document.getElementById('btn-export').addEventListener('click', () => this.renderer.exportPNG(this.params));
      document.getElementById('btn-animate').addEventListener('click', () => (this.animating ? this._stopAnimation() : this._startAnimation()));
      document.getElementById('btn-reset').addEventListener('click', () => {
        this._stopAnimation();
        this.params = { ...DEFAULT_PARAMS };
        this._clearCaliper();
        this._commitChange();
      });
      document.getElementById('measure-clear').addEventListener('click', () => { this._clearCaliper(); this._render(); });

      // 4) 主视场悬停探针与拖拽测微卡尺交互
      const viewport = document.getElementById('viewport-wrapper');
      const getPhys = (ev) => {
        const rect = viewport.getBoundingClientRect();
        return this.renderer.cssToPhysical(ev.clientX - rect.left, ev.clientY - rect.top);
      };

      viewport.addEventListener('pointerdown', (ev) => {
        if (ev.target.closest('button')) return;
        const phys = getPhys(ev);
        this.interaction.dragging = true;
        this.interaction.caliperStart = phys;
        this.interaction.caliperEnd = phys;
        viewport.setPointerCapture(ev.pointerId);
        this._updateMeasureBadge();
        this._render();
      });

      viewport.addEventListener('pointermove', (ev) => {
        const phys = getPhys(ev);
        this.interaction.hover = phys;
        if (this.interaction.dragging) {
          this.interaction.caliperEnd = phys;
          this._updateMeasureBadge();
        }
        this._updateProbeHUD(phys);
        this._render();
      });

      viewport.addEventListener('pointerup', (ev) => {
        if (!this.interaction.dragging) return;
        this.interaction.dragging = false;
        if (viewport.hasPointerCapture(ev.pointerId)) viewport.releasePointerCapture(ev.pointerId);
        // 极短点击视为清除测微标尺
        const { caliperStart: s, caliperEnd: e } = this.interaction;
        if (s && e && Math.hypot(e.xUm - s.xUm, e.yUm - s.yUm) < 0.8) this._clearCaliper();
        this._updateMeasureBadge();
        this._render();
      });

      viewport.addEventListener('pointerleave', () => {
        if (!this.interaction.dragging) {
          this.interaction.hover = null;
          this._updateProbeHUD(null);
          this._render();
        }
      });

      // 5) 窗口尺寸自适应重绘
      if (typeof ResizeObserver !== 'undefined') {
        new ResizeObserver(() => this._render()).observe(viewport);
      } else {
        window.addEventListener('resize', () => this._render());
      }
    }

    // -----------------------------------------------------------------------
    // 3. 底膜厚度扫描动画与测微卡尺辅助
    // -----------------------------------------------------------------------

    _startAnimation() {
      this.animating = true;
      this.lastFrameTs = performance.now();
      document.getElementById('btn-animate').classList.add('active');
      document.getElementById('btn-animate-label').textContent = '暂停扫描';

      const tick = (now) => {
        if (!this.animating) return;
        const dt = Math.min(0.05, (now - this.lastFrameTs) / 1000);
        this.lastFrameTs = now;
        this.params.gapH0 = (this.params.gapH0 + dt * 240) % 3000;
        const valStr = String(Math.round(this.params.gapH0));
        document.getElementById('range-gapH0').value = valStr;
        document.getElementById('input-gapH0').value = valStr;
        this._updateTelemetry();
        this._updateProbeHUD(this.interaction.hover);
        this._render();
        this.animRafId = requestAnimationFrame(tick);
      };
      this.animRafId = requestAnimationFrame(tick);
    }

    _stopAnimation() {
      this.animating = false;
      if (this.animRafId) cancelAnimationFrame(this.animRafId);
      this.animRafId = null;
      document.getElementById('btn-animate').classList.remove('active');
      document.getElementById('btn-animate-label').textContent = '底膜扫描';
    }

    _clearCaliper() {
      this.interaction.caliperStart = null;
      this.interaction.caliperEnd = null;
      this._updateMeasureBadge();
    }

    _updateMeasureBadge() {
      const badge = document.getElementById('measure-badge');
      const { caliperStart: s, caliperEnd: e } = this.interaction;
      if (s && e) {
        document.getElementById('measure-val').textContent = `${Math.hypot(e.xUm - s.xUm, e.yUm - s.yUm).toFixed(2)} μm`;
        badge.classList.remove('hidden');
      } else {
        badge.classList.add('hidden');
      }
    }

    // -----------------------------------------------------------------------
    // 4. UI 状态同步与物理读数刷新
    // -----------------------------------------------------------------------

    _commitChange(activeInput = null) {
      this._syncUI(activeInput);
      this._render();
    }

    /** 刷新视场下方实时探针读数（坐标、厚度、光程差、级数、绝对反射率与 0–255 灰度） */
    _updateProbeHUD(phys) {
      const pt = phys || { xUm: 0, yUm: 0 };
      const t = evaluatePointTelemetry(pt.xUm, pt.yUm, this.params);
      const gain = this.params.incidentIntensity || 1.0;
      const dn255 = Math.round(Math.max(0, Math.min(1, t.reflectance * gain)) * 255);
      const satTag = t.reflectance * gain >= 1.0 ? ' 饱和' : '';

      document.getElementById('probe-title').textContent = !phys
        ? '移动鼠标探测视场内任意点（含开口外侧厚胶区）· 拖拽可测微距（当前显示中心点）'
        : t.inside ? '实时 AOI 探针读数（圆形开口内残胶区）' : '实时 AOI 探针读数（开口外侧厚光刻胶区）';
      document.getElementById('probe-xy').textContent = `${t.xUm.toFixed(1)}, ${t.yUm.toFixed(1)} μm`;
      document.getElementById('probe-r').textContent = `${t.rUm.toFixed(1)} μm`;
      document.getElementById('probe-h').textContent = `${t.hUm.toFixed(3)} μm`;
      document.getElementById('probe-opd').textContent = `${t.opdNm.toFixed(1)} nm`;
      document.getElementById('probe-k').textContent = `${t.orderK.toFixed(2)} 级`;
      document.getElementById('probe-i').textContent = `${(t.reflectance * 100).toFixed(1)}% (DN ${dn255}${satTag})`;
    }

    _updateTelemetry() {
      const m = computeOpticalMetrics(this.params);
      document.getElementById('metric-hmax-val').textContent = m.hMaxUm;
      document.getElementById('metric-kmax-val').textContent = m.totalOrders;
      document.getElementById('metric-range-val').textContent = m.reflRange;
      document.getElementById('metric-vis-val').textContent = m.visibility;
    }

    /** 按当前薄膜直径同步曲率半径 R 的量程、对数滑块位置、范围标签与快捷预设 */
    _syncRadiusRControl(activeInput) {
      const cfg = getRadiusRConfig(this.params.diameter);
      const clamped = Math.max(cfg.min, Math.min(cfg.max, this.params.radiusR));
      if (clamped !== this.params.radiusR) {
        this.params.radiusR = Number(clamped.toFixed(cfg.decimals));
      }

      const rangeEl = document.getElementById('range-radiusR');
      const inputEl = document.getElementById('input-radiusR');
      inputEl.min = String(cfg.min);
      inputEl.max = String(cfg.max);
      inputEl.step = String(cfg.step);
      if (inputEl !== activeInput) inputEl.value = this.params.radiusR.toFixed(cfg.decimals);
      rangeEl.value = String(radiusToSlider(this.params.radiusR, cfg.min, cfg.max));

      const hintEl = document.getElementById('radiusR-range-hint');
      if (hintEl) hintEl.textContent = `${cfg.min.toFixed(cfg.decimals)}–${cfg.max.toFixed(cfg.decimals)} mm`;

      // 仅在量程或预设列表随直径变化时重建按钮，避免拖动滑块时重复销毁 DOM
      const wrap = document.getElementById('radiusR-presets');
      if (this.radiusRConfigKey !== cfg.key) {
        this.radiusRConfigKey = cfg.key;
        wrap.innerHTML = '';
        for (const item of cfg.presets) {
          const btn = document.createElement('button');
          btn.type = 'button';
          btn.className = 'chip';
          btn.dataset.val = String(item.val);
          btn.textContent = item.label;
          btn.addEventListener('click', () => {
            this.params.radiusR = item.val;
            this._commitChange();
          });
          wrap.appendChild(btn);
        }
      }

      wrap.querySelectorAll('.chip').forEach((c) => {
        const v = Number(c.dataset.val);
        const tol = Math.max(cfg.step * 0.6, v * 0.015);
        c.classList.toggle('active', Math.abs(this.params.radiusR - v) <= tol);
      });
    }

    _syncUI(activeInput = null) {
      // 0) 优先同步曲率半径动态量程（必要时先钳位越界 R，再刷新后续物理读数）
      this._syncRadiusRControl(activeInput);

      const p = this.params;
      const geo = GEOMETRIES[p.geometry];
      const subOpt = getSubstrateOptics(p);

      // 1) 根据当前波长更新界面点缀主题色
      const root = document.documentElement;
      const swatchEl = document.getElementById('swatch-wavelength');
      if (p.lightMode === 'white') {
        root.style.setProperty('--accent', '#e2e8f0');
        root.style.setProperty('--accent-rgb', '226, 232, 240');
        root.style.setProperty('--accent-soft', 'rgba(226, 232, 240, 0.14)');
        swatchEl.style.background = 'conic-gradient(#ef4444, #facc15, #10b981, #38bdf8, #8b5cf6, #ef4444)';
        document.getElementById('pill-wavelength-val').textContent = '白光 D65';
      } else {
        const rgb = wavelengthToRGB(p.wavelength);
        root.style.setProperty('--accent', rgb.hex);
        root.style.setProperty('--accent-rgb', `${rgb.r255}, ${rgb.g255}, ${rgb.b255}`);
        root.style.setProperty('--accent-soft', `rgba(${rgb.r255}, ${rgb.g255}, ${rgb.b255}, 0.16)`);
        swatchEl.style.background = rgb.hex;
        document.getElementById('pill-wavelength-val').textContent = `${Math.round(p.wavelength)} nm`;
      }

      // 2) 顶部状态摘要与开关状态
      document.getElementById('pill-geometry-val').textContent = geo.shortName;
      document.getElementById('pill-diameter-val').textContent = `${Math.round(p.diameter)} μm`;
      document.getElementById('pill-index-val').textContent = `n = ${p.refractiveIndex.toFixed(2)}`;
      document.getElementById('pill-substrate-val').textContent = `${subOpt.material.name} ${subOpt.material.formula}`;

      document.getElementById('mono-controls').classList.toggle('hidden', p.lightMode === 'white');
      document.getElementById('white-notice').classList.toggle('hidden', p.lightMode !== 'white');

      const syncSeg = (attr, val) => document.querySelectorAll(`[data-${attr}]`).forEach((b) => b.classList.toggle('active', b.dataset[attr] === val));
      syncSeg('light', p.lightMode);
      syncSeg('profile', p.profileDir);
      syncSeg('fit', p.fitMode);
      syncSeg('crossscale', p.crossScale);

      for (const [id, flag] of [['btn-reticle', p.showReticle], ['btn-scale', p.showScale]]) {
        const el = document.getElementById(id);
        el.classList.toggle('active', flag);
        el.setAttribute('aria-pressed', String(flag));
      }

      // 3) 几何卡片、动态公式与子参数显示切换
      document.querySelectorAll('.geo-btn').forEach((b) => {
        const active = b.dataset.geometry === p.geometry;
        b.classList.toggle('active', active);
        b.setAttribute('aria-checked', String(active));
      });
      document.getElementById('geometry-desc').textContent = geo.patternDesc;
      document.getElementById('formula-display').textContent = p.profileDir === 'concave' ? geo.formulaConcave : geo.formulaConvex;
      document.getElementById('label-radiusR').textContent = p.geometry === 'ellipsoidal' ? '主曲率半径 Rₓ' : '曲率半径 R';
      document.querySelectorAll('[data-subparam]').forEach((el) => el.classList.toggle('hidden', !geo.subParams.includes(el.dataset.subparam)));
      document.getElementById('paraxial-note').classList.toggle('hidden', !isParaxialFallback(p));

      // 4) 同步全部滑块、数值输入框与预设高亮
      for (const [rangeId, inputId, key, , , dec] of SLIDER_BINDINGS) {
        const val = p[key];
        document.getElementById(rangeId).value = String(val);
        const inp = document.getElementById(inputId);
        if (inp !== activeInput) inp.value = dec === 0 ? String(Math.round(val)) : val.toFixed(dec);
      }

      for (const g of PRESET_GROUPS) {
        document.querySelectorAll(`#${g.id} .chip`).forEach((c) => {
          const match = Math.abs(p[g.key] - Number(c.dataset.val)) <= g.tol;
          c.classList.toggle('active', g.forceMono ? (p.lightMode === 'mono' && match) : match);
        });
      }

      // 5) 吸收光学常数读数与基底卡片读数
      const absReadout = document.getElementById('absorption-readout');
      if (absReadout) {
        absReadout.innerHTML =
          `<span>吸收系数 <strong>α = ${subOpt.alphaPerUm.toFixed(4)} μm⁻¹</strong></span>` +
          `<span>消光系数 <strong>k_f = ${subOpt.kf.toFixed(5)}</strong></span>` +
          `<span>外围双程透射 <strong>T₂H = ${(subOpt.outerRoundTripTrans * 100).toFixed(1)}%</strong></span>`;
      }

      document.querySelectorAll('#substrate-selector .substrate-btn').forEach((b) => {
        const active = b.dataset.substrate === p.substrate;
        b.classList.toggle('active', active);
        b.setAttribute('aria-checked', String(active));
      });
      const subReadout = document.getElementById('substrate-readout');
      if (subReadout) {
        const rOutVal = p.lightMode === 'white'
          ? getWhiteLightBundle(p.refractiveIndex, p.substrate, p.absorptionPct, p.outerThickness).outerPhotopicR
          : subOpt.rOuterMono;
        const dnOut = Math.round(Math.min(1, rOutVal * (p.incidentIntensity || 1.0)) * 255);
        const waveLabel = p.lightMode === 'white' ? '550nm' : `${Math.round(p.wavelength)}nm`;
        subReadout.innerHTML =
          `<span>基底：<strong>${subOpt.material.name} (${subOpt.material.formula})</strong></span>` +
          `<span>${subOpt.hasK ? '复折射率' : '折射率'} (${waveLabel}) <strong>nₛ = ${subOpt.indexStr}</strong></span>` +
          `<span>外围厚胶反射 <strong>R_out = ${(rOutVal * 100).toFixed(1)}% (DN ${dnOut})</strong></span>`;
      }

      this._updateTelemetry();
      this._updateProbeHUD(this.interaction.hover);
    }

    _render() {
      this.renderer.renderAll(this.params, this.interaction);
    }
  }

  window.addEventListener('DOMContentLoaded', () => {
    window.__newtonsRingsApp = new NewtonsRingsApp();
  });
})(window);
