(() => {
'use strict';

/* ── theme: apply saved preference before first paint ── */
try {
  const saved = localStorage.getItem('bs-theme');
  if (saved) document.documentElement.dataset.theme = saved;
} catch (e) {}

/* ── tiny helpers ── */
const $  = (s, c) => (c || document).querySelector(s);
const $$ = (s, c) => Array.from((c || document).querySelectorAll(s));
const TAU = Math.PI * 2;
const clamp = (v, a, b) => v < a ? a : v > b ? b : v;
const lerp  = (a, b, t) => a + (b - a) * t;
const sstep = (a, b, x) => { const t = clamp((x - a) / (b - a), 0, 1); return t * t * (3 - 2 * t); };
const ease  = t => 1 - Math.pow(1 - clamp(t, 0, 1), 3);
function rng(seed){ return () => { seed |= 0; seed = seed + 0x6D2B79F5 | 0; let t = Math.imul(seed ^ seed >>> 15, 1 | seed); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }
function toRgb(c){
  if (c[0] === '#'){ c = c.slice(1); if (c.length === 3) c = c.split('').map(x => x + x).join(''); return [parseInt(c.slice(0,2),16), parseInt(c.slice(2,4),16), parseInt(c.slice(4,6),16)]; }
  const m = c.match(/(\d+(?:\.\d+)?)/g); return m ? m.slice(0, 3).map(Number) : [0, 0, 0];
}
function mix(c1, c2, f){ const a = toRgb(c1), b = toRgb(c2); return `rgb(${Math.round(lerp(a[0],b[0],f))},${Math.round(lerp(a[1],b[1],f))},${Math.round(lerp(a[2],b[2],f))})`; }
function niceStep(raw){ const p = Math.pow(10, Math.floor(Math.log10(Math.max(raw, 1e-9)))); const m = raw / p; return (m < 1.5 ? 1 : m < 3.5 ? 2 : m < 7.5 ? 5 : 10) * p; }

/* ── toast ── */
let toastEl = null, toastTimer = 0;
function toast(msg){
  if (!toastEl){ toastEl = document.createElement('div'); toastEl.className = 'toast'; toastEl.id = 'toast'; toastEl.setAttribute('role','status'); document.body.appendChild(toastEl); }
  toastEl.textContent = msg;
  requestAnimationFrame(() => toastEl.classList.add('show'));
  clearTimeout(toastTimer);
  toastTimer = setTimeout(() => toastEl.classList.remove('show'), 2200);
}
function copyText(txt, msg){
  const done = () => toast(msg || 'Copied to clipboard');
  if (navigator.clipboard && navigator.clipboard.writeText){ navigator.clipboard.writeText(txt).then(done).catch(() => fallbackCopy(txt, done)); }
  else fallbackCopy(txt, done);
}
function fallbackCopy(txt, done){
  const ta = document.createElement('textarea'); ta.value = txt; ta.style.cssText = 'position:fixed;opacity:0';
  document.body.appendChild(ta); ta.select();
  try { document.execCommand('copy'); } catch (e) {}
  ta.remove(); done();
}

/* ── theme toggle ── */
const themeBtn = $('#themeBtn');
if (themeBtn) themeBtn.addEventListener('click', () => {
  const next = document.documentElement.dataset.theme === 'dark' ? 'light' : 'dark';
  document.documentElement.dataset.theme = next;
  try { localStorage.setItem('bs-theme', next); } catch (e) {}
});

/* ── mobile menu ── */
const mobBtn = $('#mobBtn'), mobMenu = $('#mobMenu');
let backdrop = $('.mob-menu-backdrop');
if (!backdrop){ backdrop = document.createElement('div'); backdrop.className = 'mob-menu-backdrop'; document.body.appendChild(backdrop); }
function setMenu(open){
  if (!mobBtn || !mobMenu) return;
  mobBtn.classList.toggle('open', open);
  mobMenu.classList.toggle('open', open);
  backdrop.classList.toggle('open', open);
  document.body.classList.toggle('menu-open', open);
  mobBtn.setAttribute('aria-expanded', open ? 'true' : 'false');
}
if (mobBtn && mobMenu){
  mobBtn.addEventListener('click', () => setMenu(!mobMenu.classList.contains('open')));
  backdrop.addEventListener('click', () => setMenu(false));
  $$('a', mobMenu).forEach(a => a.addEventListener('click', () => setMenu(false)));
  addEventListener('keydown', e => { if (e.key === 'Escape') setMenu(false); });
}

/* ── scroll rail + nav auto-hide ── */
const nav = $('#topnav'), rail = $('#scrollRail');
let lastY = scrollY;
addEventListener('scroll', () => {
  const y = scrollY, max = document.documentElement.scrollHeight - innerHeight;
  if (rail) rail.style.transform = `scaleX(${max > 0 ? clamp(y / max, 0, 1) : 0})`;
  if (nav){
    nav.classList.toggle('scrolled', y > 8);
    if (y > lastY && y > 140 && !document.body.classList.contains('menu-open')) nav.classList.add('nav-hidden');
    else nav.classList.remove('nav-hidden');
  }
  lastY = y;
}, { passive: true });

/* ── active nav link & click highlight ── */
const navLinks = $$('.nav-links a, .mob-menu a');
let navClickLock = false, navClickTimer = 0;
function setActiveNav(targetHref){
  if (!targetHref) return;
  navLinks.forEach(a => {
    const matches = a.getAttribute('href') === targetHref;
    a.classList.toggle('active', matches);
    if (matches) a.setAttribute('aria-current', 'page');
    else a.removeAttribute('aria-current');
  });
}
navLinks.forEach(a => {
  a.addEventListener('click', () => {
    const href = a.getAttribute('href');
    if (!href) return;
    setActiveNav(href);
    if (href.startsWith('#')){
      navClickLock = true;
      clearTimeout(navClickTimer);
      navClickTimer = setTimeout(() => { navClickLock = false; }, 900);
    }
  });
});
function updateScrollSpy(){
  if (navClickLock) return;
  const hashLinks = navLinks.filter(a => a.getAttribute('href')?.startsWith('#'));
  if (!hashLinks.length) return;
  const y = scrollY;
  const maxScroll = document.documentElement.scrollHeight - innerHeight;
  if (y >= maxScroll - 40){
    const last = hashLinks[hashLinks.length - 1];
    if (last) setActiveNav(last.getAttribute('href'));
    return;
  }
  if (y < 120){
    const first = hashLinks[0];
    if (first) setActiveNav(first.getAttribute('href'));
    return;
  }
  const sections = [];
  hashLinks.forEach(a => {
    const href = a.getAttribute('href');
    const el = href && href.length > 1 ? $(href) : null;
    if (el) sections.push({ el, href });
  });
  let bestHref = '';
  let bestScore = -1e9;
  const mid = innerHeight * 0.35;
  for (const sec of sections){
    const r = sec.el.getBoundingClientRect();
    if (r.bottom > 0 && r.top < innerHeight){
      const coversMid = r.top <= mid && r.bottom >= mid;
      const score = coversMid ? 1000 - Math.abs(r.top) : -Math.abs(r.top - mid);
      if (score > bestScore){
        bestScore = score;
        bestHref = sec.href;
      }
    }
  }
  if (bestHref) setActiveNav(bestHref);
}
addEventListener('scroll', updateScrollSpy, { passive: true });
addEventListener('resize', updateScrollSpy, { passive: true });
requestAnimationFrame(updateScrollSpy);

/* ── copy buttons ── */
document.addEventListener('click', e => {
  const cp = e.target.closest('[data-copy]');
  if (cp){ copyText(cp.dataset.copy, cp.dataset.copyMsg || 'Copied to clipboard'); }
});

/* ── last updated ── */
const lu = $('#lastUpdated');
if (lu){
  try {
    const d = new Date(document.lastModified);
    lu.textContent = 'UPDATED ' + d.toISOString().slice(0, 10);
  } catch (e) { lu.textContent = ''; }
}

/* ── publication cite / bibtex delegation ── */
document.addEventListener('click', e => {
  const citeBtn = e.target.closest('.pub-cite > .pub-link, .pub-cite > button');
  if (citeBtn){
    const wrap = citeBtn.closest('.pub-cite');
    const wasOpen = wrap.classList.contains('open');
    $$('.pub-cite.open').forEach(c => c.classList.remove('open'));
    if (!wasOpen) wrap.classList.add('open');
    return;
  }
  const fmt = e.target.closest('.pub-cite-menu button');
  if (fmt){
    const item = fmt.closest('.pub-item');
    let txt = '';
    const bib = item && item.querySelector('.pub-bibtex pre');
    if (fmt.dataset.format === 'bib' && bib) txt = bib.textContent;
    else if (item){
      const t = item.querySelector('.pub-title'), a = item.querySelector('.pub-authors'),
            v = item.querySelector('.pub-venue'), y = item.querySelector('.pub-year');
      txt = [a && a.textContent.trim(), t && t.textContent.trim(), v && v.textContent.trim(), y && y.textContent.trim()].filter(Boolean).join('. ') + '.';
    }
    if (txt) copyText(txt, 'Citation copied');
    $$('.pub-cite.open').forEach(c => c.classList.remove('open'));
    return;
  }
  const bibTgl = e.target.closest('.pub-link[data-bibtex]');
  if (bibTgl){
    const item = bibTgl.closest('.pub-item');
    const box = item && item.querySelector('.pub-bibtex');
    if (box) box.classList.toggle('open');
    return;
  }
  const bibCp = e.target.closest('.pub-bibtex-copy');
  if (bibCp){
    const pre = bibCp.closest('.pub-bibtex').querySelector('pre');
    if (pre) copyText(pre.textContent, 'BibTeX copied');
    return;
  }
  if (!e.target.closest('.pub-cite')) $$('.pub-cite.open').forEach(c => c.classList.remove('open'));
});

/* ==========================================================================
   STRICT SINGLE-ACTIVE NAVIGATION MANAGER
   ========================================================================== */
(function initActiveNavManager() {
  const desktopLinks = Array.from(document.querySelectorAll('.nav-links a'));
  const mobileLinks  = Array.from(document.querySelectorAll('.mob-menu a'));
  const allLinks     = [...desktopLinks, ...mobileLinks];

  if (!allLinks.length) return;

  let isClickLocked = false;
  let clickLockTimer = null;

  /**
   * Normalizes any href, hash, or path into a standardized section/page ID.
   * Examples:
   *   "#cv"                 -> "cv"
   *   "cv.html"             -> "cv"
   *   "/publications"       -> "publications"
   *   "index.html#research" -> "research"
   */
  function normalizeTarget(url) {
    if (!url) return '';
    const hashIndex = url.indexOf('#');
    if (hashIndex !== -1 && url.length > hashIndex + 1) {
      return url.slice(hashIndex + 1).toLowerCase().replace(/[^a-z0-9_-]/g, '');
    }
    const cleanPath = url.split(/[?#]/)[0].replace(/\\/g, '/');
    const segments = cleanPath.split('/').filter(Boolean);
    const filename = segments.pop() || '';
    return filename.replace(/\.html?$/i, '').toLowerCase().replace(/[^a-z0-9_-]/g, '');
  }

  /**
   * Strictly enforces that ONLY ONE item is active across desktop and mobile.
   * Wipes every link first to guarantee mutual exclusivity.
   */
  function setActiveNavItem(rawTarget) {
    const cleanTarget = normalizeTarget(rawTarget);
    if (!cleanTarget) return;

    let matchedDesktop = null;
    let matchedMobile  = null;

    // 1. Locate the exact matching link
    desktopLinks.forEach(link => {
      const linkTarget = normalizeTarget(link.getAttribute('href') || link.hash || '');
      if (linkTarget && linkTarget === cleanTarget) {
        matchedDesktop = link;
      }
    });

    mobileLinks.forEach(link => {
      const linkTarget = normalizeTarget(link.getAttribute('href') || link.hash || '');
      if (linkTarget && linkTarget === cleanTarget) {
        matchedMobile = link;
      }
    });

    // 2. ABSOLUTE EXCLUSIVITY: Strip .active and aria-current from ALL links
    allLinks.forEach(link => {
      link.classList.remove('active');
      link.removeAttribute('aria-current');
    });

    // 3. Apply active styling ONLY to the single matched item
    if (matchedDesktop) {
      matchedDesktop.classList.add('active');
      matchedDesktop.setAttribute('aria-current', 'page');
    }
    if (matchedMobile) {
      matchedMobile.classList.add('active');
      matchedMobile.setAttribute('aria-current', 'page');
    }
  }

  /**
   * Resolve active target from window.location (Hash > Pathname)
   */
  function getActiveFromLocation() {
    if (window.location.hash && window.location.hash.length > 1) {
      return normalizeTarget(window.location.hash);
    }
    const pathTarget = normalizeTarget(window.location.pathname);
    if (pathTarget && pathTarget !== 'index') {
      return pathTarget;
    }
    return '';
  }

  /**
   * Gather all in-page sections referenced by navigation links
   */
  const sectionMap = new Map();
  desktopLinks.forEach(link => {
    const href = link.getAttribute('href') || '';
    if (href.includes('#')) {
      const id = href.split('#')[1];
      const el = document.getElementById(id);
      if (el) {
        sectionMap.set(id.toLowerCase(), el);
      }
    }
  });

  const sectionEntries = Array.from(sectionMap.entries());

  /**
   * Deterministic Scroll Spy:
   * Uses a single focal scanline at 35% viewport height.
   * Guarantees that only ONE section can win, even if multiple are visible.
   */
  function updateScrollSpy() {
    if (isClickLocked || !sectionEntries.length) return;

    const scrollY = window.scrollY || window.pageYOffset;
    const viewportHeight = window.innerHeight;
    const docHeight = document.documentElement.scrollHeight;

    // Boundary: Top of page -> First section
    if (scrollY < 120) {
      setActiveNavItem(sectionEntries[0][0]);
      return;
    }

    // Boundary: Bottom of page -> Last section
    if (scrollY + viewportHeight >= docHeight - 40) {
      setActiveNavItem(sectionEntries[sectionEntries.length - 1][0]);
      return;
    }

    // Single focal reading line
    const focalY = scrollY + viewportHeight * 0.35;
    let winningId = null;

    for (const [id, el] of sectionEntries) {
      const top = el.offsetTop;
      const bottom = top + el.offsetHeight;
      if (focalY >= top && focalY < bottom) {
        winningId = id;
        break;
      }
    }

    // Fallback: Closest section boundary
    if (!winningId) {
      let minDistance = Infinity;
      for (const [id, el] of sectionEntries) {
        const dist = Math.abs(el.offsetTop - focalY);
        if (dist < minDistance) {
          minDistance = dist;
          winningId = id;
        }
      }
    }

    if (winningId) {
      setActiveNavItem(winningId);
    }
  }

  // Click handling: Immediate switch + temporary scroll spy lock
  allLinks.forEach(link => {
    link.addEventListener('click', function () {
      const href = this.getAttribute('href') || '';
      const targetId = normalizeTarget(href);

      if (targetId) {
        setActiveNavItem(targetId);

        // Lock scroll spy during smooth-scroll animation (850ms)
        isClickLocked = true;
        clearTimeout(clickLockTimer);
        clickLockTimer = setTimeout(() => {
          isClickLocked = false;
          if (sectionEntries.length) updateScrollSpy();
        }, 850);
      }
    });
  });

  // Scroll event with requestAnimationFrame throttling
  let scrollTicking = false;
  window.addEventListener('scroll', () => {
    if (!scrollTicking && !isClickLocked && sectionEntries.length > 0) {
      window.requestAnimationFrame(() => {
        updateScrollSpy();
        scrollTicking = false;
      });
      scrollTicking = true;
    }
  }, { passive: true });

  // Browser History Navigation (Back / Forward)
  window.addEventListener('popstate', () => {
    const target = getActiveFromLocation();
    if (target) {
      setActiveNavItem(target);
    } else if (sectionEntries.length) {
      updateScrollSpy();
    }
  });

  window.addEventListener('hashchange', () => {
    const target = getActiveFromLocation();
    if (target) {
      setActiveNavItem(target);
    }
  });

  // Initial Load Resolution
  function initNav() {
    const initialTarget = getActiveFromLocation();
    if (initialTarget) {
      setActiveNavItem(initialTarget);
    } else if (sectionEntries.length) {
      updateScrollSpy();
    } else if (desktopLinks.length) {
      setActiveNavItem(desktopLinks[0].getAttribute('href'));
    }
  }

  if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', initNav);
  } else {
    initNav();
  }
})();

/* ══════════════════  HERO  ══════════════════ */
function initBioHero(){
  const banner = $('.banner');
  if (!banner) return;
  let canvas = banner.querySelector('.banner-canvas');
  if (!canvas){ canvas = document.createElement('canvas'); canvas.className = 'banner-canvas'; banner.prepend(canvas); }
  const ctx = canvas.getContext('2d');
  if (!ctx) return;
  const MONO = '"JetBrains Mono",monospace';
  const reduced = matchMedia('(prefers-reduced-motion: reduce)').matches;
  const VEIL = 0.30;

  const scene = document.createElement('canvas');
  const sctx = scene.getContext('2d');
  let C = sctx;
  let pal;

  function readPal(){
    const cs = getComputedStyle(document.documentElement);
    const g = v => cs.getPropertyValue(v).trim();
    const bg = g('--banner-bg') || '#FCFBF7';
    const L = (c, f) => mix(c, bg, f);
    const ink0  = g('--banner-ink') || '#0e1116';
    const acc0  = g('--accent')    || '#1434ff';
    const acc20 = g('--accent-2')  || '#e03c16';
    const acc30 = g('--accent-3')  || '#0b8a7f';
    const faint0 = g('--text-faint') || '#636875';
    pal = {
      bg,
      ink:   L(ink0, 0.16),
      acc:   L(acc0, 0.28),
      acc2:  L(acc20, 0.28),
      acc3:  L(acc30, 0.24),
      faint: L(faint0, 0.38),
      rule:  L(g('--rule') || '#cac5b8', 0.30)
    };
    pal.colH = L(acc0, 0.44);
    pal.colE = L(acc30, 0.40);
    pal.colL = L(faint0, 0.52);
    pal.lig  = L(acc20, 0.25);
    pal.gray = L(faint0, 0.55);
    pal.base = { A: pal.colE, C: pal.acc, G: L(acc20, 0.20), T: L(acc20, 0.50) };
    pal.cpk = {
      C: L(ink0, 0.12),
      O: '#dc2626',
      N: '#2563eb',
      S: '#d97706',
      H: '#9ca3af'
    };
  }
  readPal();

  const gRot  = now => 0.6 + (now || performance.now()) * 0.00032;
  const gTilt = now => -0.34 + Math.sin((now || performance.now()) * 0.00021) * 0.10;  // breathing camera tilt

  let W = 0, H = 0, DPR = 1;
  function resize(){
    const r = banner.getBoundingClientRect();
    W = Math.max(1, Math.round(r.width  || banner.offsetWidth || 300));
    H = Math.max(1, Math.round(r.height || 200));
    DPR = Math.min(2, devicePixelRatio || 1);
    canvas.width  = Math.round(W * DPR);
    canvas.height = Math.round(H * DPR);
    ctx.setTransform(DPR, 0, 0, DPR, 0, 0);
    scene.width = canvas.width; scene.height = canvas.height;
    sctx.setTransform(DPR, 0, 0, DPR, 0, 0);
    ctx.fillStyle = pal.bg; ctx.fillRect(0, 0, W, H);
    dockDirty = true;
    snapReady = false;
    if (reduced) renderStatic();
  }

  /* ══ LIGHTING / DEPTH SYSTEM ══ */

  /* staged backdrop: overhead key light + drifting ambient glow + vignette */
  function paintBackdrop(g, now){
    g.fillStyle = pal.bg;
    g.fillRect(0, 0, W, H);
    // overhead key light (soft studio lamp from above)
    const lg = g.createLinearGradient(0, 0, 0, H);
    lg.addColorStop(0,   mix(pal.bg, '#ffffff', 0.055));
    lg.addColorStop(0.5, mix(pal.bg, '#ffffff', 0.012));
    lg.addColorStop(1,   mix(pal.bg, '#000000', 0.05));
    g.fillStyle = lg; g.fillRect(0, 0, W, H);
    // slowly drifting ambient glow — the scene feels alive even between beats
    const gx = W * 0.5 + Math.sin((now || 0) * 0.00007) * W * 0.08;
    const gy = H * 0.42 + Math.cos((now || 0) * 0.00005) * H * 0.05;
    const rg = g.createRadialGradient(gx, gy, 0, gx, gy, Math.max(W, H) * 0.7);
    rg.addColorStop(0,    mix(pal.bg, '#ffffff', 0.05));
    rg.addColorStop(0.55, pal.bg);
    rg.addColorStop(1,    pal.bg);
    g.fillStyle = rg; g.fillRect(0, 0, W, H);
    // vignette — pulls the eye to center, adds physical framing
    const vr = Math.hypot(W, H) * 0.55;
    const vg = g.createRadialGradient(W * 0.5, H * 0.5, Math.min(W, H) * 0.4, W * 0.5, H * 0.5, vr);
    vg.addColorStop(0, pal.bg);
    vg.addColorStop(1, mix(pal.bg, '#000000', 0.06));
    g.fillStyle = vg; g.fillRect(0, 0, W, H);
  }

  /* accent halo behind a subject — separates molecule from backdrop */
  function halo(cx, cy, r, a){
    if (r < 8 || a <= 0.01) return;
    const g = C.createRadialGradient(cx, cy, r * 0.25, cx, cy, r);
    g.addColorStop(0,   mix(pal.acc, pal.bg, 0.90));
    g.addColorStop(0.6, mix(pal.acc, pal.bg, 0.96));
    g.addColorStop(1,   pal.bg);
    C.globalAlpha = a; C.fillStyle = g;
    C.beginPath(); C.arc(cx, cy, r, 0, TAU); C.fill();
    C.globalAlpha = 1;
  }

  /* soft elliptical floor shadow */
  function floorShadow(cx, cy, w, h, a){
    if (w < 4 || a <= 0.01) return;
    C.save();
    C.translate(cx, cy);
    C.scale(1, clamp(h / w, 0.08, 1));
    const g = C.createRadialGradient(0, 0, 0, 0, 0, w);
    g.addColorStop(0,   mix(pal.ink, pal.bg, 0.25));
    g.addColorStop(0.5, mix(pal.ink, pal.bg, 0.65));
    g.addColorStop(1,   pal.bg);
    C.globalAlpha = a;
    C.fillStyle = g;
    C.beginPath(); C.arc(0, 0, w, 0, TAU); C.fill();
    C.restore();
    C.globalAlpha = 1;
  }

  /* three-point lit sphere: hot key-light specular + colored body + rim bounce */
  function ball(x, y, r, col, a, glow){
    r = Math.max(r, 0.7);
    const al = a == null ? 1 : a;
    C.globalAlpha = al;
    if (glow){ C.shadowColor = col; C.shadowBlur = Math.min(12, r * 2.6); }
    if (r < 4.5){
      // fast path: flat body + specular dot (keeps 1000+ residue structures at 60fps)
      C.fillStyle = col;
      C.beginPath(); C.arc(x, y, r, 0, TAU); C.fill();
      C.globalAlpha = al * 0.75;
      C.fillStyle = mix(col, '#ffffff', 0.75);
      C.beginPath(); C.arc(x - r * 0.34, y - r * 0.36, Math.max(0.5, r * 0.3), 0, TAU); C.fill();
    } else {
      const g = C.createRadialGradient(x - r * 0.40, y - r * 0.42, r * 0.05, x, y, r * 1.12);
      g.addColorStop(0,    mix(col, '#ffffff', 0.85)); // specular core
      g.addColorStop(0.16, mix(col, '#ffffff', 0.34)); // key falloff
      g.addColorStop(0.45, col);                        // true body color
      g.addColorStop(0.80, mix(col, '#000000', 0.24)); // occlusion
      g.addColorStop(1,    mix(col, '#000000', 0.50)); // terminator
      C.fillStyle = g;
      C.beginPath(); C.arc(x, y, r, 0, TAU); C.fill();
      // rim / bounce light on the lower-right crescent
      C.globalAlpha = al * 0.20;
      C.strokeStyle = mix(col, '#ffffff', 0.45);
      C.lineWidth = Math.max(0.7, r * 0.18);
      C.beginPath(); C.arc(x, y, r * 0.90, 0.35, 1.25); C.stroke();
    }
    if (glow) C.shadowBlur = 0;
    C.globalAlpha = 1;
  }

  /* ── realistic (α/β)8 TIM barrel (authentic β-galactosidase fold fallback) ── */
  function buildProtein(){
    const P = [];
    const RB = rng(1010);
    const push = (px, py, pz, t, rn) => {
      P.push({ x: px, y: py, z: pz, t, rn: rn || 'ALA', rs: P.length + 1, b: 0.2 + RB() * 0.6, aa: 'A' });
    };
    const N_BLADES = 8;
    const rStrand = 11.5, rHelix = 22.0, hLen = 14.0;
    for (let b = 0; b < N_BLADES; b++){
      const a0 = (b / N_BLADES) * TAU;
      const a1 = ((b + 0.5) / N_BLADES) * TAU;
      for (let k = 0; k < 6; k++){
        const frac = k / 5;
        const ang = a0 + frac * 0.18;
        push(Math.cos(ang) * (rStrand + (k % 2 ? 0.4 : -0.4)), lerp(-hLen, hLen, frac), Math.sin(ang) * (rStrand + (k % 2 ? 0.4 : -0.4)), 'E', 'VAL');
      }
      for (let k = 1; k <= 4; k++){
        const frac = k / 4;
        const ang = lerp(a0, a1, frac);
        const r = lerp(rStrand, rHelix, frac);
        push(Math.cos(ang) * r, hLen + Math.sin(frac * Math.PI) * 3.2, Math.sin(ang) * r, 'L', 'GLY');
      }
      for (let k = 0; k < 11; k++){
        const frac = k / 10;
        const hA = a1 + k * 0.42;
        push(Math.cos(a1) * rHelix + Math.cos(hA) * 2.8, lerp(hLen, -hLen, frac), Math.sin(a1) * rHelix + Math.sin(hA) * 2.8, 'H', 'LEU');
      }
      const nextA = ((b + 1) / N_BLADES) * TAU;
      for (let k = 1; k <= 3; k++){
        const frac = k / 3;
        const ang = lerp(a1, nextA, frac);
        const r = lerp(rHelix, rStrand, frac);
        push(Math.cos(ang) * r, -hLen - Math.sin(frac * Math.PI) * 2.8, Math.sin(ang) * r, 'L', 'SER');
      }
    }
    let mx = 0, my = 0, mz = 0;
    P.forEach(p => { mx += p.x; my += p.y; mz += p.z; });
    mx /= P.length; my /= P.length; mz /= P.length;
    P.forEach((p, i) => { p.x -= mx; p.y -= my; p.z -= mz; p.i = i; });
    return P;
  }

  let PROT = buildProtein();
  let extent = 1;
  function computeExtent(){
    extent = 1;
    PROT.forEach(p => { extent = Math.max(extent, Math.hypot(p.x, p.y, p.z)); });
    if (extent < 1e-3) extent = 1;
  }
  computeExtent();

  /* desktop-boosted protein scale */
  const PS = () => {
    const isDesk = W > 768;
    const effH = isDesk ? Math.min(H * 0.94, W * 0.48) : H * 0.76;
    return effH / (extent * 1.82);
  };
  const PSS = () => PS() * 1.26;

  /* ── real structure parser: assets/8Q2H.pdb (β-galactosidase) ── */
  const AA1 = { ALA:'A',ARG:'R',ASN:'N',ASP:'D',CYS:'C',GLN:'Q',GLU:'E',GLY:'G',HIS:'H',ILE:'I',LEU:'L',LYS:'K',MET:'M',PHE:'F',PRO:'P',SER:'S',THR:'T',TRP:'W',TYR:'Y',VAL:'V' };
  const AA20 = 'ARNDCQEGHILKMFPSTWYV';
  let pdbMeta = { loaded: false, id: '8Q2H', chain: '', res: 0 };
  let pdbSeq = (() => { const R = rng(555); return Array.from({ length: 44 }, () => AA20[(R() * 20) | 0]).join(''); })();

  function parsePDB(text){
    if (!text || typeof text !== 'string') return null;
    const lines = text.split(/\r?\n/);
    const chains = {}, sec = [];
    for (let i = 0; i < lines.length; i++){
      const ln = lines[i];
      if (ln.length < 26) continue;
      const tag = ln.substr(0, 6).trim();
      if (tag === 'ATOM' || tag === 'HETATM'){
        const atom = ln.substr(12, 4).trim().toUpperCase();
        if (atom !== 'CA') continue;
        const alt = ln.charAt(16);
        if (alt !== ' ' && alt !== 'A' && alt !== '1' && alt !== '') continue;
        const ch = ln.charAt(21).trim() || 'A';
        const rs = parseInt(ln.substr(22, 4), 10);
        const rn = ln.substr(17, 3).trim().toUpperCase();
        const x = parseFloat(ln.substr(30, 8));
        const y = parseFloat(ln.substr(38, 8));
        const z = parseFloat(ln.substr(46, 8));
        if (!isFinite(x) || !isFinite(y) || !isFinite(z)) continue;
        const b = ln.length >= 66 ? (parseFloat(ln.substr(60, 6)) || 0) : 0;
        (chains[ch] = chains[ch] || []).push({ x, y, z, rs, rn, b, aa: AA1[rn] || 'A' });
      } else if (tag === 'HELIX'){
        const ch = ln.charAt(19).trim() || 'A';
        const from = parseInt(ln.substr(21, 4), 10);
        const to = parseInt(ln.substr(33, 4), 10);
        if (isFinite(from) && isFinite(to)) sec.push({ t: 'H', ch, from, to });
      } else if (tag === 'SHEET'){
        const ch = ln.charAt(21).trim() || 'A';
        const from = parseInt(ln.substr(22, 4), 10);
        const to = parseInt(ln.substr(33, 4), 10);
        if (isFinite(from) && isFinite(to)) sec.push({ t: 'E', ch, from, to });
      }
    }
    const keys = Object.keys(chains);
    if (!keys.length) return null;
    keys.sort((a, b) => chains[b].length - chains[a].length);
    const ch = keys[0];
    const rawRes = chains[ch];
    if (!rawRes || rawRes.length < 20) return null;
    const res = [];
    for (let i = 0; i < rawRes.length; i++){
      if (i === 0 || rawRes[i].rs !== rawRes[i - 1].rs){
        res.push(rawRes[i]);
      }
    }
    let hasSecHeaders = false;
    for (let i = 0; i < sec.length; i++){
      if (sec[i].ch === ch){ hasSecHeaders = true; break; }
    }
    if (hasSecHeaders){
      res.forEach(r => {
        let t = 'L';
        for (let s = 0; s < sec.length; s++){
          if (sec[s].ch === ch && r.rs >= sec[s].from && r.rs <= sec[s].to){
            t = sec[s].t;
            break;
          }
        }
        r.t = t;
      });
    } else {
      const N = res.length;
      const isH = new Uint8Array(N);
      const isE = new Uint8Array(N);
      for (let i = 0; i < N - 4; i++){
        const d13 = Math.hypot(res[i].x - res[i+3].x, res[i].y - res[i+3].y, res[i].z - res[i+3].z);
        const d14 = Math.hypot(res[i].x - res[i+4].x, res[i].y - res[i+4].y, res[i].z - res[i+4].z);
        if (d13 >= 4.6 && d13 <= 5.8 && d14 >= 5.5 && d14 <= 7.2){
          isH[i] = isH[i+1] = isH[i+2] = isH[i+3] = 1;
        }
        const d12 = Math.hypot(res[i].x - res[i+2].x, res[i].y - res[i+2].y, res[i].z - res[i+2].z);
        if (d12 >= 6.1 && d12 <= 7.5 && d13 >= 8.6 && d13 <= 10.8){
          isE[i] = isE[i+1] = isE[i+2] = 1;
        }
      }
      for (let i = 0; i < N; i++){
        res[i].t = isH[i] ? 'H' : isE[i] ? 'E' : 'L';
      }
    }
    let mx = 0, my = 0, mz = 0;
    res.forEach(p => { mx += p.x; my += p.y; mz += p.z; });
    mx /= res.length; my /= res.length; mz /= res.length;
    res.forEach((p, i) => { p.x -= mx; p.y -= my; p.z -= mz; p.i = i; });
    let bmin = 1e9, bmax = -1e9;
    res.forEach(p => { bmin = Math.min(bmin, p.b); bmax = Math.max(bmax, p.b); });
    const span = Math.max(1e-6, bmax - bmin);
    res.forEach(p => { p.b = (p.b - bmin) / span; });
    return { P: res, seq1: res.map(r => r.aa).join(''), ch, resCount: res.length };
  }

  function applyPDB(d){
    if (!d || d.P.length < 20) return;
    PROT = d.P;
    computeExtent();
    pdbSeq = d.seq1;
    pdbMeta = { loaded: true, id: '8Q2H', chain: d.ch, res: d.resCount };
    buildDiffNoise();
    dockDirty = true;
    snapReady = false;
    if (reduced) renderStatic();
  }

  function loadPDB(){
    const urls = ['assets/8Q2H.pdb', './assets/8Q2H.pdb', '/assets/8Q2H.pdb', '../assets/8Q2H.pdb'];
    const tryFetch = i => {
      if (i >= urls.length){ tryXHR(0); return; }
      fetch(urls[i])
        .then(r => { if (!r.ok) throw new Error('HTTP ' + r.status); return r.text(); })
        .then(t => {
          const parsed = parsePDB(t);
          if (parsed && parsed.P.length >= 20) applyPDB(parsed);
          else tryFetch(i + 1);
        })
        .catch(() => tryFetch(i + 1));
    };
    const tryXHR = i => {
      if (i >= urls.length) return;
      try {
        const xhr = new XMLHttpRequest();
        xhr.open('GET', urls[i], true);
        xhr.onload = () => {
          if (xhr.status === 200 || (xhr.status === 0 && xhr.responseText.length > 1000)){
            const parsed = parsePDB(xhr.responseText);
            if (parsed && parsed.P.length >= 20) applyPDB(parsed);
            else tryXHR(i + 1);
          } else {
            tryXHR(i + 1);
          }
        };
        xhr.onerror = () => tryXHR(i + 1);
        xhr.send();
      } catch (e) { tryXHR(i + 1); }
    };
    try { tryFetch(0); } catch (e) { tryXHR(0); }
  }

  let diffNoise = [];
  function buildDiffNoise(){
    const R = rng(999);
    const g = () => (R() + R() + R() + R() - 2) * 1.7;
    diffNoise = PROT.map(() => ({ x: g(), y: g(), z: g() }));
  }
  buildDiffNoise();

  /* projection with atmospheric depth cue (near atoms slightly larger) */
  function project(P, ry, rx, cx, cy, s, jigAmp, t, persp){
    const cy1 = Math.cos(ry), sy1 = Math.sin(ry), cx1 = Math.cos(rx), sx1 = Math.sin(rx);
    const pf = persp == null ? 0.15 : persp;
    const ex = extent || 1;
    return P.map(p => {
      let px = p.x, py = p.y, pz = p.z;
      if (jigAmp){ px += Math.sin(t * 0.004 + p.i * 1.7) * jigAmp; py += Math.sin(t * 0.0031 + p.i * 2.3) * jigAmp; pz += Math.cos(t * 0.0036 + p.i * 1.1) * jigAmp; }
      const X = px * cy1 + pz * sy1, Z1 = -px * sy1 + pz * cy1;
      const Y = py * cx1 - Z1 * sx1, Z = py * sx1 + Z1 * cx1;
      return { sx: cx + X * s, sy: cy + Y * s, z: Z, k: 1 + (Z / ex) * pf, t: p.t, i: p.i, b: p.b, rs: p.rs, rn: p.rn, aa: p.aa };
    });
  }

  function resCol(t){ return t === 'H' ? pal.colH : t === 'E' ? pal.colE : pal.colL; }
  function bRamp(v){ return v < 0.5 ? mix(pal.acc, pal.bg, v * 0.9) : mix(pal.bg, pal.acc2, (v - 0.5) * 1.7); }

  /* depth-lit protein: contact shadows, fog, perspective radii */
  function drawProtein(pts, s, rScale, colFn){
    const rr = Math.max(1.5, s * (rScale || 0.82));
    const col = colFn || (p => resCol(p.t));
    let zMin = 1e9, zMax = -1e9;
    pts.forEach(p => { zMin = Math.min(zMin, p.z); zMax = Math.max(zMax, p.z); });
    const zSpan = Math.max(1, zMax - zMin);
    const depth = z => (z - zMin) / zSpan;
    const fogCol = (c, d) => mix(c, pal.bg, (1 - d) * 0.40);

    // soft contact shadows — near atoms shade their neighbors (ambient occlusion feel)
    if (pts.length <= 900){
      const shCol = mix(pal.ink, pal.bg, 0.50);
      pts.forEach(p => {
        const rk = rr * (p.k || 1);
        C.globalAlpha = 0.09 + depth(p.z) * 0.09;
        C.fillStyle = shCol;
        C.beginPath(); C.arc(p.sx + rk * 0.20, p.sy + rk * 0.26, rk * 1.3, 0, TAU); C.fill();
      });
      C.globalAlpha = 1;
    }

    const bonds = [];
    for (let i = 0; i < pts.length - 1; i++){
      const a = pts[i], b = pts[i + 1];
      if (a.rs != null && b.rs != null && Math.abs(b.rs - a.rs) > 2) continue;
      bonds.push([a, b]);
    }
    bonds.sort((a, b) => (a[0].z + a[1].z) - (b[0].z + b[1].z));
    C.lineCap = 'round';
    bonds.forEach(([a, b]) => {
      const dep = depth((a.z + b.z) / 2);
      C.globalAlpha = 0.50 + dep * 0.40;
      C.strokeStyle = fogCol(mix(col(a), '#000000', 0.10), dep);
      C.lineWidth = Math.max(1, s * 0.55 * ((a.k || 1) + (b.k || 1)) / 2);
      C.beginPath(); C.moveTo(a.sx, a.sy); C.lineTo(b.sx, b.sy); C.stroke();
    });
    C.globalAlpha = 1;

    pts.slice().sort((a, b) => a.z - b.z).forEach(p => {
      const dep = depth(p.z);
      ball(p.sx, p.sy,
           rr * (p.k || 1) * (0.88 + dep * 0.24),
           fogCol(col(p), dep),
           0.70 + dep * 0.30);
    });
  }

  /* ── 3D coordinate frame widget ── */
  function drawGimbal(cx, cy, ry, rx, sz){
    sz = sz || 16;
    const cy1 = Math.cos(ry), sy1 = Math.sin(ry), cx1 = Math.cos(rx), sx1 = Math.sin(rx);
    const ax = (x, y, z) => {
      const X = x * cy1 + z * sy1, Z1 = -x * sy1 + z * cy1;
      const Y = y * cx1 - Z1 * sx1;
      return { x: cx + X * sz, y: cy + Y * sz };
    };
    const ox = ax(0, 0, 0), px = ax(1, 0, 0), py = ax(0, 1, 0), pz = ax(0, 0, 1);
    C.lineWidth = 1.4;
    C.strokeStyle = pal.acc2; C.beginPath(); C.moveTo(ox.x, ox.y); C.lineTo(px.x, px.y); C.stroke();
    C.strokeStyle = pal.acc3; C.beginPath(); C.moveTo(ox.x, ox.y); C.lineTo(py.x, py.y); C.stroke();
    C.strokeStyle = pal.acc;  C.beginPath(); C.moveTo(ox.x, ox.y); C.lineTo(pz.x, pz.y); C.stroke();
    C.font = `600 8px ${MONO}`; C.fillStyle = pal.faint; C.fillText('Å', cx + sz + 3, cy + 3);
  }

  /* ── deterministic per-act data ── */
  const DNA = 'ACGT';
  const R1 = rng(11);
  const READ_N = 26;
  const reads = Array.from({ length: 12 }, (_, i) => ({
    name: '@READ_' + String(1204 + i),
    seq: Array.from({ length: READ_N }, () => DNA[(R1() * 4) | 0]).join(''),
    q: Array.from({ length: READ_N }, () => 0.35 + R1() * 0.6)
  }));
  const R2 = rng(23); const DN = 46;
  const dotCells = [];
  for (let i = 0; i < DN; i++) for (let j = 0; j < DN; j++)
    if (i === j || (R2() < 0.03 && Math.abs(i - j) > 6)) dotCells.push([i, j]);
  const R3 = rng(37);
  const refSeq = Array.from({ length: 60 }, () => DNA[(R3() * 4) | 0]).join('');
  const qrySeq = refSeq.split('').map((c, i) => (i % 17 === 8 ? '-' : (R3() < 0.14 ? DNA[(R3() * 4) | 0] : c))).join('');
  const R4 = rng(51);
  const contigs = Array.from({ length: 7 }, (_, i) => ({ len: 0.7 + R4() * 0.9, ox: (R4() - 0.5), oy: (R4() - 0.5), ord: i })).sort((a, b) => a.ord - b.ord);
  const R5 = rng(67);
  let cv = 0.3; const coverage = Array.from({ length: 120 }, () => (cv = clamp(cv + (R5() - 0.48) * 0.25, 0.08, 1)));
  const genes = [
    { s: 0.06, e: 0.24, str: 1,  ex: [0, 0.45, 0.6, 1] }, { s: 0.32, e: 0.5, str: -1, ex: [0, 0.7, 1] },
    { s: 0.58, e: 0.74, str: 1,  ex: [0, 1] },            { s: 0.8,  e: 0.95, str: -1, ex: [0, 0.35, 1] }
  ];
  const R6 = rng(83);
  const gcBars = Array.from({ length: 90 }, () => 0.25 + R6() * 0.75);
  const R7 = rng(97);
  const logoCols = Array.from({ length: 14 }, () => {
    const w = [R7(), R7(), R7(), R7()]; const sum = w.reduce((a, b) => a + b, 0);
    return w.map(v => v / sum).map((p, i) => ({ b: DNA[i], p })).sort((a, b) => a.p - b.p);
  });
  const ODE = (() => {
    const alpha = 10, n = 3, dt = 0.05;
    let p = [1.5, 0.3, 0.05];
    const f = q => [
      alpha / (1 + Math.pow(q[2], n)) - q[0],
      alpha / (1 + Math.pow(q[0], n)) - q[1],
      alpha / (1 + Math.pow(q[1], n)) - q[2]
    ];
    const pts = [], total = 6000;
    for (let s = 0; s < total; s++){
      const k1 = f(p);
      const q2 = [p[0] + k1[0] * dt / 2, p[1] + k1[1] * dt / 2, p[2] + k1[2] * dt / 2];
      const k2 = f(q2);
      const q3 = [p[0] + k2[0] * dt / 2, p[1] + k2[1] * dt / 2, p[2] + k2[2] * dt / 2];
      const k3 = f(q3);
      const q4 = [p[0] + k3[0] * dt, p[1] + k3[1] * dt, p[2] + k3[2] * dt];
      const k4 = f(q4);
      p = [0, 1, 2].map(i => p[i] + dt * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) / 6);
      if (s > total * 0.3 && s % 4 === 0) pts.push([p[0], p[1], p[2]]);
    }
    let vmax = 0;
    pts.forEach(q => { vmax = Math.max(vmax, q[0], q[1], q[2]); });
    return { pts, vmax };
  })();
  const OPT_RX = 2.4, OPT_RY = 1.9;
  const optF = (x, y) => 0.5 * (x * x / (1.9 * 1.9) + y * y / (0.8 * 0.8)) + 0.05 * Math.sin(2.1 * x + 0.7) * Math.cos(1.7 * y - 0.4);
  const OPT = (() => {
    const R = rng(313);
    let x = 2.0, y = 1.5, vx = 0, vy = 0;
    const lr = 0.09, beta = 0.82, path = [], loss = [];
    for (let k = 0; k < 240; k++){
      const gx = x / (1.9 * 1.9) + 0.105 * Math.cos(2.1 * x + 0.7) * Math.cos(1.7 * y - 0.4) + (R() - 0.5) * 0.02;
      const gy = y / (0.8 * 0.8) - 0.085 * Math.sin(2.1 * x + 0.7) * Math.sin(1.7 * y - 0.4) + (R() - 0.5) * 0.02;
      vx = beta * vx - lr * gx;
      vy = beta * vy - lr * gy;
      x = clamp(x + vx, -OPT_RX, OPT_RX);
      y = clamp(y + vy, -OPT_RY, OPT_RY);
      path.push({ x, y });
      loss.push(optF(x, y));
    }
    return { path, loss };
  })();
  const RMD = (() => {
    const R = rng(7); const arr = [];
    for (let i = 0; i < 140; i++){
      const conv = 1 - Math.exp(-i / 26);
      arr.push(0.4 + conv * 1.5 + Math.sin(i * 0.65) * 0.16 * (0.5 + conv) + (R() - 0.5) * 0.12 + (1 - conv) * 2.6);
    }
    return arr;
  })();
  const PLM_ATT = (() => {
    const R = rng(123);
    const n = 16, m = [];
    for (let i = 0; i < n; i++){
      m.push([]);
      for (let j = 0; j < n; j++)
        m[i].push(clamp(Math.exp(-Math.pow(i - j, 2) / 7) * 0.8 + R() * 0.08, 0, 1));
    }
    for (let h = 0; h < 5; h++){
      const i = (R() * n) | 0, j = (R() * n) | 0;
      m[i][j] = clamp(m[i][j] + 0.35 + R() * 0.45, 0, 1);
      m[j][i] = clamp(m[j][i] + 0.3 + R() * 0.4, 0, 1);
    }
    return m;
  })();
  let plmCache = { key: '' };

  /* ── small drawing utilities ── */
  function txt(s, x, y, o){
    C.font = `${(o && o.w) || 500} ${(o && o.px) || 11}px ${MONO}`;
    C.textAlign = (o && o.al) || 'left'; C.textBaseline = 'alphabetic';
    C.fillStyle = (o && o.c) || pal.faint;
    if (o && o.a != null) C.globalAlpha = o.a;
    C.fillText(s, x, y); C.globalAlpha = 1;
  }
  function chip(s, x, y, col){
    C.font = `600 10px ${MONO}`;
    const w = C.measureText(s).width + 12;
    C.fillStyle = pal.bg; C.strokeStyle = col || pal.rule; C.lineWidth = 1;
    C.beginPath(); C.roundRect(x, y - 10, w, 15, 4); C.fill(); C.stroke();
    C.fillStyle = col || pal.faint; C.textAlign = 'left'; C.fillText(s, x + 6, y + 1.5);
    return w;
  }
  function baseRow(seq, x0, y, cell, showLetters, a){
    const sq = Math.min(cell - 1, 18);
    const off = (cell - sq) / 2;
    for (let i = 0; i < seq.length; i++){
      const b = seq[i], x = x0 + i * cell + off;
      if (x + sq < -cell || x > W + cell) continue;
      C.globalAlpha = a;
      if (b === '-'){
        C.strokeStyle = pal.faint; C.lineWidth = 1.4; C.beginPath(); C.moveTo(x + 2, y); C.lineTo(x + sq - 2, y); C.stroke();
      } else {
        C.fillStyle = pal.base[b];
        C.beginPath(); C.roundRect(x + 0.5, y - sq / 2, sq, sq, 2); C.fill();
        if (showLetters && sq > 10){
          C.fillStyle = pal.bg; C.font = `700 ${sq * 0.55}px ${MONO}`; C.textAlign = 'center';
          C.fillText(b, x + sq / 2, y + sq * 0.19);
        }
      }
      C.globalAlpha = 1;
    }
  }
  function traceContours(sampler, bx0, by0, nx, ny, step, iso, col, alpha, lw){
    C.strokeStyle = col; C.globalAlpha = alpha; C.lineWidth = lw; C.beginPath();
    for (let gy = 0; gy < ny - 1; gy++) for (let gx = 0; gx < nx - 1; gx++){
      const v0 = sampler(gx, gy), v1 = sampler(gx + 1, gy), v2 = sampler(gx + 1, gy + 1), v3 = sampler(gx, gy + 1);
      const idx = (v0 > iso ? 8 : 0) | (v1 > iso ? 4 : 0) | (v2 > iso ? 2 : 0) | (v3 > iso ? 1 : 0);
      if (idx === 0 || idx === 15) continue;
      const x = bx0 + gx * step, y = by0 + gy * step;
      const top   = { x: x + step * (iso - v0) / ((v1 - v0) || 1e-9), y: y };
      const right = { x: x + step, y: y + step * (iso - v1) / ((v2 - v1) || 1e-9) };
      const bot   = { x: x + step * (iso - v3) / ((v2 - v3) || 1e-9), y: y + step };
      const left  = { x: x, y: y + step * (iso - v0) / ((v3 - v0) || 1e-9) };
      const seg = (a2, b2) => { C.moveTo(a2.x, a2.y); C.lineTo(b2.x, b2.y); };
      switch (idx){
        case 1: case 14: seg(left, bot); break;
        case 2: case 13: seg(bot, right); break;
        case 3: case 12: seg(left, right); break;
        case 4: case 11: seg(top, right); break;
        case 5:  seg(top, left); seg(bot, right); break;
        case 6: case 9:  seg(top, bot); break;
        case 7: case 8:  seg(top, left); break;
        case 10: seg(top, right); seg(left, bot); break;
      }
    }
    C.stroke(); C.globalAlpha = 1;
  }

  /* ══ ACT RENDERERS ══ */
  const ACTS = [
    { id:'read', dur:12000,
      draw(t){
        const rows = clamp(Math.floor((H - 76) / 18), 5, 12);
        const rh = (H - 70) / rows;
        const compact = W < 560;
        const x0 = compact ? 66 : 96;
        const cell = (W - x0 - 24) / READ_N;
        const sq = clamp(Math.min(cell - 2, rh - 9), 4, 16);
        const scanX = lerp(x0 - 10, W - 14, clamp(t / this.dur, 0, 1));
        const rowsH = rows * rh;
        const bandA = sstep(0, 600, t);
        if (bandA > 0){
          C.globalAlpha = bandA * 0.28;
          const grad = C.createLinearGradient(scanX - 26, 0, scanX + 26, 0);
          grad.addColorStop(0, pal.bg); grad.addColorStop(0.5, mix(pal.acc, pal.bg, 0.3)); grad.addColorStop(1, pal.bg);
          C.fillStyle = grad; C.fillRect(scanX - 26, 26, 52, rowsH);
          C.globalAlpha = 1;
        }
        reads.slice(0, rows).forEach((r, i) => {
          const enter = ease(clamp((t - i * 340) / 820, 0, 1));
          if (enter <= 0) return;
          const y = 34 + i * rh + sq / 2;
          txt(compact ? r.name.replace('@READ_', '@R') : r.name, compact ? 10 : 14, y + 3, { px: compact ? 8 : 9, a: 0.55 * enter });
          for (let b = 0; b < r.seq.length; b++){
            const x = x0 + b * cell + (cell - sq) / 2;
            const read = x + cell / 2 < scanX;
            C.globalAlpha = enter * (read ? 0.9 : 0.28);
            C.fillStyle = pal.base[r.seq[b]];
            C.beginPath(); C.roundRect(x, y - sq / 2, sq, sq, 2); C.fill();
            if (sq > 10){
              C.fillStyle = pal.bg; C.font = `700 ${sq * 0.55}px ${MONO}`; C.textAlign = 'center';
              C.fillText(r.seq[b], x + sq / 2, y + sq * 0.19);
            }
          }
          const qy = y + sq / 2 + 4;
          for (let q = 0; q < r.q.length; q++){
            const x = x0 + q * cell + (cell - sq) / 2;
            C.fillStyle = pal.acc3; C.globalAlpha = enter * (0.18 + r.q[q] * 0.45);
            C.fillRect(x + 1, qy, Math.max(1.5, sq - 2), 2.5);
          }
          C.globalAlpha = 1;
        });
        C.globalAlpha = bandA * 0.75;
        C.strokeStyle = pal.acc; C.lineWidth = 1.3;
        C.beginPath(); C.moveTo(scanX, 26); C.lineTo(scanX, 26 + rowsH); C.stroke();
        C.globalAlpha = 1;
      } },
    { id:'align', dur:13000,
      draw(t){
        const cols = W > 640 ? 26 : 16;
        const cell = clamp((W - 150) / cols, 11, 22);
        const x0 = (W - cell * cols) / 2 + 12;
        const yR = H * 0.30, yQ = yR + cell * 2.4;
        const off = Math.floor(t / 430), frac = (t % 430) / 430;
        const idx0 = off % (refSeq.length - cols - 2);
        const a = sstep(0, 500, t);
        txt('REF 5′→3′', 14, yR + 4, { px: 10, w: 600, c: pal.ink, a });
        txt('QRY 5′→3′', 14, yQ + 4, { px: 10, w: 600, c: pal.ink, a });
        const shift = -frac * cell;
        C.save();
        C.beginPath();
        C.rect(x0 - 2, yR - cell, cell * cols + 4, yQ + cell * 0.6 - (yR - cell));
        C.clip();
        baseRow(refSeq.slice(idx0, idx0 + cols + 2), x0 + shift, yR, cell, true, a);
        baseRow(qrySeq.slice(idx0, idx0 + cols + 2), x0 + shift, yQ, cell, true, a);
        for (let i = -1; i <= cols + 1; i++){
          const r = refSeq[idx0 + i], q = qrySeq[idx0 + i];
          if (!r || !q) continue;
          const x = x0 + i * cell + shift + cell / 2;
          if (r === q){
            C.strokeStyle = pal.acc3; C.globalAlpha = 0.5 * a; C.lineWidth = 1.5;
            C.beginPath(); C.moveTo(x, yR + cell * 0.55); C.lineTo(x, yQ - cell * 0.55); C.stroke();
          } else {
            C.fillStyle = pal.acc2; C.globalAlpha = a;
            C.font = `700 ${cell * 0.55}px ${MONO}`; C.textAlign = 'center';
            C.fillText('×', x, (yR + yQ) / 2 + 4);
          }
        }
        C.globalAlpha = 1;
        C.restore();
        const score = Math.round(46 + 38 * sstep(0, this.dur * 0.8, t));
        chip('IDENTITY ' + score + '%', x0, yQ + cell * 1.9, pal.acc3);
        if (W > 420) chip('E-VALUE 3e-42', x0 + 118, yQ + cell * 1.9, pal.acc);
      } },
    { id:'asm', dur:13000,
      draw(t){
        const yT = H * 0.55, lineA = sstep(this.dur * 0.55, this.dur * 0.8, t);
        C.strokeStyle = pal.rule; C.lineWidth = 1.4; C.globalAlpha = 0.4 + lineA * 0.6;
        C.beginPath(); C.moveTo(W * 0.08, yT); C.lineTo(W * 0.92, yT); C.stroke(); C.globalAlpha = 1;
        let acc = W * 0.1; const gap = (W * 0.8 - 60) / contigs.length;
        contigs.forEach((c, i) => {
          const w = c.len * gap * 0.86, tx = acc; acc += gap;
          const p = ease(clamp((t - 900 - i * 850) / 1400, 0, 1));
          const sx = W * (0.5 + c.ox * 0.42), sy = H * (0.22 + (c.oy + 0.5) * 0.28) - 20;
          const x = lerp(sx, tx, p), y = lerp(sy, yT - 11, p);
          const col = [pal.acc, pal.acc3, pal.acc2][i % 3];
          C.globalAlpha = 0.16 + p * 0.2; C.fillStyle = col;
          C.beginPath(); C.roundRect(x, y, w, 22, 6); C.fill();
          C.globalAlpha = 0.9; C.strokeStyle = col; C.lineWidth = 1.6; C.stroke();
          for (let b = 0; b < Math.floor(w / 10); b++){
            C.fillStyle = mix(col, '#000000', 0.2); C.globalAlpha = 0.5;
            C.fillRect(x + 6 + b * 10, y + 9, 5, 4);
          }
          C.globalAlpha = 1;
          if (p > 0.6) txt('ctg_' + (i + 1), x + w / 2, y + 36, { al: 'center', px: 9, a: (p - 0.6) * 2.5 });
        });
        if (lineA > 0.02){
          C.globalAlpha = lineA;
          for (let m = 0; m <= 10; m++){
            const x = lerp(W * 0.08, W * 0.92, m / 10);
            C.strokeStyle = pal.faint; C.lineWidth = 1;
            C.beginPath(); C.moveTo(x, yT + 18); C.lineTo(x, yT + (m % 5 ? 24 : 30)); C.stroke();
          }
          txt('SCAFFOLD · 2.4 Mb · N50 812 kb', W * 0.5, yT + 48, { al: 'center', px: 10, w: 600, c: pal.ink, a: lineA });
          C.globalAlpha = 1;
        }
      } },
    { id:'browser', dur:14000,
      draw(t){
        const x0 = W * 0.08, x1 = W * 0.94, yRul = H * 0.2, yCov = H * 0.46, yG = H * 0.66;
        const a = sstep(0, 500, t);
        C.globalAlpha = a;
        C.strokeStyle = pal.ink; C.lineWidth = 1.4;
        C.beginPath(); C.moveTo(x0, yRul); C.lineTo(x1, yRul); C.stroke();
        const tickN = W > 560 ? 12 : 6;
        for (let m = 0; m <= tickN; m++){
          const x = lerp(x0, x1, m / tickN);
          C.beginPath(); C.moveTo(x, yRul); C.lineTo(x, yRul + (m % 3 ? 5 : 9)); C.stroke();
          if (m % 3 === 0) txt((45 + m * 2) + ' kb', x, yRul + 20, { al: 'center', px: 9 });
        }
        const bw = (x1 - x0) / coverage.length;
        C.beginPath(); C.moveTo(x0, yCov);
        coverage.forEach((v, i) => C.lineTo(x0 + i * bw, yCov - v * (yCov - yRul - 34)));
        C.lineTo(x1, yCov); C.closePath();
        C.fillStyle = pal.acc; C.globalAlpha = 0.14 * a; C.fill();
        C.strokeStyle = pal.acc; C.globalAlpha = 0.75 * a; C.lineWidth = 1.4; C.stroke();
        txt('COVERAGE 84×', x0, yRul + 38, { px: 9, w: 600, c: pal.acc });
        genes.forEach((g, gi) => {
          const gx0 = lerp(x0, x1, g.s), gx1 = lerp(x0, x1, g.e), gy = yG + (g.str > 0 ? 0 : 26);
          const ga = sstep(600 + gi * 500, 1400 + gi * 500, t);
          C.globalAlpha = ga;
          C.strokeStyle = pal.faint; C.lineWidth = 1.2;
          C.beginPath(); C.moveTo(gx0, gy); C.lineTo(gx1, gy); C.stroke();
          const col = g.str > 0 ? pal.acc3 : pal.acc2;
          for (let e = 0; e < g.ex.length; e += 2){
            const ex0 = lerp(gx0, gx1, g.ex[e]), ex1 = lerp(gx0, gx1, g.ex[e + 1]);
            C.fillStyle = col; C.globalAlpha = 0.85 * ga;
            C.beginPath(); C.roundRect(ex0, gy - 6, Math.max(6, ex1 - ex0), 12, 3); C.fill();
          }
          C.globalAlpha = ga; C.fillStyle = col;
          const ax = g.str > 0 ? gx1 : gx0, dir = g.str > 0 ? 1 : -1;
          C.beginPath(); C.moveTo(ax + dir * 8, gy); C.lineTo(ax, gy - 6); C.lineTo(ax, gy + 6); C.closePath(); C.fill();
        });
        [[0.28, 2600], [0.52, 3500], [0.83, 4400], [0.15, 9200], [0.40, 10200], [0.68, 11200]].forEach(([p, t0]) => {
          const va = sstep(t0, t0 + 700, t);
          if (va <= 0) return;
          const x = lerp(x0, x1, p);
          C.globalAlpha = va; C.fillStyle = pal.acc2;
          C.beginPath(); C.arc(x, yRul - 12, 4, 0, TAU); C.fill();
          C.strokeStyle = pal.acc2; C.lineWidth = 1;
          C.beginPath(); C.moveTo(x, yRul - 8); C.lineTo(x, yRul); C.stroke();
        });
        const sx = lerp(x0, x1, (t / this.dur) % 1);
        C.globalAlpha = 0.35; C.strokeStyle = pal.acc; C.setLineDash([3, 4]);
        C.beginPath(); C.moveTo(sx, yRul - 24); C.lineTo(sx, yG + 44); C.stroke(); C.setLineDash([]);
        C.globalAlpha = 1;
       
      } },
    { id:'dot', dur:13000,
      draw(t){
        const size = Math.min(W - (W > 560 ? 140 : 70), H - 70);
        const x0 = (W - size) / 2 + 20, y0 = (H - size) / 2 - 6;
        const cell = size / DN, reveal = sstep(300, this.dur * 0.8, t);
        C.strokeStyle = pal.rule; C.lineWidth = 1; C.strokeRect(x0, y0, size, size);
        for (let g = 0; g <= 4; g++){
          const p = g / 4 * size;
          C.globalAlpha = 0.35; C.beginPath(); C.moveTo(x0 + p, y0); C.lineTo(x0 + p, y0 + size); C.moveTo(x0, y0 + p); C.lineTo(x0 + size, y0 + p); C.stroke(); C.globalAlpha = 1;
        }
        dotCells.forEach(([i, j], k) => {
          const a = sstep(k / dotCells.length, k / dotCells.length + 0.06, reveal);
          if (a <= 0) return;
          C.globalAlpha = a * (i === j ? 0.95 : 0.7);
          C.fillStyle = i === j ? pal.acc : pal.acc2;
          C.beginPath(); C.arc(x0 + (i + 0.5) * cell, y0 + (j + 0.5) * cell, Math.max(1.4, cell * 0.42), 0, TAU); C.fill();
        });
        C.globalAlpha = 1;
        const wp = ((t / this.dur) * 1.2) % 1;
        C.strokeStyle = pal.acc3; C.lineWidth = 1.4; C.setLineDash([4, 4]);
        C.strokeRect(x0 + wp * size - size * 0.1, y0 + wp * size - size * 0.1, size * 0.2, size * 0.2);
        C.setLineDash([]);
        
        C.save(); C.translate(x0 - 26, y0 + size / 2); C.rotate(-Math.PI / 2); txt('SEQ B →', 0, 0, { al: 'center', px: 10 }); C.restore();
        
      } },
    { id:'circos', dur:13000,
      draw(t){
        const cx = W * 0.5, cy = H * 0.52, R0 = Math.min(W, H) * 0.37;
        const rot = t * 0.00028, a = sstep(0, 500, t), gap = 0.045;
        const ringW = Math.max(10, R0 * 0.085);
        const segs = [
          [0, 1.5, pal.acc, 'I'],
          [1.5, 3.1, pal.acc3, 'II'],
          [3.1, 4.6, pal.acc2, 'III'],
          [4.6, TAU, mix(pal.faint, '#ffffff', 0.3), 'IV']
        ];
        const ra = ease(sstep(0, this.dur * 0.28, t));
        C.lineCap = 'butt';
        segs.forEach(([s0, s1, c, lbl]) => {
          const a0 = s0 + gap / 2 + rot, a1 = lerp(s0 + gap / 2, s1 - gap / 2, ra) + rot;
          if (a1 <= a0) return;
          C.strokeStyle = c; C.globalAlpha = 0.9 * a; C.lineWidth = ringW;
          C.beginPath(); C.arc(cx, cy, R0, a0, a1); C.stroke();
          const mid = (s0 + s1) / 2 + rot, rl = R0 + ringW * 0.5 + 18;
          C.globalAlpha = 0.8 * a * ra;
          txt(lbl, cx + Math.cos(mid) * rl, cy + Math.sin(mid) * rl + 3, { al: 'center', px: 10, w: 600, c });
        });
        C.strokeStyle = pal.faint; C.lineWidth = 1;
        for (let m = 0; m < 48; m++){
          const an = m / 48 * TAU + rot, maj = m % 6 === 0;
          const r1 = R0 + ringW * 0.5 + 3, r2 = r1 + (maj ? 7 : 3);
          C.globalAlpha = (maj ? 0.65 : 0.32) * a;
          C.beginPath(); C.moveTo(cx + Math.cos(an) * r1, cy + Math.sin(an) * r1);
          C.lineTo(cx + Math.cos(an) * r2, cy + Math.sin(an) * r2); C.stroke();
        }
        const rOut = R0 - ringW * 0.5 - 6, trackH = R0 * 0.28, rMid = rOut - trackH * 0.5;
        C.globalAlpha = 0.28 * a; C.strokeStyle = pal.rule; C.lineWidth = 1;
        [rOut, rMid, rOut - trackH].forEach(r => {
          C.beginPath(); C.arc(cx, cy, r, 0, TAU); C.stroke();
        });
        const ra2 = ease(sstep(this.dur * 0.18, this.dur * 0.52, t));
        gcBars.forEach((v, i) => {
          const an = i / gcBars.length * TAU + rot;
          const dev = (v - 0.5) * 2 * (trackH * 0.48) * ra2;
          C.strokeStyle = v > 0.62 ? pal.acc2 : v < 0.42 ? pal.acc : pal.acc3;
          C.globalAlpha = 0.82 * a;
          C.lineWidth = Math.max(1.6, R0 * 0.017);
          C.beginPath();
          C.moveTo(cx + Math.cos(an) * rMid, cy + Math.sin(an) * rMid);
          C.lineTo(cx + Math.cos(an) * (rMid + dev), cy + Math.sin(an) * (rMid + dev));
          C.stroke();
        });
        const rChord = rOut - trackH - 6;
        const chords = [
          [0.45, 0.72, 3.45, 3.72, pal.acc, 0.48],
          [1.85, 2.02, 4.95, 5.15, pal.acc3, 0.56],
          [2.45, 2.58, 0.98, 1.12, pal.acc2, 0.64],
          [3.95, 4.18, 5.45, 5.66, pal.acc, 0.72]
        ];
        chords.forEach(([s0, s1, e0, e1, c, t0]) => {
          const k = ease(sstep(this.dur * t0, this.dur * (t0 + 0.16), t));
          if (k <= 0) return;
          const a0 = s0 + rot, a1 = s1 + rot, b0 = e0 + rot, b1 = e1 + rot;
          const pull = lerp(0.95, 0.12, k);
          C.fillStyle = c; C.globalAlpha = 0.24 * a * k;
          C.beginPath();
          C.arc(cx, cy, rChord, a0, a1);
          C.quadraticCurveTo(cx + Math.cos((a1 + b0) / 2) * rChord * pull, cy + Math.sin((a1 + b0) / 2) * rChord * pull, cx + Math.cos(b0) * rChord, cy + Math.sin(b0) * rChord);
          C.arc(cx, cy, rChord, b0, b1);
          C.quadraticCurveTo(cx + Math.cos((b1 + a0) / 2) * rChord * pull, cy + Math.sin((b1 + a0) / 2) * rChord * pull, cx + Math.cos(a0) * rChord, cy + Math.sin(a0) * rChord);
          C.closePath(); C.fill();
          C.strokeStyle = c; C.globalAlpha = 0.55 * a * k; C.lineWidth = 1;
          C.stroke();
        });
        C.globalAlpha = 0.22 * a; C.fillStyle = pal.rule;
        C.beginPath(); C.arc(cx, cy, Math.max(36, R0 * 0.24), 0, TAU); C.fill();
        C.globalAlpha = a;
        txt('GC 51.2%', cx, cy - 4, { al: 'center', px: 12, w: 700, c: pal.ink });
        txt('4,641,652 bp', cx, cy + 13, { al: 'center', px: 9 });
        C.globalAlpha = 1;
      } },


    { id:'logo', dur:13000,
      draw(t){
        const n = logoCols.length, cw = Math.min(46, (W - 140) / n);
        const x0 = (W - cw * n) / 2, yBase = H * 0.76, maxH = H * 0.56;
        const a = sstep(0, 400, t);
        txt('', x0 - 42, yBase - maxH * 0.5, { px: 12, a });
        [0, 1, 2].forEach(b => {
          const y = yBase - b / 2 * maxH;
          C.strokeStyle = pal.rule; C.globalAlpha = 0.5 * a; C.lineWidth = 1;
          C.beginPath(); C.moveTo(x0 - 8, y); C.lineTo(x0 + cw * n + 8, y); C.stroke();
          C.globalAlpha = a; txt(String(b), x0 - 22, y + 4, { px: 11, al: 'center' });
        });
        logoCols.forEach((col, ci) => {
          const grow = ease(clamp((t - 300 - ci * 240) / 900, 0, 1));
          if (grow <= 0) return;
          let ent = 0; col.forEach(c => { if (c.p > 0) ent -= c.p * Math.log2(c.p); });
          const bits = Math.max(0, 2 - ent);
          let y = yBase;
          col.forEach(c => {
            const h = c.p * bits / 2 * maxH * grow;
            if (h < 2) return;
            y -= h;
            C.save();
            C.translate(x0 + ci * cw + cw / 2, y);
            C.scale(1, Math.max(0.12, h / 20));
            C.font = `700 20px ${MONO}`; C.textAlign = 'center';
            C.fillStyle = pal.base[c.b]; C.globalAlpha = 0.95;
            C.fillText(c.b, 0, 15);
            C.restore();
          });
          C.globalAlpha = a * 0.7; txt(String(ci + 1), x0 + ci * cw + cw / 2, yBase + 20, { al: 'center', px: 10 });
          C.globalAlpha = 1;
        });
        if (t > 600){
          const sweep = ((t - 600) / this.dur) % 1;
          const sx = x0 + sweep * cw * n;
          C.globalAlpha = 0.35; C.strokeStyle = pal.acc; C.lineWidth = 1;
          C.setLineDash([3, 3]);
          C.beginPath(); C.moveTo(sx, yBase - maxH * 1.02); C.lineTo(sx, yBase + 6); C.stroke();
          C.setLineDash([]); C.globalAlpha = 1;
        }
        txt('MOTIF  TATAWAAR', x0 + cw * n / 2, yBase + 46, { al: 'center', px: 12, w: 600, c: pal.ink, a: sstep(this.dur * 0.6, this.dur * 0.8, t) });
      } },

    { id:'operon', dur:16000,
      draw(t){
        const x0 = W * 0.1, x1 = W * 0.9, yD = H * 0.42, a = sstep(0, 400, t);
        const T = t / this.dur;
        C.globalAlpha = a;
        C.strokeStyle = pal.ink; C.lineWidth = 2;
        C.beginPath(); C.moveTo(x0, yD); C.lineTo(x1, yD); C.stroke();
        const px = x0 + 8, ox = px + 46;
        chip('P', px, yD - 12, pal.acc); chip('O', ox, yD - 12, pal.acc2);
        const g1x = ox + 60, gw = (x1 - g1x - 40) / 3;
        ['lacZ', 'lacY', 'lacA'].forEach((g, i) => {
          const gx = g1x + i * (gw + 8), ga = sstep(300 + i * 250, 800 + i * 250, t);
          C.globalAlpha = ga * a;
          C.fillStyle = [pal.acc3, pal.acc, mix(pal.acc2, '#ffffff', 0.25)][i];
          C.beginPath(); C.roundRect(gx, yD - 13, gw, 26, 5); C.fill();
          C.beginPath(); C.moveTo(gx + gw + 12, yD); C.lineTo(gx + gw, yD - 8); C.lineTo(gx + gw, yD + 8); C.closePath(); C.fill();
          C.fillStyle = pal.bg; C.font = `700 11px ${MONO}`; C.textAlign = 'center'; C.fillText(g, gx + gw / 2, yD + 4);
        });
        C.globalAlpha = 1;
        const unbind = ease(clamp((T - 0.3) / 0.1, 0, 1));
        const ry = yD - 24 - unbind * (H * 0.3), rx2 = ox + 6 + unbind * 60;
        ball(rx2, ry, 12, pal.acc2, (1 - unbind * 0.5) * a);
        txt('REPRESSOR', rx2, Math.max(ry - 20, 12), { al: 'center', px: 9, c: pal.acc2, a: (1 - unbind) });
        const inA = sstep(0.12, 0.3, T);
        if (inA > 0 && unbind < 1){
          const ix = lerp(W * 0.94, rx2 + 18, inA), iy = lerp(H * 0.85, ry + 14, inA);
          ball(ix, iy, 6, pal.acc3, 1);
          txt('allolactose', ix, iy + 20, { al: 'center', px: 9, c: pal.acc3 });
        }
        const rnT = clamp((T - 0.38) / 0.4, 0, 1);
        if (rnT > 0){
          const rx = lerp(px + 16, x1 - 50, ease(rnT));
          ball(rx, yD, 15, pal.acc, a);
          txt('RNAP', rx, yD - 26, { al: 'center', px: 9, c: pal.acc });
          const mLen = (rx - px - 20);
          C.strokeStyle = pal.acc3; C.lineWidth = 2; C.globalAlpha = 0.85;
          C.beginPath(); C.moveTo(px + 20, yD + 22); C.lineTo(px + 20 + mLen, yD + 22); C.stroke();
          for (let b = 0; b < mLen / 12; b++){
            C.fillStyle = pal.base[DNA[b % 4]]; C.globalAlpha = 0.9;
            C.fillRect(px + 22 + b * 12, yD + 26, 7, 7);
          }
          const protT = clamp((T - 0.68) / 0.3, 0, 1);
          if (protT > 0){
            for (let rI = 0; rI < 3; rI++){
              const bx = px + 60 + rI * (mLen / 3.2);
              if (bx > px + 20 + mLen) break;
              ball(bx, yD + 30, 9, mix(pal.acc, '#ffffff', 0.2), 0.9);
              const beads = Math.floor(protT * 6);
              for (let k = 0; k < beads; k++)
                ball(bx + k * 9 - 14, yD + 48 + Math.sin(k + rI) * 3, 4, pal.colH, 1);
            }
          
          }
        }
        C.globalAlpha = 1;
      } },
    { id:'ode', dur:15000,
      draw(t){
        const a = sstep(0, 500, t);
        const x0 = W * 0.10, x1 = W * 0.60, yB = H * 0.80, yT = H * 0.18;
        C.strokeStyle = pal.rule; C.lineWidth = 1; C.globalAlpha = 0.7 * a;
        C.beginPath(); C.moveTo(x0, yT); C.lineTo(x0, yB); C.lineTo(x1, yB); C.stroke();
        C.globalAlpha = 0.25 * a;
        const stp = niceStep(ODE.vmax / 3);
        for (let v = stp; v <= ODE.vmax; v += stp){
          const y = lerp(yB, yT, v / ODE.vmax);
          C.beginPath(); C.moveTo(x0, y); C.lineTo(x1, y); C.stroke();
          txt(v.toFixed(0), x0 - 6, y + 3, { px: 8, al: 'right', a: 0.6 * a });
        }
        const reveal = clamp(sstep(300, this.dur * 0.85, t), 0, 1);
        const N = ODE.pts.length, k = Math.max(1, Math.floor(reveal * N));
        const cols = [pal.acc, pal.acc2, pal.acc3], names = ['p1 (TetR)', 'p2 (λ cI)', 'p3 (LacI)'];
        for (let c = 0; c < 3; c++){
          C.strokeStyle = cols[c]; C.lineWidth = 1.6; C.globalAlpha = 0.85 * a;
          C.beginPath();
          for (let i = 0; i < k; i++){
            const x = lerp(x0, x1, i / (N - 1));
            const y = lerp(yB, yT, ODE.pts[i][c] / ODE.vmax);
            i ? C.lineTo(x, y) : C.moveTo(x, y);
          }
          C.stroke();
          const dx = lerp(x0, x1, (k - 1) / (N - 1));
          const dy = lerp(yB, yT, ODE.pts[k - 1][c] / ODE.vmax);
          ball(dx, dy, 3.5, cols[c], a);
          const lx = x0 + 14 + c * 64;
          C.globalAlpha = 0.8 * a; C.strokeStyle = cols[c]; C.lineWidth = 2.5;
          C.beginPath(); C.moveTo(lx, yT - 30); C.lineTo(lx + 16, yT - 30); C.stroke();
          txt(names[c], lx + 20, yT - 27, { px: 8.5, c: cols[c], a });
        }
        C.globalAlpha = a;
      

        const S = Math.min(W * 0.26, H * 0.5);
        const px0 = W * 0.72, py0 = H * 0.5 - S / 2;
        C.globalAlpha = 0.7 * a; C.strokeStyle = pal.rule; C.lineWidth = 1;
        C.strokeRect(px0, py0, S, S);
        txt('p1', px0 + S + 6, py0 + S - 2, { px: 8, a: 0.6 * a });
        txt('p2', px0 - 4, py0 - 6, { px: 8, a: 0.6 * a });

        // attractor flow field
        C.strokeStyle = pal.acc3; C.lineWidth = 0.9; C.globalAlpha = 0.18 * a;
        for (let gx = 0.2; gx <= 0.8; gx += 0.2) for (let gy = 0.2; gy <= 0.8; gy += 0.2){
          const vx = (10 / (1 + Math.pow(gy * 4, 3)) - gx * 4) * 0.05;
          const vy = (10 / (1 + Math.pow(gx * 4, 3)) - gy * 4) * 0.05;
          const bx = px0 + gx * S, by = py0 + S - gy * S;
          C.beginPath(); C.moveTo(bx, by); C.lineTo(bx + vx * 12, by - vy * 12); C.stroke();
        }

        C.globalAlpha = 0.65 * a; C.strokeStyle = pal.acc3; C.lineWidth = 1.4;
        C.beginPath();
        for (let i = 0; i < k; i++){
          const x = lerp(px0, px0 + S, ODE.pts[i][0] / ODE.vmax);
          const y = lerp(py0 + S, py0, ODE.pts[i][1] / ODE.vmax);
          i ? C.lineTo(x, y) : C.moveTo(x, y);
        }
        C.stroke();
        const hx = lerp(px0, px0 + S, ODE.pts[k - 1][0] / ODE.vmax);
        const hy = lerp(py0 + S, py0, ODE.pts[k - 1][1] / ODE.vmax);
        ball(hx, hy, 4.2, pal.acc2, a, true);
        C.globalAlpha = a;
        
        C.globalAlpha = 1;
      } },
    { id:'fold', dur:14000,
      draw(t, now){
        const cx = W * 0.50, s = PS();
        const bob = Math.sin(now * 0.00042) * H * 0.012;   // gentle float
        const cy = H * 0.53 + bob;
        const ry = gRot(now), rx = gTilt(now);
        const foldT = ease(clamp(t / (this.dur * 0.8), 0, 1));
        const env = sstep(0, 1200, t);
        // lit environment: accent halo + reacting floor shadow
        halo(cx, cy, extent * s * 1.35, 0.55 * env);
        const bobN = clamp(bob / (H * 0.012), -1, 1);
        floorShadow(cx, H - 18, extent * s * (0.58 + bobN * 0.05), extent * s * 0.12, clamp(0.26 - bobN * 0.05, 0.1, 0.4) * env);
        const sp = Math.max(0.5, extent * 2 / PROT.length);
        const P = PROT.map(p => {
          const d = ease(clamp(foldT * 1.5 - p.i / PROT.length * 0.5, 0, 1));
          const ex = (p.i - PROT.length / 2) * sp;
          const ey = Math.sin(p.i * 0.35) * extent * 0.05;
          return { x: lerp(ex, p.x, d), y: lerp(ey, p.y, d), z: lerp(0, p.z, d), t: p.t, i: p.i, b: p.b, rs: p.rs };
        });
        drawProtein(project(P, ry, rx, cx, cy, s, 0, t, 0.16), s);
        [['HELIX (α)', pal.colH], ['SHEET (β)', pal.colE], ['LOOP', pal.colL]].forEach((L, i) => {
          ball(22, 30 + i * 16, 4.5, L[1], 1);
          txt(L[0], 32, 34 + i * 16, { px: 9 });
        });
        drawGimbal(cx - extent * s * 0.95, H - 36, ry, rx, 18);
        if (pdbMeta.loaded) txt('8Q2H · β-GAL · ' + pdbMeta.res + ' RES · CHAIN ' + pdbMeta.chain, W - 16, 24, { al: 'right', px: 9, w: 600, c: pal.faint });
        if (foldT >= 1) txt('NATIVE ENERGETIC MINIMUM · RMSD 0.0 Å', cx, H - 24, { al: 'center', px: 10, w: 600, c: pal.acc3 });
      } },
    { id:'md', dur:14000,
      draw(t, now){
        const cx = W * 0.50, s = PS();
        const bob = Math.sin(now * 0.00038 + 2.1) * H * 0.010;
        const cy = H * 0.53 + bob;
        const env = sstep(0, 800, t);
        halo(cx, cy, extent * s * 1.35, 0.5 * env);
        const bobN = clamp(bob / (H * 0.010), -1, 1);
        floorShadow(cx, H - 18, extent * s * 0.60, extent * s * 0.12, clamp(0.24 - bobN * 0.05, 0.1, 0.38) * env);
        const amp = Math.max(0.2, extent * 0.018);
        const colFn = pdbMeta.loaded ? (p => bRamp(p.b)) : null;
        drawProtein(project(PROT, gRot(now), gTilt(now), cx, cy, s, amp, t, 0.16), s, 0.85, colFn);
        
        if (pdbMeta.loaded){
          const lg = C.createLinearGradient(20, 40, 120, 40);
          lg.addColorStop(0, mix(pal.acc, pal.bg, 0.1));
          lg.addColorStop(0.5, pal.bg);
          lg.addColorStop(1, mix(pal.acc2, pal.bg, 0.1));
          C.globalAlpha = 0.9; C.fillStyle = lg;
          C.fillRect(20, 34, 100, 7);
          txt('Cα FLUCTUATION (B-FACTOR)', 20, 54, { px: 8 });
          C.globalAlpha = 1;
        }
        const bw = Math.min(200, W - 40);
        const bx = W - bw - 16, by = H - 46, bh = 46;
        C.strokeStyle = pal.rule; C.lineWidth = 1; C.strokeRect(bx, by - bh, bw, bh);
        const kk = Math.max(1, Math.floor(sstep(300, this.dur * 0.85, t) * RMD.length));
        C.strokeStyle = pal.acc; C.lineWidth = 1.6; C.beginPath();
        for (let i = 0; i < kk; i++){
          const px = bx + i / (RMD.length - 1) * bw;
          const py = by - clamp(RMD[i] / 4, 0, 1) * bh;
          i ? C.lineTo(px, py) : C.moveTo(px, py);
        }
        C.stroke();
        
        drawGimbal(cx - extent * s * 0.95, H - 36, gRot(now), gTilt(now), 18);
      } },
    { id:'dock', dur:21000,
      draw(t, now){
        ensureDockCaches();
        const ax = dockAnchor.x, ay = dockAnchor.y;
        const z = t < 3500 ? lerp(1.10, 1.0, sstep(0, 3500, t))
               : t < 6000 ? 1.0
               : t < 9500 ? lerp(1.0, 2.30, sstep(6000, 9500, t))
               : 2.30;
        const Z = p => ({ x: ax + (p.x - ax) * z, y: ay + (p.y - ay) * z });
        const bob = Math.sin((now || performance.now()) * 0.0004) * H * 0.008;
        C.save();
        C.translate(ax, ay + bob); C.scale(z, z); C.translate(-ax, -ay);
        const fA = sstep(3500, 4600, t);
        const fB = sstep(8600, 9600, t);
        if (fB > 0){
          if (fB < 1){ C.globalAlpha = 1 - fB; C.drawImage(surfCv, 0, 0, W, H); }
          C.globalAlpha = fB; C.drawImage(stickCv, 0, 0, W, H); C.globalAlpha = 1;
        } else if (fA > 0){
          if (fA < 1){ C.globalAlpha = 1 - fA; C.drawImage(sphCv, 0, 0, W, H); }
          C.globalAlpha = fA; C.drawImage(surfCv, 0, 0, W, H); C.globalAlpha = 1;
        } else {
          C.drawImage(sphCv, 0, 0, W, H);
        }
        const boxA = sstep(4600, 5600, t);
        if (boxA > 0){
          const c = dockBox.corners;
          C.strokeStyle = pal.acc3; C.lineWidth = 1;
          [[0,1],[1,3],[3,2],[2,0],[4,5],[5,7],[7,6],[6,4],[0,4],[1,5],[2,6],[3,7]].forEach(([a2, b2]) => {
            C.globalAlpha = boxA * 0.35;
            C.beginPath(); C.moveTo(c[a2].x, c[a2].y); C.lineTo(c[b2].x, c[b2].y); C.stroke();
          });
          c.forEach(p => {
            C.globalAlpha = boxA * 0.95; C.strokeStyle = pal.acc3; C.lineWidth = 1.8;
            C.beginPath(); C.moveTo(p.x - 5, p.y); C.lineTo(p.x + 5, p.y); C.moveTo(p.x, p.y - 5); C.lineTo(p.x, p.y + 5); C.stroke();
          });
          C.globalAlpha = 1;
        }
        const fly = clamp((t - 9800) / 3600, 0, 1);
        const landed = fly >= 1;
        let lx, ly, ang;
        if (!landed){
          const e2 = ease(fly);
          lx = lerp(dockLig.startX, dockLig.tx, e2); ly = lerp(dockLig.startY, dockLig.ty, e2);
          ang = (1 - e2) * 2.8;
        } else {
          const dt2 = t - 13400;
          const osc = Math.exp(-Math.max(0, dt2) / 950) * Math.cos(Math.max(0, dt2) / 85) * 11;
          lx = dockLig.tx + osc * dockLig.dx; ly = dockLig.ty + osc * dockLig.dy;
          ang = Math.sin(dt2 / 600) * 0.05 * Math.exp(-dt2 / 2000);
        }
        if (t > 9600) drawRealisticLigand(lx, ly, ang);
        if (landed){
          dockLig.bonds.forEach((b, bi) => {
            const ba = sstep(14000 + bi * 700, 14700 + bi * 700, t);
            if (ba <= 0) return;
            const hx = lerp(lx, b.x, 0.55), hy = lerp(ly, b.y, 0.55);
            C.globalAlpha = ba; C.strokeStyle = pal.acc3; C.lineWidth = 1.6; C.setLineDash([5, 5]);
            C.beginPath(); C.moveTo(lx, ly); C.lineTo(b.x, b.y); C.stroke(); C.setLineDash([]);
            const ph = ((t - 14000 - bi * 700) % 1200) / 1200;
            C.globalAlpha = (1 - ph) * ba * 0.8;
            C.beginPath(); C.arc(hx, hy, 4 + ph * 12, 0, TAU); C.stroke();
            C.globalAlpha = ba; chip(b.d, (hx + b.x) / 2 + 8, (hy + b.y) / 2, pal.acc3);
          });
          C.globalAlpha = 1;
        }
        C.restore();
        if (boxA > 0){
          const lp = Z({ x: dockBox.labelX, y: dockBox.labelY + bob });
          
        }
        if (landed){
          const labA = sstep(15400, 16400, t);
          if (labA > 0) dockLig.labels.forEach(L => {
            const P1 = Z({ x: L.ax, y: L.ay + bob });
            const P2 = Z({ x: L.tx, y: L.ty + bob });
            P2.x = clamp(P2.x, 74, W - 80); P2.y = clamp(P2.y, 26, H - 30);
            C.globalAlpha = labA; C.strokeStyle = pal.faint; C.lineWidth = 1;
            C.beginPath(); C.moveTo(P1.x, P1.y); C.lineTo(P2.x - 4, P2.y + 3); C.stroke();
            chip(L.s, P2.x, P2.y, pal.faint);
            C.globalAlpha = 1;
          });
          const pA = sstep(16800, 18000, t);
          if (pA > 0){
            const lp = Z({ x: lx, y: ly + bob });
            const px2 = clamp(lp.x + 48, 16, W - 210), py2 = clamp(lp.y + 32, 16, H - 95);
            C.globalAlpha = pA;
            C.fillStyle = pal.bg; C.strokeStyle = pal.rule; C.lineWidth = 1.2;
            C.beginPath(); C.roundRect(px2, py2, 196, 74, 8); C.fill(); C.stroke();
            
            C.globalAlpha = 1;
          }
        }
        if (t < 3400) txt(pdbMeta.loaded ? '8Q2H ' : 'MOLECULAR DOCKING', 16, 22, { px: 10, w: 700, c: pal.ink, a: sstep(0, 500, t) * (1 - sstep(2800, 3400, t)) });
      } },
    { id:'optim', dur:14000,
      draw(t){
        const a = sstep(0, 500, t);
        const ox0 = W * 0.10, ox1 = W * 0.64, oy0 = H * 0.16, oy1 = H * 0.84;
        const sx = x => lerp(ox0, ox1, (x + OPT_RX) / (2 * OPT_RX));
        const sy = y => lerp(oy1, oy0, (y + OPT_RY) / (2 * OPT_RY));
        const step = 6;
        const nx = Math.ceil((ox1 - ox0) / step) + 1, ny = Math.ceil((oy1 - oy0) / step) + 1;
        const w2x = p2 => ((p2 - ox0) / (ox1 - ox0)) * 2 * OPT_RX - OPT_RX;
        const w2y = p2 => ((p2 - oy1) / (oy0 - oy1)) * 2 * OPT_RY - OPT_RY;
        const sampler = (gx, gy) => optF(w2x(ox0 + gx * step), w2y(oy0 + gy * step));
        [0.04, 0.1, 0.22, 0.45, 0.9, 1.7, 3.0].forEach((iso, i) => {
          traceContours(sampler, ox0, oy0, nx, ny, step, iso, pal.acc3, (0.5 - i * 0.05) * a, 1.1);
        });
        const reveal = sstep(500, this.dur * 0.88, t);
        const k = Math.max(1, Math.floor(reveal * OPT.path.length));
        C.globalAlpha = 0.35 * a;
        C.strokeStyle = pal.acc; C.lineWidth = 1.6;
        C.beginPath();
        OPT.path.forEach((p, i) => {
          const x = sx(p.x), y = sy(p.y);
          i ? C.lineTo(x, y) : C.moveTo(x, y);
        });
        C.stroke();
        C.globalAlpha = 0.9 * a;
        C.strokeStyle = pal.acc; C.lineWidth = 2;
        C.beginPath();
        const k0 = Math.max(0, k - 22);
        for (let i = k0; i < k; i++){
          const p = OPT.path[i];
          const x = sx(p.x), y = sy(p.y);
          i === k0 ? C.moveTo(x, y) : C.lineTo(x, y);
        }
        C.stroke();
        C.globalAlpha = 1;
        const cur = OPT.path[k - 1];
        const ccx = sx(cur.x), ccy = sy(cur.y);
        ball(ccx, ccy, 6.5, pal.acc, a, true);
        C.globalAlpha = 0.5 * a; C.strokeStyle = pal.acc; C.lineWidth = 1;
        C.beginPath(); C.arc(ccx, ccy, 11 + Math.sin(t * 0.01) * 2, 0, TAU); C.stroke();
        C.globalAlpha = 1;
        
        const p0 = OPT.path[0];
       
        const ox = sx(0), oy = sy(0);
        C.globalAlpha = 0.8 * a; C.strokeStyle = pal.acc2; C.lineWidth = 1.6;
        C.beginPath(); C.moveTo(ox - 6, oy - 6); C.lineTo(ox + 6, oy + 6); C.moveTo(ox + 6, oy - 6); C.lineTo(ox - 6, oy + 6); C.stroke();
        
        C.globalAlpha = 1;
        const lx0 = W * 0.70, lx1 = W * 0.95, ly0 = H * 0.16, ly1 = H * 0.40;
        C.strokeStyle = pal.rule; C.lineWidth = 1; C.globalAlpha = 0.8 * a;
        C.strokeRect(lx0, ly0, lx1 - lx0, ly1 - ly0);
        C.globalAlpha = a;
        const lmax = Math.max.apply(null, OPT.loss);
        C.strokeStyle = pal.acc3; C.lineWidth = 1.6;
        C.beginPath();
        for (let i = 0; i < k; i++){
          const x = lerp(lx0 + 4, lx1 - 4, i / (OPT.loss.length - 1));
          const y = lerp(ly1 - 4, ly0 + 4, OPT.loss[i] / lmax);
          i ? C.lineTo(x, y) : C.moveTo(x, y);
        }
        C.stroke();
        const mkx = lerp(lx0 + 4, lx1 - 4, (k - 1) / (OPT.loss.length - 1));
        const mky = lerp(ly1 - 4, ly0 + 4, OPT.loss[k - 1] / lmax);
        ball(mkx, mky, 3.8, pal.acc2, a);
        C.globalAlpha = 1;
       
      } },
    { id:'plm', dur:14000,
      draw(t){
        const a = sstep(0, 400, t);
        const L2 = Math.min(22, pdbSeq.length);
        const start = clamp(Math.floor(pdbSeq.length * 0.45) - (L2 >> 1), 0, Math.max(0, pdbSeq.length - L2));
        const win = pdbSeq.slice(start, start + L2);
        const mask = L2 >> 1;
        const target = win[mask] || 'A';
        const key = win + '|' + mask;
        if (plmCache.key !== key){
          const R = rng(777);
          const probs = [];
          for (let i = 0; i < 20; i++) probs.push(R() * 0.35);
          const ti = Math.max(0, AA20.indexOf(target));
          let s2 = 0; probs.forEach((v, i) => { if (i !== ti) s2 += v; });
          const f = s2 > 0 ? 0.13 / s2 : 0;
          for (let i = 0; i < 20; i++) if (i !== ti) probs[i] *= f;
          probs[ti] = 0.87;
          plmCache = { key, probs, ti };
        }
        
        const sx0 = W * 0.08;
        const cell = Math.min(24, (W * 0.84) / L2);
        const sq = Math.min(cell - 2, 18);
        const syR = H * 0.20;
        const seqA = sstep(200, 1400, t);
        const maskX = sx0 + mask * cell + cell / 2;

        // attention arcs from masked residue to context
        if (t > 900){
          const arcA = sstep(900, 1800, t);
          C.lineWidth = 1.2;
          [-4, -2, 3, 5].forEach((rel, ai) => {
            const targetIdx = mask + rel;
            if (targetIdx >= 0 && targetIdx < L2){
              const tx = sx0 + targetIdx * cell + cell / 2;
              const cpY = syR - 18 - Math.abs(rel) * 7;
              C.strokeStyle = [pal.acc, pal.acc3, pal.acc2, pal.colH][ai % 4];
              C.globalAlpha = arcA * 0.45;
              C.beginPath(); C.moveTo(maskX, syR - sq / 2); C.quadraticCurveTo((maskX + tx) / 2, cpY, tx, syR - sq / 2); C.stroke();
            }
          });
          C.globalAlpha = 1;
        }

        for (let i = 0; i < L2; i++){
          const eA = seqA * ease(clamp((t - 200 - i * 40) / 400, 0, 1));
          if (eA <= 0) continue;
          const x = sx0 + i * cell;
          if (i === mask){
            C.globalAlpha = eA;
            C.strokeStyle = pal.acc2; C.lineWidth = 1.6; C.setLineDash([3, 3]);
            C.strokeRect(x + 0.5, syR - sq / 2, cell - 2, sq);
            C.setLineDash([]);
            
          } else {
            C.globalAlpha = 0.75 * eA;
            C.fillStyle = mix(pal.colE, pal.bg, 0.55);
            C.beginPath(); C.roundRect(x + 0.5, syR - sq / 2, cell - 2, sq, 3); C.fill();
            
          }
        }
        C.globalAlpha = a;
        txt('CONTEXT', sx0, syR + sq + 12, { px: 8, a: 0.6 * a });
        const n = PLM_ATT.length;
        const S = Math.min(W * 0.30, H * 0.40);
        const ax0 = W * 0.10, ay0 = H * 0.42;
        const cellA = S / n;
        const sweep = clamp((t - 500) / (this.dur * 0.55), 0, 1) * 2;
        
        for (let i = 0; i < n; i++) for (let j = 0; j < n; j++){
          if ((i + j) / (2 * n) > sweep) continue;
          const v = PLM_ATT[i][j];
          C.globalAlpha = (0.1 + v * 0.75) * a;
          C.fillStyle = v > 0.55 ? pal.acc2 : v > 0.3 ? pal.acc : pal.colE;
          C.fillRect(ax0 + j * cellA, ay0 + i * cellA, Math.max(1, cellA - 0.8), Math.max(1, cellA - 0.8));
        }
        if (t > 500){
          const swp = ((t - 500) / 3800) % 1;
          const lx2 = ax0 + clamp(swp, 0, 1) * S;
          C.globalAlpha = 0.4 * a; C.strokeStyle = pal.acc2; C.lineWidth = 1;
          C.beginPath(); C.moveTo(lx2, ay0); C.lineTo(lx2, ay0 + S); C.stroke();
        }
        C.globalAlpha = 1;
        const bx0 = W * 0.50, bx1 = W * 0.94, yB = H * 0.84, maxH = H * 0.28;
        
        const bw = (bx1 - bx0) / 20;
        for (let i = 0; i < 20; i++){
          const grow = ease(clamp((t - 1200 - i * 90) / 700, 0, 1));
          if (grow <= 0) continue;
          const h = plmCache.probs[i] * maxH * grow;
          const x = bx0 + i * bw;
          const isT = i === plmCache.ti;
          C.globalAlpha = a;
          C.fillStyle = isT ? pal.acc3 : pal.colL;
          C.fillRect(x + bw * 0.15, yB - h, Math.max(1.5, bw * 0.7), h);
          if (bw > 9) txt(AA20[i], x + bw / 2, yB + 12, { al: 'center', px: 7.5, a: 0.6 * a, c: isT ? pal.acc3 : pal.faint });
        }
        C.globalAlpha = a;
        C.strokeStyle = pal.rule; C.lineWidth = 1;
        C.beginPath(); C.moveTo(bx0 - 4, yB); C.lineTo(bx1 + 4, yB); C.stroke();
        const labA = sstep(2000, 2800, t);
        if (labA > 0){
          const ti = plmCache.ti;
          const x = clamp(bx0 + ti * bw + bw / 2, 40, W - 70);
          txt('p(' + AA20[ti] + ' | ctx) = 0.87', x, yB - maxH - 28, { al: 'center', px: 9, w: 600, c: pal.acc3, a: labA });
        }
        
        C.globalAlpha = 1;
      } },
    { id:'diffusion', dur:16000,
      draw(t, now){
        const T = clamp(t / this.dur, 0, 1);
        const cos2 = u => { const c = Math.cos(clamp(u, 0, 1) * Math.PI / 2); return c * c; };
        let aa;
        if (T < 0.42) aa = cos2(T / 0.42);
        else if (T < 0.5) aa = 0;
        else if (T < 0.95) aa = 1 - cos2((T - 0.5) / 0.45);
        else aa = 1;
        const s = PS() * 1.08;
        const bob = Math.sin(now * 0.0004 + 4.2) * H * 0.008;
        const cx = W * 0.50, cy = H * 0.53 + bob;
        const env = sstep(0, 900, t);
        halo(cx, cy, extent * s * 1.3, (0.25 + aa * 0.25) * env);
        floorShadow(cx, H - 16, extent * s * 0.55, extent * s * 0.11, 0.18 * env * aa);
        const ry = 0.9, rx = -0.25 + Math.sin(now * 0.00019) * 0.06;
        const cy1 = Math.cos(ry), sy1 = Math.sin(ry), cx1 = Math.cos(rx), sx1 = Math.sin(rx);
        const la = Math.sqrt(aa), lb = Math.sqrt(1 - aa);
        const sig = extent * 0.52;
        const pts = PROT.map((p, i) => {
          const nz = diffNoise[i] || { x: 0, y: 0, z: 0 };
          let px = la * p.x + lb * nz.x * sig;
          let py = la * p.y + lb * nz.y * sig;
          let pz = la * p.z + lb * nz.z * sig;
          if (aa < 0.2){
            const wob = (0.2 - aa) * 5;
            px += Math.sin(now * 0.0012 + i * 1.7) * wob * 0.3;
            py += Math.cos(now * 0.001 + i * 2.3) * wob * 0.3;
          }
          const X = px * cy1 + pz * sy1, Z1 = -px * sy1 + pz * cy1;
          const Y = py * cx1 - Z1 * sx1;
          const Zv = py * sx1 + Z1 * cx1;
          return { sx: cx + X * s, sy: cy + Y * s, z: Zv, k: 1 + (Zv / (extent || 1)) * 0.15, t: p.t, rs: p.rs };
        });

        // score drift vectors during reverse process
        if (T >= 0.5 && T < 0.94){
          C.lineWidth = 1; C.strokeStyle = pal.acc3; C.globalAlpha = 0.35 * (1 - aa);
          for (let i = 0; i < pts.length; i += 6){
            const p = pts[i];
            const origX = cx + (PROT[i].x * cy1 + PROT[i].z * sy1) * s;
            const origY = cy + (PROT[i].y * cx1 - (-PROT[i].x * sy1 + PROT[i].z * cy1) * sx1) * s;
            C.beginPath(); C.moveTo(p.sx, p.sy); C.lineTo(lerp(p.sx, origX, 0.45), lerp(p.sy, origY, 0.45)); C.stroke();
          }
          C.globalAlpha = 1;
        }

        let zMin = 1e9, zMax = -1e9;
        pts.forEach(p => { zMin = Math.min(zMin, p.z); zMax = Math.max(zMax, p.z); });
        const zSpan = Math.max(1, zMax - zMin);
        const depth = z => (z - zMin) / zSpan;

        const bondA = sstep(0.35, 0.75, aa) * 0.75;
        const colCache = {};
        const colFor = tt => colCache[tt] || (colCache[tt] = aa > 0.97 ? resCol(tt) : mix(pal.gray, resCol(tt), aa));
        if (bondA > 0.02){
          C.lineCap = 'round';
          for (let i = 0; i < pts.length - 1; i++){
            const a2 = pts[i], b2 = pts[i + 1];
            if (a2.rs != null && b2.rs != null && Math.abs(b2.rs - a2.rs) > 2) continue;
            const dep = depth((a2.z + b2.z) / 2);
            C.globalAlpha = bondA * (0.6 + dep * 0.4);
            C.strokeStyle = mix(colFor(a2.t), pal.bg, (1 - dep) * 0.4);
            C.lineWidth = Math.max(1.2, s * 0.48 * ((a2.k || 1) + (b2.k || 1)) / 2);
            C.beginPath(); C.moveTo(a2.sx, a2.sy); C.lineTo(b2.sx, b2.sy); C.stroke();
          }
          C.globalAlpha = 1;
        }
        pts.slice().sort((p, q) => p.z - q.z).forEach(p => {
          const dep = depth(p.z);
          ball(p.sx, p.sy,
               Math.max(1.6, s * 0.78 * (0.55 + 0.45 * aa) * (p.k || 1)),
               mix(colFor(p.t), pal.bg, (1 - dep) * 0.35),
               0.5 + aa * 0.5);
        });
        const fwd = T < 0.5;
        txt(fwd ? 'FORWARD · q(xₜ | xₜ₋₁)' : 'REVERSE · pθ(xₜ₋₁ | xₜ)', W * 0.5, 26, { al: 'center', px: 11, w: 600, c: pal.ink });
        txt('t = ' + String(Math.round((1 - aa) * 1000)).padStart(4, '0') + ' / 1000', W * 0.5, 44, { al: 'center', px: 9, c: fwd ? pal.acc2 : pal.acc3 });
        const bw2 = Math.min(220, W * 0.38), bx0 = (W - bw2) / 2, by2 = H - 24;
        C.globalAlpha = 0.8; C.strokeStyle = pal.rule; C.lineWidth = 1;
        C.strokeRect(bx0, by2, bw2, 6);
        C.fillStyle = fwd ? pal.acc2 : pal.acc3;
        C.fillRect(bx0, by2, bw2 * (1 - aa), 6);
        C.globalAlpha = 1;
        if (W > 420) txt('NOISE SCHEDULE', bx0 - 10, by2 + 7, { px: 8, al: 'right', a: 0.7 });
        const doneA = sstep(this.dur * 0.96, this.dur, t);
        if (doneA > 0) txt('DE NOVO DESIGN · RMSD 1.1 Å', W * 0.5, by2 - 12, { al: 'center', px: 10, w: 600, c: pal.acc3, a: doneA });
        drawGimbal(cx - extent * s * 0.95, H - 36, ry, rx, 18);
      } }
  ];

  /* ── Realistic ligand: PETG β-Gal inhibitor derivative (18 atoms, CPK) ── */
  const LIG_MOL = [
    { x: -14, y: -4,  z:  3,  e: 'C' }, { x: -20, y:  8,  z: -2,  e: 'C' },
    { x: -12, y: 19,  z:  1,  e: 'C' }, { x:   2, y: 17,  z: -2,  e: 'C' },
    { x:   8, y:  4,  z:  2,  e: 'C' }, { x:  -1, y: -7,  z: -1,  e: 'O' },
    { x: -32, y: 10,  z: -3,  e: 'O' }, { x: -17, y: 30,  z:  2,  e: 'O' },
    { x:   8, y: 27,  z: -4,  e: 'O' }, { x:  21, y:  3,  z:  3,  e: 'C' },
    { x:  27, y: 14,  z:  4,  e: 'O' }, { x: -20, y: -16, z:  4,  e: 'S' },
    { x: -11, y: -28, z:  2,  e: 'C' }, { x: -16, y: -40, z:  3,  e: 'C' },
    { x:  -7, y: -51, z:  2,  e: 'C' }, { x:   6, y: -49, z:  0,  e: 'N' },
    { x:  11, y: -37, z: -1,  e: 'C' }, { x:   2, y: -26, z:  0,  e: 'C' }
  ];
  const LIG_BONDS = [
    { a:0, b:1 }, { a:1, b:2 }, { a:2, b:3 }, { a:3, b:4 }, { a:4, b:5 }, { a:5, b:0 },
    { a:1, b:6 }, { a:2, b:7 }, { a:3, b:8 }, { a:4, b:9 }, { a:9, b:10 },
    { a:0, b:11 }, { a:11, b:12 },
    { a:12, b:13 }, { a:13, b:14, d: true }, { a:14, b:15 }, { a:15, b:16, d: true }, { a:16, b:17 }, { a:17, b:12, d: true }
  ];

  function drawRealisticLigand(x, y, ang){
    C.save();
    C.translate(x, y);
    C.rotate(ang);
    const cosY = Math.cos(ang * 0.4), sinY = Math.sin(ang * 0.4);
    const projected = LIG_MOL.map(p => {
      const px = p.x * cosY + p.z * sinY;
      const pz = -p.x * sinY + p.z * cosY;
      return { x: px, y: p.y, z: pz, e: p.e };
    });
    // cast shadow — lifts the ligand off the pocket surface
    C.globalAlpha = 0.20;
    C.fillStyle = mix(pal.ink, pal.bg, 0.45);
    projected.forEach(p => {
      const rad = p.e === 'S' ? 5.8 : p.e === 'O' ? 5.0 : p.e === 'N' ? 5.2 : 4.4;
      C.beginPath(); C.arc(p.x + 2.5, p.y + 3.5, rad, 0, TAU); C.fill();
    });
    C.globalAlpha = 1;
    // bonds (with aromatic double bonds)
    LIG_BONDS.forEach(b => {
      const p1 = projected[b.a], p2 = projected[b.b];
      C.strokeStyle = mix(pal.ink, pal.bg, 0.2);
      C.lineWidth = 2.4;
      C.lineCap = 'round';
      C.beginPath(); C.moveTo(p1.x, p1.y); C.lineTo(p2.x, p2.y); C.stroke();
      if (b.d){
        const dx = p2.x - p1.x, dy = p2.y - p1.y;
        const len = Math.hypot(dx, dy) || 1;
        const nx = -dy / len * 2.4, ny = dx / len * 2.4;
        C.lineWidth = 1.2;
        C.beginPath(); C.moveTo(p1.x + nx, p1.y + ny); C.lineTo(p2.x + nx, p2.y + ny); C.stroke();
      }
    });
    // lit CPK atoms
    projected.slice().sort((a, b) => a.z - b.z).forEach(p => {
      const baseCol = pal.cpk[p.e] || pal.lig;
      const rad = p.e === 'S' ? 5.8 : p.e === 'O' ? 5.0 : p.e === 'N' ? 5.2 : 4.4;
      ball(p.x, p.y, rad, baseCol, 1, p.e === 'O' || p.e === 'S');
    });
    C.restore();
  }

  /* ── dock caches ── */
  const DOCK_RY = 0.85, DOCK_RX = -0.28;
  let sphCv = null, surfCv = null, stickCv = null;
  let dockDirty = true, dockAnchor = { x: 0, y: 0 }, dockBox = null, dockLig = null;

  function newLayer(){
    const cvEl = document.createElement('canvas');
    cvEl.width = Math.max(2, Math.round(W * DPR));
    cvEl.height = Math.max(2, Math.round(H * DPR));
    const c2 = cvEl.getContext('2d');
    c2.setTransform(DPR, 0, 0, DPR, 0, 0);
    c2.fillStyle = pal.bg; c2.fillRect(0, 0, W, H);
    return [cvEl, c2];
  }

  function ensureDockCaches(){
    if (!dockDirty && sphCv) return;
    const cx = W * 0.48, cy = H * 0.53, s = PSS();
    const pts = project(PROT, DOCK_RY, DOCK_RX, cx, cy, s, 0, 0, 0.15);
    const N = PROT.length;

    // authentic β-gal catalytic residues (Glu537 nucleophile, Tyr503, Glu461)
    let refIdx = [];
    const findRes = num => pts.findIndex(p => p.rs === num);
    const e537 = findRes(537), y503 = findRes(503), e461 = findRes(461);
    if (e537 >= 0 && y503 >= 0 && e461 >= 0){
      refIdx = [e537, y503, e461];
    } else {
      refIdx = [Math.floor(N * 0.35), Math.floor(N * 0.52), Math.floor(N * 0.68)].map(i => clamp(i, 0, N - 1));
    }

    let pc = { x: 0, y: 0, z: 0 };
    refIdx.forEach(i => { pc.x += PROT[i].x; pc.y += PROT[i].y; pc.z += PROT[i].z; });
    pc.x /= 3; pc.y /= 3; pc.z /= 3;
    const prad = clamp(extent * 0.22, 5, 15);
    let pocketPts = pts.filter(p => Math.hypot(PROT[p.i].x - pc.x, PROT[p.i].y - pc.y, PROT[p.i].z - pc.z) < prad);
    if (pocketPts.length < 3) pocketPts = pts.slice(Math.floor(N / 2) - 3, Math.floor(N / 2) + 3);

    let ax = 0, ay = 0;
    pocketPts.forEach(p => { ax += p.sx; ay += p.sy; });
    ax /= pocketPts.length; ay /= pocketPts.length;
    dockAnchor = { x: ax, y: ay };

    // 1) space-filling spheres layer
    {
      const [cvEl, c2] = newLayer(); sphCv = cvEl;
      const saved = C; C = c2;
      drawProtein(pts, s, 1.05);
      C = saved;
    }
    // 2) Gaussian surface layer (diagonal key-light sheen)
    {
      const [cvEl, c2] = newLayer(); surfCv = cvEl;
      const saved = C; C = c2;
      pts.slice().sort((a, b) => a.z - b.z).forEach(p => {
        const r = s * 2.5;
        const col = mix(resCol(p.t), '#ffffff', 0.15);
        const g = C.createRadialGradient(p.sx, p.sy, r * 0.1, p.sx, p.sy, r);
        g.addColorStop(0, col); g.addColorStop(0.55, col); g.addColorStop(1, mix(col, pal.bg, 1));
        C.globalAlpha = 0.9;
        C.fillStyle = g;
        C.beginPath(); C.arc(p.sx, p.sy, r, 0, TAU); C.fill();
      });
      C.globalAlpha = 1;
      C.globalCompositeOperation = 'source-atop';
      const lg = C.createLinearGradient(cx - extent * s, cy - extent * s, cx + extent * s * 0.3, cy + extent * s * 1.2);
      lg.addColorStop(0, 'rgba(255,255,255,0.38)');
      lg.addColorStop(0.5, 'rgba(255,255,255,0)');
      lg.addColorStop(1, 'rgba(0,0,0,0.18)');
      C.fillStyle = lg; C.fillRect(0, 0, W, H);
      pocketPts.forEach(p => {
        const g = C.createRadialGradient(p.sx, p.sy, 1, p.sx, p.sy, s * 3.8);
        g.addColorStop(0, pal.acc2); g.addColorStop(1, pal.bg);
        C.globalAlpha = 0.32; C.fillStyle = g;
        C.beginPath(); C.arc(p.sx, p.sy, s * 3.8, 0, TAU); C.fill();
      });
      C.globalAlpha = 1;
      C.globalCompositeOperation = 'source-over';
      let bx0 = 1e9, by0 = 1e9, bx1 = -1e9, by1 = -1e9;
      pts.forEach(p => { bx0 = Math.min(bx0, p.sx); by0 = Math.min(by0, p.sy); bx1 = Math.max(bx1, p.sx); by1 = Math.max(by1, p.sy); });
      const pad = s * 4.5;
      bx0 -= pad; by0 -= pad; bx1 += pad; by1 += pad;
      const step = 4, nx = Math.ceil((bx1 - bx0) / step) + 1, ny = Math.ceil((by1 - by0) / step) + 1;
      const field = new Float32Array(nx * ny);
      const sig2 = 2 * Math.pow(s * 2.4, 2);
      const reach = s * 8;
      pts.forEach(p => {
        const gx0 = Math.max(0, Math.floor((p.sx - bx0 - reach) / step)), gx1 = Math.min(nx - 1, Math.ceil((p.sx - bx0 + reach) / step));
        const gy0 = Math.max(0, Math.floor((p.sy - by0 - reach) / step)), gy1 = Math.min(ny - 1, Math.ceil((p.sy - by0 + reach) / step));
        for (let gy = gy0; gy <= gy1; gy++) for (let gx = gx0; gx <= gx1; gx++){
          const dx = bx0 + gx * step - p.sx, dy = by0 + gy * step - p.sy;
          field[gy * nx + gx] += Math.exp(-(dx * dx + dy * dy) / sig2);
        }
      });
      traceContours((gx, gy) => field[gy * nx + gx], bx0, by0, nx, ny, step, 0.45, mix(pal.acc, '#ffffff', 0.25), 0.40, 1.1);
      traceContours((gx, gy) => field[gy * nx + gx], bx0, by0, nx, ny, step, 0.90, mix(pal.acc, '#000000', 0.10), 0.28, 1.0);
      C = saved;
    }
    // 3) ball-and-stick layer
    {
      const [cvEl, c2] = newLayer(); stickCv = cvEl;
      const saved = C; C = c2;
      let zMin = 1e9, zMax = -1e9;
      pts.forEach(p => { zMin = Math.min(zMin, p.z); zMax = Math.max(zMax, p.z); });
      const zSpan = Math.max(1, zMax - zMin);
      const depth = zz => (zz - zMin) / zSpan;
      const inPocket = p => pocketPts.indexOf(p) >= 0;
      const bonds = [];
      for (let i = 0; i < pts.length - 1; i++){
        const a = pts[i], b = pts[i + 1];
        if (a.rs != null && b.rs != null && Math.abs(b.rs - a.rs) > 2) continue;
        bonds.push([a, b]);
      }
      bonds.sort((a, b) => (a[0].z + a[1].z) - (b[0].z + b[1].z));
      C.lineCap = 'round';
      bonds.forEach(([a, b]) => {
        const dep = depth((a.z + b.z) / 2);
        C.globalAlpha = 0.6 + dep * 0.35;
        C.strokeStyle = mix(mix(resCol(a.t), '#000000', 0.2), pal.bg, (1 - dep) * 0.35);
        C.lineWidth = Math.max(1.2, s * 0.72 * ((a.k || 1) + (b.k || 1)) / 2);
        C.beginPath(); C.moveTo(a.sx, a.sy); C.lineTo(b.sx, b.sy); C.stroke();
      });
      C.globalAlpha = 1;
      pts.slice().sort((a, b) => a.z - b.z).forEach(p => {
        const pk = inPocket(p);
        const dep = depth(p.z);
        ball(p.sx, p.sy,
             Math.max(1.4, s * (pk ? 1.35 : 0.92) * (p.k || 1)),
             pk ? mix(mix(pal.acc2, '#ffffff', 0.15), pal.bg, (1 - dep) * 0.25) : mix(resCol(p.t), pal.bg, (1 - dep) * 0.35),
             0.75 + dep * 0.25, pk);
      });
      C = saved;
    }
    const half = clamp(prad * 0.8, 3.5, 11);
    const corners3 = [];
    for (let i = 0; i < 8; i++)
      corners3.push({ x: pc.x + (i & 1 ? half : -half), y: pc.y + (i & 2 ? half : -half), z: pc.z + (i & 4 ? half : -half) });
    const cy1 = Math.cos(DOCK_RY), sy1 = Math.sin(DOCK_RY), cx1 = Math.cos(DOCK_RX), sx1 = Math.sin(DOCK_RX);
    const corners = corners3.map(p => {
      const X = p.x * cy1 + p.z * sy1, Z1 = -p.x * sy1 + p.z * cy1;
      const Y = p.y * cx1 - Z1 * sx1;
      return { x: cx + X * s, y: cy + Y * s };
    });
    let minX = 1e9, minY = 1e9;
    corners.forEach(p => { minX = Math.min(minX, p.x); minY = Math.min(minY, p.y); });
    dockBox = { corners, labelX: minX + 6, labelY: minY - 12, d: Math.round(half * 2) };
    const rA = pts[refIdx[0]], rB = pts[refIdx[1]], rC = pts[refIdx[2]];
    const lab = i => (PROT[i].rn || 'RES') + (PROT[i].rs != null ? PROT[i].rs : i);
    const dxn = ax + 60, dyn = ay - 60, dl = Math.hypot(dxn - ax, dyn - ay) || 1;
    dockLig = {
      startX: W * 0.94, startY: H * 0.14, tx: ax, ty: ay,
      dx: (dxn - ax) / dl, dy: (dyn - ay) / dl,
      bonds: [
        { x: rA.sx, y: rA.sy, d: '2.8 Å' },
        { x: rB.sx, y: rB.sy, d: '3.1 Å' }
      ],
      labels: [
        { s: lab(refIdx[0]), ax: rA.sx, ay: rA.sy, tx: rA.sx - 88, ty: rA.sy - 34 },
        { s: lab(refIdx[1]), ax: rB.sx, ay: rB.sy, tx: rB.sx + 30, ty: rB.sy - 42 },
        { s: lab(refIdx[2]), ax: rC.sx, ay: rC.sy, tx: rC.sx + 34, ty: rC.sy + 36 }
      ]
    };
    dockDirty = false;
  }

  function hud(p, a){
    const n = 12, th = 6, gap = 3, x0 = 18, yB = H - 14;
    const f = Math.floor(clamp(p, 0, 1) * n + 1e-4);
    ctx.globalAlpha = 0.85 * a;
    for (let i = 0; i < n; i++){
      const y = yB - (i + 1) * (th + gap) + gap / 2;
      ctx.fillStyle = i < f ? pal.acc : mix(pal.rule, pal.bg, 0.5);
      ctx.fillRect(x0, y, th, th);
    }
    ctx.globalAlpha = 1;
  }

  /* ══ act sequencing: smooth crossfades via frozen-frame snapshots ══ */
  const CROSS = 1000;
  const snapCv = document.createElement('canvas');
  let snapCtx = null, snapReady = false;

  function ensureSnap(){
    if (snapCv.width !== canvas.width || snapCv.height !== canvas.height || !snapCtx){
      snapCv.width = Math.max(2, canvas.width);
      snapCv.height = Math.max(2, canvas.height);
      snapCtx = snapCv.getContext('2d');
    }
    snapCtx.setTransform(DPR, 0, 0, DPR, 0, 0);
  }
  function renderSnap(act, tt){
    ensureSnap();
    const saved = C;
    C = snapCtx;
    snapCtx.fillStyle = pal.bg; snapCtx.fillRect(0, 0, W, H);
    act.draw(tt, performance.now());
    C = saved;
    snapReady = true;
  }

  let actIdx = 0, actStart = performance.now(), introStart = performance.now();
  let raf = 0, visible = true;

  function renderFrame(now){
    let act = ACTS[actIdx];
    let t = now - actStart;
    let guard = 0;
    while (t >= act.dur + CROSS && guard++ < 24){
      const localT = t - act.dur;
      actIdx = (actIdx + 1) % ACTS.length;
      actStart = now - localT;
      act = ACTS[actIdx];
      t = localT;
      snapReady = false;
    }
    const intro = sstep(0, 700, now - introStart);
    paintBackdrop(ctx, now);
    let prog = 0;
    if (intro > 0.002){
      if (t < act.dur){
        prog = clamp(t / act.dur, 0, 1);
        C = sctx;
        sctx.fillStyle = pal.bg; sctx.fillRect(0, 0, W, H);
        act.draw(t, now);
        ctx.globalAlpha = intro;
        ctx.drawImage(scene, 0, 0, W, H);
        ctx.globalAlpha = 1;
      } else {
        // crossfade: frozen final frame of current act dissolves into the next act
        const cf = clamp((t - act.dur) / CROSS, 0, 1);
        const s2 = sstep(0, 1, cf);
        const next = ACTS[(actIdx + 1) % ACTS.length];
        const lt = t - act.dur;
        prog = clamp(lt / next.dur, 0, 1);
        if (!snapReady) renderSnap(act, Math.min(t, act.dur));
        ctx.globalAlpha = intro * (1 - s2);
        ctx.drawImage(snapCv, 0, 0, W, H);
        ctx.globalAlpha = 1;
        C = sctx;
        sctx.fillStyle = pal.bg; sctx.fillRect(0, 0, W, H);
        next.draw(Math.min(lt, next.dur), now);
        ctx.globalAlpha = intro * s2;
        ctx.drawImage(scene, 0, 0, W, H);
        ctx.globalAlpha = 1;
      }
    }
    ctx.fillStyle = pal.bg; ctx.globalAlpha = VEIL; ctx.fillRect(0, 0, W, H); ctx.globalAlpha = 1;
    hud(prog, intro);
  }

  function loop(now){
    raf = requestAnimationFrame(loop);
    if (!visible) return;
    renderFrame(now);
  }

  function renderStatic(){
    C = sctx;
    sctx.fillStyle = pal.bg; sctx.fillRect(0, 0, W, H);
    const fold = ACTS.find(a => a.id === 'fold');
    fold.draw(fold.dur * 0.85, performance.now());
    paintBackdrop(ctx, performance.now());
    ctx.drawImage(scene, 0, 0, W, H);
    ctx.fillStyle = pal.bg; ctx.globalAlpha = VEIL; ctx.fillRect(0, 0, W, H); ctx.globalAlpha = 1;
    hud(0.8, 1);
  }

  function skipForward(){
    if (reduced) return;
    const now = performance.now(), t = now - actStart, act = ACTS[actIdx];
    if (t < act.dur){
      actStart = now - act.dur;      // jump straight into the crossfade
      snapReady = false;
    } else {
      const lt = t - act.dur;        // commit the next act immediately
      actIdx = (actIdx + 1) % ACTS.length;
      actStart = now - lt;
      snapReady = false;
    }
  }

  function goBack(){
    if (reduced) return;
    actIdx = (actIdx - 1 + ACTS.length) % ACTS.length;
    actStart = performance.now();
    snapReady = false;
  }

  banner.addEventListener('pointerdown', skipForward);
  addEventListener('keydown', e => {
    const r = banner.getBoundingClientRect();
    if (r.bottom < 0 || r.top > innerHeight) return;
    if (e.key === 'ArrowRight') skipForward();
    if (e.key === 'ArrowLeft') goBack();
  });
  addEventListener('pageshow', e => {
    if (e.persisted){
      actIdx = 0; actStart = performance.now(); introStart = performance.now();
      dockDirty = true; snapReady = false;
      ctx.fillStyle = pal.bg; ctx.fillRect(0, 0, W, H);
    }
  });

  new MutationObserver(() => { readPal(); dockDirty = true; snapReady = false; if (reduced) renderStatic(); })
    .observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] });
  if ('IntersectionObserver' in window)
    new IntersectionObserver(en => { visible = en[0].isIntersecting; }).observe(banner);
  if ('ResizeObserver' in window) new ResizeObserver(resize).observe(banner);
  else addEventListener('resize', resize);

  resize();
  loadPDB();
  if (reduced) renderStatic();
  else raf = requestAnimationFrame(loop);
}

if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', initBioHero);
else initBioHero();
})();