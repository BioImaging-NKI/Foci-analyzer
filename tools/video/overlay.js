// Drawn on top of Foci Analyzer while a video is recorded (tools/video): a mouse pointer that glides to its
// target, a ripple where it clicks, a box around what matters and a short caption. Put in every page with
// add_init_script; nothing here reacts to the mouse (pointer-events: none), so the program works as usual.
(() => {
  const Z = 2147483000;
  const css = `
    #fav-layer { position: fixed; inset: 0; pointer-events: none; z-index: ${Z}; }
    #fav-cursor { position: fixed; left: 0; top: 0; pointer-events: none; width: 30px; height: 30px; z-index: ${Z + 3};
      transform: translate(-100px, -100px); filter: drop-shadow(1px 2px 2px rgba(0,0,0,.45)); }
    .fav-ripple { position: fixed; pointer-events: none; width: 18px; height: 18px; margin: -9px 0 0 -9px; border-radius: 50%;
      border: 3px solid #ffb000; z-index: ${Z + 2}; animation: fav-ripple .6s ease-out forwards; }
    @keyframes fav-ripple { from { transform: scale(.4); opacity: 1; } to { transform: scale(3.2); opacity: 0; } }
    .fav-box { position: fixed; pointer-events: none; border: 4px solid #ffb000; border-radius: 10px; z-index: ${Z + 1};
      box-shadow: 0 0 0 4000px rgba(0,0,0,.0); transition: opacity .35s, box-shadow .35s; opacity: 0; }
    .fav-box.on { opacity: 1; }
    .fav-box.dim.on { box-shadow: 0 0 0 4000px rgba(0,0,0,.35); }
    #fav-caption { position: fixed; pointer-events: none; left: 50%; bottom: 84px; transform: translateX(-50%); z-index: ${Z + 1};
      max-width: 1400px; padding: 14px 28px; border-radius: 12px; background: rgba(20,24,32,.88); color: #fff;
      font: 600 30px/1.3 "Segoe UI", system-ui, sans-serif; text-align: center; opacity: 0; transition: opacity .3s; }
    #fav-caption.on { opacity: 1; }
    #fav-caption.top { bottom: auto; top: 120px; }`;
  const arrow = `<svg viewBox="0 0 30 30" width="30" height="30"><path d="M3 2 L3 24 L9 18.5 L13 27 L17 25.2 L13 16.8 L21 16.8 Z"
    fill="#fff" stroke="#000" stroke-width="1.6" stroke-linejoin="round"/></svg>`;
  let layer, cursor, caption, x = -100, y = -100;
  function mount() {
    if (document.getElementById("fav-layer")) return;
    const style = document.createElement("style"); style.textContent = css; document.head.append(style);
    layer = document.createElement("div"); layer.id = "fav-layer";
    cursor = document.createElement("div"); cursor.id = "fav-cursor"; cursor.innerHTML = arrow;
    caption = document.createElement("div"); caption.id = "fav-caption";
    layer.append(caption); document.documentElement.append(layer, cursor);
    place(x, y);
  }
  // the tip of the arrow is at (3, 2) of the picture
  const place = (px, py) => { x = px; y = py; if (cursor) cursor.style.transform = `translate(${px - 3}px, ${py - 2}px)`; };
  const ease = (t) => (t < 0.5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2);
  window.FAV = {
    // glide from where the pointer is to (tx, ty) in ms; resolves when it is there
    move(tx, ty, ms) {
      mount();
      const x0 = x < 0 ? tx - 300 : x, y0 = y < 0 ? ty + 200 : y, t0 = performance.now();
      return new Promise((done) => {
        const step = (now) => {
          const t = Math.min(1, (now - t0) / ms), e = ease(t);
          // a slight curve, as a hand moves
          const bend = Math.sin(Math.PI * t) * 0.08 * Math.hypot(tx - x0, ty - y0);
          place(x0 + (tx - x0) * e + bend * 0.3, y0 + (ty - y0) * e - bend * 0.5 * (tx > x0 ? 1 : -1) * 0.3);
          if (t < 1) requestAnimationFrame(step); else { place(tx, ty); done(); }
        };
        requestAnimationFrame(step);
      });
    },
    at() { return [x, y]; },
    jump(tx, ty) { mount(); place(tx, ty); },
    ripple() {
      mount();
      const r = document.createElement("div"); r.className = "fav-ripple";
      r.style.left = `${x}px`; r.style.top = `${y}px`; layer.append(r);
      setTimeout(() => r.remove(), 700);
    },
    // a box around a part of the window (x, y, w, h); dim: darken the rest
    box(bx, by, bw, bh, ms, dim) {
      mount();
      const b = document.createElement("div"); b.className = `fav-box${dim ? " dim" : ""}`;
      const pad = 6;
      Object.assign(b.style, { left: `${bx - pad}px`, top: `${by - pad}px`, width: `${bw + 2 * pad}px`, height: `${bh + 2 * pad}px` });
      layer.append(b); requestAnimationFrame(() => b.classList.add("on"));
      setTimeout(() => { b.classList.remove("on"); setTimeout(() => b.remove(), 400); }, ms);
    },
    caption(text, ms, top) {
      mount();
      caption.textContent = text; caption.classList.toggle("top", !!top); caption.classList.add("on");
      clearTimeout(caption.timer);
      if (ms) caption.timer = setTimeout(() => caption.classList.remove("on"), ms);
    },
    uncaption() { if (caption) caption.classList.remove("on"); },
  };
  // The file and folder dialogs of Windows are not part of the page, so they cannot be filmed: the video sets
  // what "the user chose" (FAV.pick = { paths, ms }) and the answer comes after ms, as if a dialog was used.
  const realFetch = window.fetch.bind(window);
  window.fetch = async (url, opts) => {
    const pick = window.FAV.pick;
    if (String(url).endsWith("/api/pick")) {  // never a real dialog on the desktop while filming
      window.FAV.pick = null;
      await new Promise((r) => setTimeout(r, pick?.ms || 0));
      return new Response(JSON.stringify({ paths: pick?.paths || [] }), { status: 200, headers: { "Content-Type": "application/json" } });
    }
    return realFetch(url, opts);
  };
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", mount); else mount();
})();
