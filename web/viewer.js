"use strict";
globalThis.PocketViewer = (() => {
  const colors = {
    initial: "#78cbd4",
    final: "#ffad6f",
    ligand: "#f2e3a5",
    protein: "#85b9ba",
    selected: "#dceba4",
  };
  const mean = (points) => [0, 1, 2].map((k) => points.reduce((a, v) => a + v[k], 0) / points.length);
  const diff = (a, b) => a.map((x, i) => x - b[i]);
  const length = (a) => Math.hypot(...a);
  const mult = (v, m) => [0, 1, 2].map((j) => v[0] * m[0][j] + v[1] * m[1][j] + v[2] * m[2][j]);
  function adjust(pos, registered, alternative) {
    const inv = registered.rotation[0].map((_, j) => registered.rotation.map((row) => row[j]));
    const raw = mult(diff(pos, registered.translation), inv);
    return mult(raw, alternative.rotation).map((v, i) => v + alternative.translation[i]);
  }
  function endpointScene(data, state) {
    const model = data.replay,
      chosen = model.residues[state.residue],
      pocket = state.view === "pocket",
      fits = model.fits;
    const points = [],
      edges = [],
      labels = [],
      resHits = [];
    const add = (a, b, color, width, alpha) => edges.push({ a, b, color, width, alpha });
    const dot = (pos, color, r, alpha = 1, index = null) => {
      points.push({ pos, color, r, alpha });
      if (index != null) resHits.push({ pos, index });
    };
    const pos = (p, frame) =>
      frame === "final" && state.fit === 1 && fits[1].status === "available"
        ? adjust(p, fits[0], fits[1])
        : p;
    const sides = state.stage === "overlay" ? ["initial", "final"] : [state.stage];
    const idx = new Map(model.ligand.map((a, i) => [a.name, i]));
    for (const side of sides) {
      const prev = side === "initial",
        tone = colors[side];
      const ca = model.residues.map((r) => pos(r[prev ? "initial_ca" : "final_ca"], side));
      const lig = model.ligand.map((a) => pos(a[side], side));
      const atomMap = model.atom_map;
      if (!pocket || !atomMap) {
        for (let i = 1; i < ca.length; i++)
          add(
            ca[i - 1],
            ca[i],
            tone,
            pocket ? 1.1 : 2.5,
            state.stage === "overlay" ? (prev ? 0.3 : 0.63) : 0.8,
          );
        ca.forEach((p, i) => {
          if (i === state.residue) dot(p, colors.selected, 4.4, 1, i);
          else resHits.push({ pos: p, index: i });
        });
        for (const b of model.bonds) add(lig[idx.get(b.left)], lig[idx.get(b.right)], tone, 3.5, 1);
        lig.forEach((p) => dot(p, tone, pocket ? 3 : 2, 1));
      } else {
        const xyz = atomMap.atoms.map((a) => pos(a[side], side));
        for (const [i, j] of atomMap.bonds) {
          const a = atomMap.atoms[i],
            b = atomMap.atoms[j],
            isLig = a.role === "ligand" && b.role === "ligand";
          const active = a.residue_index === state.residue && b.residue_index === state.residue;
          const width = isLig ? 4.2 : active ? 3.1 : 1.55;
          add(xyz[i], xyz[j], tone, width, isLig || active ? 0.99 : prev ? 0.24 : 0.38);
        }
        atomMap.atoms.forEach((a, i) => {
          const isLig = a.role === "ligand",
            active = a.residue_index === state.residue;
          if (isLig || active) dot(xyz[i], tone, isLig ? 3.8 : 2.6, 1);
          if (a.residue_index != null) resHits.push({ pos: xyz[i], index: a.residue_index });
        });
      }
      const a = pos(chosen[prev ? "initial_protein" : "final_protein"], side),
        b = pos(chosen[prev ? "initial_partner" : "final_partner"], side);
      edges.push({ a, b, color: tone, width: 2, alpha: 0.95, dashed: true });
      dot(a, colors.selected, 4, 1, state.residue);
      if (side === sides[sides.length - 1]) {
        labels.push({
          pos: a,
          text:
            chosen.resname +
            " " +
            chosen.resid +
            " · " +
            chosen[prev ? "initial_protein_name" : "final_protein_name"],
          offset: [10, -16],
        });
        labels.push({ pos: mean(lig), text: "BEN", offset: [-32, 23] });
      }
    }
    const boxPoints =
      pocket && model.atom_map
        ? model.atom_map.atoms.map((a) => a.initial)
        : model.residues.map((r) => r.initial_ca);
    const anchor =
      pocket && chosen.reference_shell ? mean(model.ligand.map((a) => a.initial)) : mean(boxPoints);
    if (pocket && !chosen.reference_shell) boxPoints.push(chosen.initial_protein);
    const radius = Math.max(...boxPoints.map((v) => length(diff(v, anchor))), 0.1);
    return {
      edges,
      points,
      labels,
      resHits,
      anchor,
      radius,
      scaleNm: pocket ? 0.2 : 1,
      description: (pocket ? "Reference pocket" : "Protein C-alpha trace") + " · " + sides.join(" and "),
    };
  }
  function trajectoryScene(example, index) {
    const f = example.frame_coordinates.frame_map[index],
      points = [],
      edges = [],
      labels = [],
      resHits = [];
    if (!f || example.frames[index].time_ps !== f.time_ps) throw Error("Frame and metric timestamps differ.");
    const ca = f.ca,
      lig = f.ligand,
      center = mean([...ca, ...lig]);
    for (let i = 1; i < ca.length; i++)
      edges.push({ a: ca[i - 1], b: ca[i], color: colors.initial, width: 3, alpha: 0.85 });
    for (let i = 0; i < ca.length; i++) {
      points.push({ pos: ca[i], color: colors.initial, r: 5.5, alpha: 1 });
      labels.push({
        pos: ca[i],
        text: example.residues[i].resname + " " + example.residues[i].resid,
        offset: [7, -11],
      });
    }
    if (lig.length === 2) edges.push({ a: lig[0], b: lig[1], color: colors.final, width: 3.5, alpha: 1 });
    for (const p of lig) points.push({ pos: p, color: colors.final, r: 5, alpha: 1 });
    labels.push({ pos: lig[0], text: "BEN", offset: [5, 17] });
    return {
      edges,
      points,
      labels,
      resHits,
      anchor: center,
      radius: Math.max(...[...ca, ...lig].map((x) => length(diff(x, center)))),
      scaleNm: 0.1,
      description: "Synthetic frame · " + f.time_ps + " ps",
    };
  }
  let observer = null;
  function mount(canvas, scene, state, onPick) {
    if (observer) observer.disconnect();
    if (!canvas) return;
    const context = canvas.getContext("2d");
    if (!context) {
      canvas.replaceWith(document.createTextNode("Use the synchronized measurements table below."));
      return;
    }
    let hits = [],
      drag = null;
    function draw() {
      const rect = canvas.getBoundingClientRect(),
        w = rect.width,
        h = rect.height;
      if (w <= 0 || h <= 0) return;
      const density = Math.min(window.devicePixelRatio || 1, 2);
      canvas.width = Math.round(w * density);
      canvas.height = Math.round(h * density);
      context.setTransform(density, 0, 0, density, 0, 0);
      const cos = Math.cos(state.yaw),
        sin = Math.sin(state.yaw),
        cp = Math.cos(state.pitch),
        sp = Math.sin(state.pitch),
        scale = ((0.47 * Math.min(w, h)) / scene.radius) * state.zoom;
      const rotate = (p) => {
        const a = cos * p[0] + sin * p[2],
          b = -sin * p[0] + cos * p[2];
        return [a, cp * p[1] - sp * b, sp * p[1] + cp * b];
      };
      const proj = (p) => {
        const [x, y, z] = rotate(diff(p, scene.anchor));
        return { x: w * 0.5 + x * scale, y: h * 0.5 - y * scale, z };
      };
      context.clearRect(0, 0, w, h);
      context.lineCap = "round";
      context.save();
      context.globalAlpha = 0.24;
      context.strokeStyle = "#46676c";
      context.lineWidth = 0.6;
      for (let i = 1; i < 9; i++) {
        context.beginPath();
        context.moveTo((w * i) / 9, 0);
        context.lineTo((w * i) / 9, h);
        context.stroke();
      }
      for (let i = 1; i < 6; i++) {
        context.beginPath();
        context.moveTo(0, (h * i) / 6);
        context.lineTo(w, (h * i) / 6);
        context.stroke();
      }
      context.restore();
      const drawing = [];
      for (const edge of scene.edges) {
        const a = proj(edge.a),
          b = proj(edge.b);
        drawing.push({ a, b, z: (a.z + b.z) / 2, edge });
      }
      for (const p of scene.points) {
        const a = proj(p.pos);
        drawing.push({ a, z: a.z, p });
      }
      drawing.sort((a, b) => a.z - b.z);
      for (const item of drawing) {
        const { a, b, edge, p } = item;
        context.beginPath();
        if (edge) {
          context.strokeStyle = edge.color;
          context.lineWidth = edge.width;
          context.globalAlpha = edge.alpha;
          context.setLineDash(edge.dashed ? [4, 4] : []);
          context.moveTo(a.x, a.y);
          context.lineTo(b.x, b.y);
          context.stroke();
        } else {
          context.globalAlpha = p.alpha;
          context.fillStyle = p.color;
          context.arc(a.x, a.y, p.r, 0, Math.PI * 2);
          context.fill();
        }
      }
      context.globalAlpha = 1;
      context.setLineDash([]);
      context.font = "11px Consolas, monospace";
      for (const label of scene.labels) {
        const p = proj(label.pos),
          tw = context.measureText(label.text).width;
        const x = Math.max(5, Math.min(w - tw - 6, p.x + label.offset[0])),
          y = Math.max(18, Math.min(h - 9, p.y + label.offset[1]));
        context.fillStyle = "rgba(12,26,30,.9)";
        context.fillRect(x - 3, y - 11, tw + 6, 15);
        context.fillStyle = "#e5f3e9";
        context.fillText(label.text, x, y);
      }
      const bar = scene.scaleNm * scale,
        sx = w - 16,
        sy = h - 15;
      context.strokeStyle = "#d8e4dd";
      context.lineWidth = 1.2;
      context.beginPath();
      context.moveTo(sx - bar, sy - 3);
      context.lineTo(sx - bar, sy);
      context.lineTo(sx, sy);
      context.lineTo(sx, sy - 3);
      context.stroke();
      context.textAlign = "right";
      context.fillStyle = "#b9cdcd";
      context.fillText(scene.scaleNm + " nm", sx, sy - 6);
      context.textAlign = "left";
      const origin = { x: 26, y: h - 27 };
      for (const [v, label, color] of [
        [[1, 0, 0], "x", "#ffad76"],
        [[0, 1, 0], "y", "#c6dc92"],
        [[0, 0, 1], "z", "#82d1da"],
      ]) {
        const [x, y] = rotate(v),
          ex = origin.x + x * 14,
          ey = origin.y - y * 14;
        context.beginPath();
        context.strokeStyle = color;
        context.moveTo(origin.x, origin.y);
        context.lineTo(ex, ey);
        context.stroke();
        context.fillStyle = color;
        context.fillText(label, ex + x * 4 - 2, ey - y * 4 + 3);
      }
      hits = scene.resHits.map((v) => ({ ...proj(v.pos), index: v.index }));
    }
    function rotate(dx, dy) {
      state.yaw += dx;
      state.pitch = Math.max(-1.5, Math.min(1.5, state.pitch + dy));
      draw();
    }
    canvas.onpointerdown = (ev) => {
      drag = { startX: ev.clientX, startY: ev.clientY, x: ev.clientX, y: ev.clientY, moved: false };
      canvas.setPointerCapture(ev.pointerId);
    };
    canvas.onpointermove = (ev) => {
      if (!drag) return;
      drag.moved ||= Math.hypot(ev.clientX - drag.startX, ev.clientY - drag.startY) > 4;
      if (drag.moved) rotate((ev.clientX - drag.x) * 0.012, (ev.clientY - drag.y) * 0.012);
      drag.x = ev.clientX;
      drag.y = ev.clientY;
    };
    canvas.onpointercancel = () => {
      drag = null;
    };
    canvas.onpointerup = (ev) => {
      if (drag && !drag.moved && onPick) {
        const rect = canvas.getBoundingClientRect();
        let nearest = 13 ** 2,
          idx = null;
        for (const p of hits) {
          const distance = (p.x - ev.clientX + rect.left) ** 2 + (p.y - ev.clientY + rect.top) ** 2;
          if (distance < nearest) {
            nearest = distance;
            idx = p.index;
          }
        }
        if (idx != null) onPick(idx);
      }
      drag = null;
    };
    canvas.onkeydown = (ev) => {
      const keys = {
        ArrowLeft: [-0.14, 0],
        ArrowRight: [0.14, 0],
        ArrowUp: [0, -0.14],
        ArrowDown: [0, 0.14],
      };
      if (keys[ev.key]) {
        ev.preventDefault();
        rotate(...keys[ev.key]);
      }
    };
    observer = new ResizeObserver(draw);
    observer.observe(canvas);
    draw();
  }
  return { endpointScene, trajectoryScene, mount, adjust };
})();
