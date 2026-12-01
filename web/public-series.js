"use strict";
globalThis.PocketPublic = (() => {
  const { series: d, independent: checks } = POCKET_PUBLIC;
  const { n, escape: e, pct, select, table, panel, facts, legend, trace, action } = PocketUI;
  const tones = ["#a2e8ce", "#ffa46c", "#a5bcf4"];
  const rid = (i) => d.residues[i].chain + " · " + d.residues[i].name + " " + d.residues[i].resid;
  function chosen(s) {
    const seg = d.segments[Number(s.publicSegment) || 0],
      offset = Math.max(0, Math.min(seg.frames - 1, Number(s.publicFrame) || 0));
    return { seg, offset, i: seg.start + offset };
  }
  function toolbar(s, extra = "") {
    return (
      '<div class="toolbar">' +
      select(
        "publicSegment",
        d.segments.map((seg, i) => [i, "Segment " + seg.id + " · " + seg.frames + " frames"]),
        Number(s.publicSegment) || 0,
        "Recorded segment",
      ) +
      extra +
      "</div>"
    );
  }
  function marker(size, title, body) {
    return (
      '<svg viewBox="0 0 ' +
      size +
      '" role="img" aria-label="' +
      e(title) +
      '"><title>' +
      e(title) +
      "</title>" +
      body +
      "</svg>"
    );
  }
  function scene(i, angle) {
    const ref = d.aligned_pocket_ca_nm[i],
      lig = d.aligned_ligand_nm[i],
      yaw = (angle * Math.PI) / 180;
    const positions = ref
      .concat(lig)
      .map(([x, y, z]) => [
        x * Math.cos(yaw) + z * Math.sin(yaw),
        y * 0.94 + (z * Math.cos(yaw) - x * Math.sin(yaw)) * 0.34,
        z * Math.cos(yaw) - x * Math.sin(yaw),
      ]);
    const xx = positions.map((v) => v[0]),
      yy = positions.map((v) => v[1]),
      xmin = Math.min(...xx),
      xmax = Math.max(...xx),
      ymin = Math.min(...yy),
      ymax = Math.max(...yy);
    const scale = Math.min(550 / Math.max(0.1, xmax - xmin), 225 / Math.max(0.1, ymax - ymin));
    const p = positions.map(([x, y, z]) => [
        310 + (x - (xmin + xmax) / 2) * scale,
        147 - (y - (ymin + ymax) / 2) * scale,
        z,
      ]),
      atoms = [];
    function atom(k, tag, color, r) {
      const [x, y, z] = p[k];
      atoms.push([
        z,
        '<circle cx="' +
          x +
          '" cy="' +
          y +
          '" r="' +
          r +
          '" fill="' +
          color +
          '" stroke="#183a41" stroke-width="1.2"><title>' +
          e(tag) +
          "</title></circle>",
      ]);
    }
    let sticks = "";
    for (const [a, b] of d.ligand_bonds) {
      const v = p[a + ref.length],
        w = p[b + ref.length];
      sticks +=
        '<line x1="' +
        v[0] +
        '" y1="' +
        v[1] +
        '" x2="' +
        w[0] +
        '" y2="' +
        w[1] +
        '" stroke="#d2b8a4" stroke-width="3.3" stroke-linecap="round"/>';
    }
    ref.forEach((_, j) => atom(j, rid(d.visual_pocket_indices[j]) + " Cα", "#7abfae", 4.5));
    d.ligand_names.forEach((name, j) =>
      atom(ref.length + j, name, /^N/.test(name) ? "#9bb5fc" : /^O/.test(name) ? "#f27878" : "#f4b683", 4.9),
    );
    return (
      '<figure class="figure"><div class="molecular-field">' +
      marker(
        "620 290",
        "Protein-aligned pocket and ligand in source frame " + i,
        '<g stroke="#284644" stroke-width=".7">' +
          Array.from({ length: 12 }, (_, k) => '<path d="M' + (24 + k * 52) + ' 16V280"/>').join("") +
          "</g>" +
          sticks +
          atoms
            .sort((a, b) => a[0] - b[0])
            .map((x) => x[1])
            .join(""),
      ) +
      "</div><figcaption>" +
      legend([
        ["Pocket Cα", "#7abfae"],
        ["Ligand carbon", "#f4b683"],
        ["Nitrogen", "#9bb5fc"],
        ["Oxygen", "#f27878"],
      ]) +
      "</figcaption></figure>"
    );
  }
  function replay(_, s) {
    const { seg, offset, i } = chosen(s),
      row = d.frames[i],
      count = d.minimum_distances_nm[i].filter((x) => x <= 0.4).length;
    const controls = toolbar(
      s,
      select(
        "publicAngle",
        [
          [0, "Front"],
          [45, "Oblique"],
          [90, "Right"],
          [180, "Back"],
          [270, "Left"],
        ],
        s.publicAngle || 0,
        "Projection",
      ),
    );
    const slider =
      '<label class="frame-control">Source frame ' +
      i +
      " of " +
      (d.frames.length - 1) +
      ' (zero-based) <input type="range" min="0" max="' +
      (seg.frames - 1) +
      '" value="' +
      offset +
      '" data-key="publicFrame" aria-label="Saved frame within segment"></label>';
    const nearest = d.minimum_distances_nm[i]
      .map((dist, j) => [j, dist])
      .sort((a, b) => a[1] - b[1])
      .slice(0, 8);
    return (
      controls +
      '<div class="split">' +
      panel("Recorded coordinates", scene(i, Number(s.publicAngle) || 0) + slider) +
      panel(
        "Frame measurements",
        facts([
          [n(row.named_ligand_rmsd_nm, 4) + " nm", "Ligand RMSD"],
          [n(row.protein_fit_rmsd_nm, 4) + " nm", "Protein fit RMSD"],
          [count, "Residues ≤ 0.40 nm"],
        ]) +
          table(
            ["Nearest residue", "Heavy-atom distance"],
            nearest.map(([j, x]) => [e(rid(j)), n(x, 4) + " nm"]),
          ),
      ) +
      "</div>" +
      panel(
        "Source timeline",
        e(d.clock_note) +
          ' <a href="../examples/public-trajectory/report.html">Open the standalone report</a>.',
      )
    );
  }
  function raster(_, s) {
    const { seg } = chosen(s),
      cut = Number(s.publicCut) || 0.4,
      sel = Number(s.publicResidue) || 0;
    const dist = d.minimum_distances_nm.slice(seg.start, seg.stop),
      counts = d.residues.map((r, j) => dist.reduce((sum, row) => sum + (row[j] <= cut), 0));
    const top = counts
      .map((n, j) => [j, n])
      .sort((a, b) => b[1] - a[1] || a[0] - b[0])
      .slice(0, 18);
    const xstep = 510 / seg.frames,
      marks = [];
    for (let row = 0; row < top.length; row++) {
      const j = top[row][0],
        y = 10 + row * 15;
      marks.push(
        '<text x="83" y="' +
          (y + 10) +
          '" text-anchor="end" fill="#b6ccc2" font-size="10">' +
          e(rid(j)) +
          "</text>",
      );
      for (let i = 0; i < seg.frames; i++)
        marks.push(
          '<rect x="' +
            (90 + i * xstep) +
            '" y="' +
            y +
            '" width="' +
            (xstep - 0.55) +
            '" height="11" fill="' +
            (dist[i][j] <= cut ? "#85d7b6" : "#263e3d") +
            '"><title>' +
            e(rid(j)) +
            " · frame " +
            (seg.start + i) +
            " · " +
            n(dist[i][j], 4) +
            " nm</title></rect>",
        );
    }
    const controls = toolbar(
      s,
      select(
        "publicCut",
        [0.3, 0.35, 0.4, 0.45, 0.5].map((x) => [x, n(x, 2) + " nm"]),
        cut,
        "Contact cutoff",
      ) +
        select(
          "publicResidue",
          d.residues.map((_, i) => [i, rid(i)]),
          sel,
          "Trace a residue",
        ),
    );
    return (
      controls +
      panel(
        "Contact raster",
        marker(
          "620 288",
          "Top eighteen residues by contact-frame count, one column per saved frame",
          marks.join(""),
        ) +
          legend([
            ["Within cutoff", "#85d7b6"],
            ["Outside cutoff", "#263e3d"],
          ]),
      ) +
      '<div class="split">' +
      panel(
        rid(sel),
        facts([
          [counts[sel] + " / " + seg.frames, "Contact frames"],
          [pct(counts[sel] / seg.frames), "Occupancy"],
        ]) +
          trace(
            [
              { label: "Minimum distance", color: tones[0], values: dist.map((row) => row[sel]) },
              { label: "Cutoff", color: tones[1], values: dist.map(() => cut) },
            ],
            "Distance (nm)",
            dist.map((_, i) => String(seg.start + i)),
          ),
      ) +
      panel(
        "Top contact residues",
        table(
          ["Residue", "Frames", "Fraction"],
          top.map(([j, count]) => [e(rid(j)), count + " / " + seg.frames, pct(count / seg.frames)]),
        ),
      ) +
      "</div>"
    );
  }
  function motion(_, s) {
    const { seg } = chosen(s),
      pc = seg.pca.scores,
      xx = pc.map((v) => v[0]),
      yy = pc.map((v) => v[1]),
      minx = Math.min(...xx),
      maxx = Math.max(...xx),
      miny = Math.min(...yy),
      maxy = Math.max(...yy);
    const positions = pc.map(([x, y]) => [
      57 + ((x - minx) * 480) / (maxx - minx || 1),
      236 - ((y - miny) * 200) / (maxy - miny || 1),
    ]);
    const path = positions.map((p) => p.join(",")).join(" "),
      circles = positions
        .map(
          ([x, y], j) =>
            '<circle cx="' +
            x +
            '" cy="' +
            y +
            '" r="4" fill="hsl(' +
            (164 - (126 * j) / (seg.frames - 1)) +
            ' 59% 65%)"><title>Frame ' +
            (seg.start + j) +
            " · PC1 " +
            n(xx[j], 4) +
            " · PC2 " +
            n(yy[j], 4) +
            "</title></circle>",
        )
        .join("");
    const plot = marker(
      "590 275",
      "First two ligand principal component scores by source frame",
      '<polyline points="' +
        path +
        '" fill="none" stroke="#526a64"/>' +
        circles +
        '<g fill="#bfd2ca" font-size="12"><text x="230" y="268">PC1 · ' +
        pct(seg.pca.explained_fraction[0]) +
        '</text><text x="8" y="19">PC2 · ' +
        pct(seg.pca.explained_fraction[1]) +
        "</text></g>",
    );
    const ranked = seg.ca_rmsf_nm
      .map((v, i) => [i, v])
      .sort((a, b) => b[1] - a[1])
      .slice(0, 12);
    return (
      toolbar(s) +
      '<div class="split">' +
      panel(
        "Ligand pose space",
        plot +
          legend([
            ["Earlier frame", "#7adbba"],
            ["Later frame", "#eac077"],
          ]) +
          "<p>Coordinates use the common protein fit. Principal directions are estimated separately in each segment. Their signs and axes can differ between segments.</p>",
      ) +
      panel(
        "Largest Cα fluctuations",
        table(
          ["Residue", "RMSF (nm)"],
          ranked.map(([i, v]) => [e(rid(i)), n(v, 4)]),
        ),
      ) +
      "</div>" +
      panel(
        "Protein fluctuation profile",
        trace(
          [{ label: "Cα RMSF", color: tones[0], values: seg.ca_rmsf_nm }],
          "RMSF (nm)",
          d.residues.map((_, i) => rid(i)),
        ),
      )
    );
  }
  function states(_, s) {
    const { seg } = chosen(s),
      cs = seg.contact_states,
      sw = 510 / seg.frames;
    const bars = cs.assignments
      .map(
        (v, j) =>
          '<rect x="' +
          (45 + j * sw) +
          '" y="28" width="' +
          sw +
          '" height="39" fill="' +
          tones[v] +
          '"><title>Source frame ' +
          (seg.start + j) +
          " · state " +
          (v + 1) +
          "</title></rect>",
      )
      .join("");
    return (
      toolbar(s) +
      panel(
        "Observed contact states",
        facts([
          [seg.frames, "Frames assigned"],
          [cs.representative_offsets.length, "Observed representatives"],
          [n(cs.mean_distance_to_representative, 4), "Mean Jaccard distance"],
        ]) +
          marker("600 90", "State assignments in acquisition order", bars) +
          legend(cs.members.map((_, i) => ["State " + (i + 1), tones[i]])) +
          table(
            ["State", "Member frames", "Share", "Observed representative"],
            cs.representative_offsets.map((v, i) => [
              String(i + 1),
              cs.members[i],
              pct(cs.members[i] / seg.frames),
              action("recorded-frame", "View source frame " + (seg.start + v), v),
            ]),
          ) +
          "<p>" +
          e(cs.method) +
          " The representative button opens a saved conformation from that group.</p>",
      ) +
      panel(
        "Reproduce these measurements",
        "<p>" +
          checks.residue_distances.toLocaleString() +
          ' minimum distances were independently recomputed. The exported tables retain source-frame indices, segment assignments and stored times.</p><div class="files"><a download href="downloads/public-trajectory.zip">Download checked trajectory results (ZIP) ↓</a><a href="../examples/public-trajectory/report.html">Open the standalone trajectory report</a></div>',
      )
    );
  }
  return { replay, raster, motion, states };
})();
