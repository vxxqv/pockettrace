"use strict";
globalThis.PocketDomainContacts = (() => {
  const map = POCKET_CONTACT_MAP;
  const { n, pct, panel, facts, select, table, trace } = PocketUI;
  const groups = ["CORE", "LID", "NMP"];
  const blockSize = 8,
    blocks = Math.ceil(map.domain_labels.length / blockSize);
  const extent = Math.max(...map.pairs.map((p) => Math.abs(p[3] - p[2])));
  const bins = Array.from({ length: blocks }, () =>
    Array.from({ length: blocks }, () => ({ sum: 0, count: 0 })),
  );
  for (const [i, j, first, last] of map.pairs) {
    const box = bins[Math.floor((i - 1) / blockSize)][Math.floor((j - 1) / blockSize)];
    box.sum += last - first;
    box.count++;
  }
  function matrix(highlight) {
    const unit = 8.1,
      left = 45,
      top = 10;
    let cells = "";
    for (let i = 0; i < blocks; i++)
      for (let j = i; j < blocks; j++) {
        const bin = bins[i][j];
        if (!bin.count) continue;
        const mean = bin.sum / bin.count,
          alpha = 0.16 + 0.84 * Math.min(1, Math.abs(mean) / 1.3);
        cells +=
          '<rect x="' +
          (left + j * unit) +
          '" y="' +
          (top + i * unit) +
          '" width="' +
          (unit - 0.45) +
          '" height="' +
          (unit - 0.45) +
          '" fill="' +
          (mean < 0 ? "#79b8ca" : "#e6a16a") +
          '" fill-opacity="' +
          alpha +
          '"><title>Residues ' +
          (i * 8 + 1) +
          "–" +
          Math.min(214, (i + 1) * 8) +
          " and " +
          (j * 8 + 1) +
          "–" +
          Math.min(214, (j + 1) * 8) +
          ": " +
          n(mean, 3) +
          " nm mean change</title></rect>";
      }
    if (highlight)
      cells +=
        '<rect x="' +
        (left + Math.floor((highlight[1] - 1) / 8) * unit) +
        '" y="' +
        (top + Math.floor((highlight[0] - 1) / 8) * unit) +
        '" width="' +
        unit +
        '" height="' +
        unit +
        '" fill="none" stroke="#eaf3dc" stroke-width="1.4"/>';
    for (const residue of [1, 81, 161, 214]) {
      const pos = Math.floor((residue - 1) / 8) * unit + 4;
      cells +=
        '<text x="' +
        (left + pos) +
        '" y="248" text-anchor="middle">' +
        residue +
        '</text><text x="38" y="' +
        (top + pos + 3) +
        '" text-anchor="end">' +
        residue +
        "</text>";
    }
    return (
      '<figure class="figure"><svg viewBox="0 0 302 267" style="max-height:360px" role="img" aria-label="Upper triangular map of pairwise distance changes in eight-residue bins">' +
      cells +
      "</svg><figcaption>Each axis is a residue number. Teal indicates contraction and ochre expansion from frame 0 to frame 97. Colors saturate at 1.3 nm. The outline locates the selected pair.</figcaption></figure>"
    );
  }
  function view(_, state) {
    const a = state.domainMapA || "all",
      b = state.domainMapB || "all",
      by = state.domainSort || "absolute";
    const filtered = map.pairs
      .filter((pair) => {
        const x = map.domain_labels[pair[0] - 1],
          y = map.domain_labels[pair[1] - 1];
        return (
          ((a === "all" || x === a) && (b === "all" || y === b)) ||
          ((a === "all" || y === a) && (b === "all" || x === b))
        );
      })
      .slice()
      .sort((p, q) => {
        const delta = (v) => v[3] - v[2],
          score = (v) =>
            by === "absolute" ? Math.abs(delta(v)) : by === "contract" ? -delta(v) : delta(v);
        return score(q) - score(p) || p[0] - q[0] || p[1] - q[1];
      });
    const selected = filtered.find((p) => p[0] + "," + p[1] === state.domainMapPair) || filtered[0];
    const opts = [["all", "Any domain"], ...groups.map((x) => [x, x])];
    const pick = select(
      "domainMapPair",
      filtered.slice(0, 40).map((p) => [p[0] + "," + p[1], p[0] + " ↔ " + p[1]]),
      selected?.slice(0, 2).join(","),
      "Inspect ranked pair",
    );
    return (
      panel(
        "Cα distance-change map",
        matrix(selected) +
          facts([
            [map.pairs.length.toLocaleString(), "Nonlocal pairs"],
            [n(extent, 3) + " nm", "Largest absolute distance change"],
            [map.independent.pair_frame_distances.toLocaleString(), "Distances checked"],
          ]),
      ) +
      panel(
        "Inspect individual changes",
        '<div class="toolbar">' +
          select("domainMapA", opts, a, "First domain") +
          select("domainMapB", opts, b, "Second domain") +
          select(
            "domainSort",
            [
              ["absolute", "Absolute change"],
              ["expand", "Expansion first"],
              ["contract", "Contraction first"],
            ],
            by,
            "Order",
          ) +
          pick +
          "</div>" +
          (selected
            ? facts([
                [selected[0] + " ↔ " + selected[1], "Residues"],
                [n(selected[2], 5) + " nm", "First frame"],
                [n(selected[3], 5) + " nm", "Last frame"],
              ])
            : "") +
          table(
            ["Residues", "Domains", "First (nm)", "Last (nm)", "Change (nm)"],
            filtered
              .slice(0, 18)
              .map((p) => [
                p[0] + " ↔ " + p[1],
                map.domain_labels[p[0] - 1] + " / " + map.domain_labels[p[1] - 1],
                n(p[2], 4),
                n(p[3], 4),
                n(p[3] - p[2], 4),
              ]),
          ) +
          '<p>Pairs are at least four positions apart in sequence. Each map cell averages actual pair distances within two eight-residue bins. Native TSVs retain full precision.</p><a download href="downloads/domain-contact-map.zip">Download all pair measurements and frame fractions ↓</a>',
      )
    );
  }
  function retention(_, state) {
    const rows = map.frames,
      i = Math.max(0, Math.min(rows.length - 1, Number(state.domainFrame || 0))),
      row = rows[i];
    const series = [
      ["first_fraction", "First-frame contacts", "#b6da88"],
      ["last_fraction", "Last-frame contacts", "#e9a173"],
    ].map(([field, label, color]) => ({ label, color, values: rows.map((r) => r[field]) }));
    return (
      panel(
        "How reference contacts change",
        '<label class="slider">Source frame ' +
          i +
          " of " +
          (rows.length - 1) +
          ' <input aria-label="Reference contact frame" data-key="domainFrame" type="range" min="0" max="97" value="' +
          i +
          '"></label>' +
          facts([
            [row.first_count + " / " + row.first_total, "First-reference contacts retained"],
            [row.last_count + " / " + row.last_total, "Last-reference contacts retained"],
          ]) +
          trace(
            series,
            "Fraction of reference Cα contacts retained",
            rows.map((r) => r.frame),
            i,
          ),
      ) +
      panel(
        "What each fraction counts",
        "<p>Each reference set contains its own nonlocal Cα pairs within 0.80 nm in that reference frame. A pair is retained when its distance is at most 1.20 times its own reference distance. Track each numerator against the corresponding fixed denominator.</p>" +
          table(
            ["Reference", "Frame", "Retained", "Fraction"],
            [
              ["First saved", i, row.first_count, pct(row.first_fraction)],
              ["Last saved", i, row.last_count, pct(row.last_fraction)],
            ],
          ) +
          '<p>The two reference conformations are the first and last saved DIMS frames. Structural reference PDBs are analyzed separately in the reference landscape.</p><a download href="downloads/domain-contact-map.zip">Download full per-frame numerators and denominators ↓</a>',
      )
    );
  }
  return { view, retention };
})();
