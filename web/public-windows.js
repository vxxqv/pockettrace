"use strict";
globalThis.PocketWindows = (() => {
  const d = POCKET_PUBLIC.series,
    { select, panel, facts, table, n, pct, escape: e, trace } = PocketUI;
  function summarize(start, stop, stride, cut, blockSize, residue) {
    if (
      ![start, stop, stride, blockSize, residue].every(Number.isInteger) ||
      stride < 1 ||
      blockSize < 1 ||
      start < 0 ||
      stop > d.frames.length ||
      start >= stop ||
      !Number.isFinite(cut) ||
      cut <= 0 ||
      residue < 0 ||
      residue >= d.residues.length
    )
      throw Error("Choose a valid range, stride, cutoff, block size and residue.");
    if (!d.segments.some((s) => start >= s.start && stop <= s.stop))
      throw Error("A window must belong to one continuous recorded segment.");
    const indices = [];
    for (let i = start; i < stop; i += stride) indices.push(i);
    if (indices.length < 3) throw Error("Choose a range with at least three retained frames.");
    const blocks = [];
    for (let k = 0; k < indices.length; k += blockSize) {
      const rows = indices.slice(k, k + blockSize),
        counts = rows.filter((i) => d.minimum_distances_nm[i][residue] <= cut).length;
      const lig = rows.map((i) => d.frames[i].named_ligand_rmsd_nm),
        dist = rows.map((i) => d.minimum_distances_nm[i][residue]);
      blocks.push({
        first: rows[0],
        last: rows.at(-1),
        n: rows.length,
        count: counts,
        occupancy: counts / rows.length,
        meanLigand: lig.reduce((a, b) => a + b) / rows.length,
        minimum: Math.min(...dist),
      });
    }
    return { indices, blocks };
  }
  function view(_, s) {
    const j = Number(s.publicSegment) || 0,
      seg = d.segments[j],
      choice = s.publicWindow || "all",
      mid = seg.start + Math.floor(seg.frames / 2),
      start = choice === "last" ? mid : seg.start,
      stop = choice === "first" ? mid : seg.stop,
      stride = Number(s.sampleStride) || 1,
      block = Number(s.blockWidth) || 12,
      cut = Number(s.publicCut) || 0.4,
      sel = Number(s.publicResidue) || 0;
    const r = d.residues[sel],
      label = r.name + " " + r.resid + ", chain " + r.chain,
      { indices, blocks } = summarize(start, stop, stride, cut, block, sel);
    const count = blocks.reduce((z, b) => z + b.count, 0);
    const opts = (v) => v.map((x) => [x, x]);
    const controls =
      '<div class="toolbar">' +
      select(
        "publicSegment",
        d.segments.map((x, i) => [i, "Segment " + x.id]),
        j,
        "Recorded segment",
      ) +
      select(
        "publicWindow",
        [
          ["all", "Whole segment"],
          ["first", "First half"],
          ["last", "Second half"],
        ],
        choice,
        "Window",
      ) +
      select("sampleStride", opts([1, 2, 4, 8]), stride, "Frame stride") +
      select("blockWidth", opts([4, 8, 12, 20]), block, "Frames per block") +
      select(
        "publicCut",
        [0.3, 0.35, 0.4, 0.45, 0.5].map((x) => [x, n(x, 2) + " nm"]),
        cut,
        "Contact cutoff",
      ) +
      select(
        "publicResidue",
        d.residues.map((v, i) => [i, v.name + " " + v.resid + " · " + v.chain]),
        sel,
        "Residue",
      ) +
      "</div>";
    const tsv =
      [
        ["source_frame", "segment", "residue", "cutoff_nm", "distance_nm", "contact", "ligand_rmsd_nm"],
        ...indices.map((i) => [
          i,
          seg.id,
          label,
          cut,
          d.minimum_distances_nm[i][sel],
          Number(d.minimum_distances_nm[i][sel] <= cut),
          d.frames[i].named_ligand_rmsd_nm,
        ]),
      ]
        .map((row) => row.join("\t"))
        .join("\n") + "\n";
    return (
      controls +
      panel(
        "Recorded window",
        facts([
          [indices[0] + "–" + indices.at(-1), "Source frames sampled"],
          [count + " / " + indices.length, label + " contact frames"],
          [pct(count / indices.length), "Window occupancy"],
        ]) +
          trace(
            [
              {
                label: "Minimum distance",
                color: "#9cdcc4",
                values: indices.map((i) => d.minimum_distances_nm[i][sel]),
              },
              { label: "Selected cutoff", color: "#f4a678", values: indices.map(() => cut) },
            ],
            "Minimum distance (nm)",
            indices.map(String),
          ) +
          '<a download="recorded-window.tsv" href="data:text/tab-separated-values;charset=utf-8,' +
          encodeURIComponent(tsv) +
          '">Download retained frame measurements</a>',
      ) +
      panel(
        "Successive blocks",
        table(
          [
            "First frame",
            "Last frame",
            "Contact frames",
            "Fraction",
            "Closest (nm)",
            "Mean ligand RMSD (nm)",
          ],
          blocks.map((b) => [
            b.first,
            b.last,
            b.count + " / " + b.n,
            pct(b.occupancy),
            n(b.minimum, 4),
            n(b.meanLigand, 4),
          ]),
        ) +
          "<p>Blocks follow acquisition order. The final block uses its actual frame count. These descriptive fractions show sensitivity to the sampled window and stride. Correlated frames within a segment do not provide independent replicate uncertainty.</p>",
      )
    );
  }
  return { view, summarize };
})();
