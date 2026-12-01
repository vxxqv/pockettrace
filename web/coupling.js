"use strict";
globalThis.PocketCoupling = (() => {
  const d = POCKET_PUBLIC.series,
    { select, panel, table, facts, trace, n, pct, escape: e } = PocketUI;
  const label = (i) => d.residues[i].name + " " + d.residues[i].resid + " · " + d.residues[i].chain;
  function association(x, y, lag) {
    if (x.length !== y.length || !Number.isInteger(lag) || lag < 0 || lag >= x.length)
      throw Error("Lag must leave overlapping frame pairs.");
    const counts = [0, 0, 0, 0],
      total = x.length - lag;
    for (let i = 0; i < total; i++) counts[2 * Number(x[i]) + Number(y[i + lag])]++;
    const [offOff, offOn, onOff, onOn] = counts,
      nx = onOff + onOn,
      ny = offOn + onOn,
      denom = Math.sqrt(nx * (total - nx) * ny * (total - ny)),
      union = offOn + onOff + onOn;
    return {
      counts,
      total,
      jaccard: union ? onOn / union : null,
      phi: denom ? (onOn * offOff - onOff * onOff) / denom : null,
      givenOn: nx ? onOn / nx : null,
      givenOff: total > nx ? offOn / (total - nx) : null,
    };
  }
  function view(_, s) {
    const j = Number(s.publicSegment) || 0,
      seg = d.segments[j],
      cut = Number(s.publicCut) || 0.4,
      lag = Number(s.couplingLag) || 0;
    const rank = seg.occupancy_fraction
      .map((x, i) => [Math.abs(0.5 - x), i])
      .sort((a, b) => a[0] - b[0] || a[1] - b[1]);
    const a = s.coupleA == null ? rank[0][1] : Number(s.coupleA),
      b = s.coupleB == null ? rank[1][1] : Number(s.coupleB);
    const ids = d.residues.map((_, i) => [i, label(i)]),
      values = d.minimum_distances_nm.slice(seg.start, seg.stop),
      left = values.map((row) => row[a] <= cut),
      right = values.map((row) => row[b] <= cut),
      r = association(left, right, lag);
    const labelPct = (x) => (x === null ? "Undefined" : pct(x)),
      rows = [
        ["Outside", r.counts[0], r.counts[1], labelPct(r.givenOff)],
        ["Inside", r.counts[2], r.counts[3], labelPct(r.givenOn)],
      ];
    return (
      '<div class="toolbar">' +
      select(
        "publicSegment",
        d.segments.map((x, i) => [i, "Segment " + x.id]),
        j,
        "Recorded segment",
      ) +
      select("coupleA", ids, a, "First residue") +
      select("coupleB", ids, b, "Second residue") +
      select(
        "couplingLag",
        [0, 1, 2, 4, 8, 16].map((x) => [x, x]),
        lag,
        "Lag in saved frames",
      ) +
      select(
        "publicCut",
        [0.3, 0.35, 0.4, 0.45, 0.5].map((x) => [x, n(x, 2) + " nm"]),
        cut,
        "Contact cutoff",
      ) +
      "</div>" +
      panel(
        "Contact coupling",
        facts([
          [r.total, "Matched frame pairs"],
          [r.counts[3], "Both in contact"],
          [r.jaccard == null ? "Undefined" : n(r.jaccard, 4), "Jaccard overlap"],
          [r.phi == null ? "Undefined" : n(r.phi, 4), "Phi coefficient"],
        ]) +
          table(
            [
              "First at frame i",
              "Second outside at i + lag",
              "Second inside at i + lag",
              "Second inside fraction",
            ],
            rows,
          ) +
          "<p>Each count compares saved frame i against frame i + lag in the same segment. A constant contact state leaves the corresponding correlation or conditional probability undefined.</p>",
      ) +
      panel(
        "Original distances",
        trace(
          [
            { label: label(a), color: "#9cdcc4", values: values.map((row) => row[a]) },
            { label: label(b), color: "#f7aa7c", values: values.map((row) => row[b]) },
          ],
          "Distance (nm)",
          values.map((_, i) => String(seg.start + i)),
        ) +
          "<p>The traces show both original distances at their own source frames. Coupling describes the chosen cutoff and lag; it does not estimate binding kinetics.</p>",
      )
    );
  }
  return { view, association };
})();
