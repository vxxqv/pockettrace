"use strict";
globalThis.PocketDomains = (() => {
  const { data, source } = POCKET_DOMAINS;
  const { facts, panel, table, trace, n } = PocketUI;
  const values = data.frames,
    labels = values.map((r) => r.frame);
  const refs = [
    ["closed_reference_nm", "Closed reference", "#e4ae79"],
    ["open_reference_nm", "Open reference", "#9bcdd0"],
  ];
  const domains = [
    ["core_nm", "CORE", "#b6da88"],
    ["lid_nm", "LID", "#efa56c"],
    ["nmp_nm", "NMP", "#8bbbd3"],
  ];
  const lines = (defs) =>
    defs.map(([key, label, color]) => ({ label, color, values: values.map((r) => r[key]) }));
  function slider(i) {
    return (
      '<label class="slider">Source frame ' +
      i +
      " of " +
      (values.length - 1) +
      ' <input aria-label="Enzyme transition frame" type="range" min="0" max="' +
      (values.length - 1) +
      '" value="' +
      i +
      '" data-key="domainFrame"></label>'
    );
  }
  function triangle(r) {
    const angle = (r.opening_deg * Math.PI) / 180,
      k = 65,
      x = 110,
      y = 208;
    const pts = [
      [x, y],
      [x + k * r.core_lid_nm, y],
      [x + k * r.core_nmp_nm * Math.cos(angle), y - k * r.core_nmp_nm * Math.sin(angle)],
    ];
    const shape = pts.map((p) => p.join(",")).join(" ");
    let nodes = "";
    for (const [i, name] of ["CORE", "LID", "NMP"].entries()) {
      const [px, py] = pts[i];
      nodes +=
        '<circle cx="' +
        px +
        '" cy="' +
        py +
        '" r="6" fill="' +
        domains[i][2] +
        '"/><text x="' +
        px +
        '" y="' +
        (py + (i === 2 ? -13 : 24)) +
        '" text-anchor="middle" fill="' +
        domains[i][2] +
        '" font-size="14">' +
        name +
        "</text>";
    }
    return (
      '<figure class="figure"><svg viewBox="0 0 440 251" role="img" aria-label="Three domain centroids with measured side lengths">' +
      '<polygon points="' +
      shape +
      '" fill="#79afa1" fill-opacity=".13" stroke="#88aaa2" stroke-width="2"/>' +
      nodes +
      "</svg><figcaption>Equal-weight Cα centroids. The drawing uses the measured side lengths at a fixed scale across all frames.</figcaption></figure>"
    );
  }
  function selected(state) {
    return Math.max(0, Math.min(values.length - 1, Number(state.domainFrame || 0)));
  }
  function view(_, state) {
    const i = selected(state),
      r = values[i];
    return (
      '<div class="split">' +
      panel(
        "Domain opening",
        slider(i) +
          facts([
            [n(r.opening_deg, 2) + "°", "LID–CORE–NMP angle"],
            [n(r.lid_nmp_nm, 3) + " nm", "LID–NMP separation"],
            [values.length, "Saved frames"],
          ]) +
          triangle(r),
      ) +
      panel(
        "Displacement after a shared backbone fit",
        trace(lines(domains), "Domain backbone RMSD (nm) against frame zero", labels, i) +
          table(
            ["Domain", "Cα sites", "Backbone RMSD (nm)"],
            domains.map(([key, name]) => [name, data.domain_ca_counts[name], n(r[key], 5)]),
          ),
      ) +
      "</div>" +
      panel(
        "Atom mapping and verification",
        "<p>The PSF topology, DCD and both reference structures share 3,341 atom identities. The 855-atom backbone fit is applied to all three domains. Independent QCP reproduced " +
          data.verification.rmsd_values +
          " RMSDs across the path.</p>" +
          '<p>DIMS is a biased conformational transition. Populations and rates require an independently sampled ensemble.</p><a download href="downloads/domain-motion.zip">Download frame measurements, hashes and standalone report ↓</a>',
      )
    );
  }
  function landscape(_, state) {
    const i = selected(state),
      r = values[i],
      max = Math.max(...values.flatMap((f) => [f.closed_reference_nm, f.open_reference_nm])) * 1.07;
    const x = (v) => 56 + (350 * v) / max,
      y = (v) => 237 - (193 * v) / max;
    let marks =
      '<line x1="' +
      x(0) +
      '" y1="' +
      y(0) +
      '" x2="' +
      x(max) +
      '" y2="' +
      y(max) +
      '" stroke="#72888a" stroke-dasharray="4 4"/>';
    marks +=
      '<polyline points="' +
      values.map((f) => [x(f.closed_reference_nm), y(f.open_reference_nm)].join(",")).join(" ") +
      '" fill="none" stroke="#86bfb8" stroke-width="2"/>';
    marks += values
      .map(
        (f, j) =>
          '<circle cx="' +
          x(f.closed_reference_nm) +
          '" cy="' +
          y(f.open_reference_nm) +
          '" r="' +
          (j === i ? 6 : 1.7) +
          '" fill="' +
          (j === i ? "#f0b37c" : "#93cebc") +
          '"><title>Frame ' +
          j +
          "</title></circle>",
      )
      .join("");
    const graph =
      '<figure class="figure"><svg viewBox="0 0 440 290" role="img" aria-label="Each recorded frame plotted by backbone RMSD to the closed and open structures">' +
      '<path d="M56 43V237H407" fill="none" stroke="#687e80"/>' +
      marks +
      '<g fill="#b7c7c6" font-size="12"><text x="44" y="254">0</text><text x="384" y="254">' +
      n(max, 2) +
      '</text><text x="13" y="49">' +
      n(max, 2) +
      '</text><text x="141" y="277">RMSD to closed structure (nm)</text><text x="54" y="24">RMSD to open structure (nm)</text></g></svg><figcaption>The diagonal marks equal RMSD to the two supplied references. Each dot is an observed frame.</figcaption></figure>';
    return (
      '<div class="split">' + panel(
        "Reference-distance path",
        slider(i) +
          facts([
            [n(r.closed_reference_nm, 4) + " nm", "To closed structure"],
            [n(r.open_reference_nm, 4) + " nm", "To open structure"],
          ]) +
          graph,
      ) +
      panel(
        "Both reference fits across the transition",
        trace(lines(refs), "Reference backbone RMSD in nm", labels, i) +
          '<p>Each reference receives its own least-squares fit of the same mapped backbone. Movement in this plane describes structural resemblance along this sampled path.</p><a href="../examples/adk/report.html">Read the standalone report</a>',
      ) + "</div>"
    );
  }
  return { view, landscape };
})();
