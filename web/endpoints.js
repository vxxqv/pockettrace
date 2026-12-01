"use strict";
globalThis.PocketEndpoints = (() => {
  const {
    escape: e,
    n,
    delta,
    pct,
    res,
    panel,
    facts,
    select,
    action,
    pick,
    badge,
    table,
    viewer,
    trace,
  } = PocketUI;
  const inclusive = (distance, threshold) => distance <= threshold + 8 * Number.EPSILON;
  function classify(r, t) {
    const a = inclusive(r.initial_nm, t),
      b = inclusive(r.final_nm, t);
    return a ? (b ? "retained" : "lost") : b ? "gained" : "absent";
  }
  function counts(rows, t) {
    const c = { gained: 0, lost: 0, retained: 0, absent: 0 };
    for (const r of rows) c[classify(r, t)]++;
    return c;
  }
  const rulerNames = (r) => r.resname + " " + r.resid + " · " + r.name + " #" + r.serial;
  function atomDistances(map, boxes, a, b) {
    if (a === b) throw Error("Choose two different heavy atoms.");
    const rows = [a, b].map((serial) => map.atoms.find((x) => x.serial === serial));
    if (rows.some((x) => !x)) throw Error("Unknown atom serial.");
    const lengths = ["wrapped_initial", "wrapped_final"].map((field, i) =>
      Math.hypot(
        ...rows[0][field].map((x, j) => {
          const dx = x - rows[1][field][j],
            box = boxes[i][j];
          return dx - box * Math.round(dx / box);
        }),
      ),
    );
    return { initial_nm: lengths[0], final_nm: lengths[1], delta_nm: lengths[1] - lengths[0] };
  }
  function bound(s) {
    return (
      '<div class="range"><label for="cutoff">Contact cutoff</label><input id="cutoff" data-key="cutoff" type="range" min=".25" max=".65" step=".005" value="' +
      s.cutoff +
      '"><output>' +
      n(s.cutoff, 3) +
      " nm</output></div>"
    );
  }
  const sourceLink = '<a class="chip" href="../examples/3ptb/report.html">Open endpoint report</a>';
  function focus(model, s) {
    const r = model.residues[s.residue];
    const atom = (side) =>
      e(r[side + "_protein_name"]) +
      " #" +
      r[side + "_protein_serial"] +
      " ↔ " +
      e(r[side + "_ligand_name"]) +
      " #" +
      r[side + "_ligand_serial"];
    return (
      '<aside class="panel"><div class="panel-top"><span class="kicker">Selected residue</span>' +
      badge(classify(r, s.cutoff)) +
      '</div><div class="res-title">' +
      e(res(r)) +
      '</div><p>Nearest heavy-atom distance to benzamidine.</p><div class="metric-pair"><div><small>Initial · nm</small><b>' +
      n(r.initial_nm) +
      "</b></div><div><small>Final · nm</small><b>" +
      n(r.final_nm) +
      '</b></div></div><div class="atom-line"><span>Initial pair</span><strong>' +
      atom("initial") +
      '</strong></div><div class="atom-line"><span>Final pair</span><strong>' +
      atom("final") +
      '</strong></div><div class="atom-line"><span>Change</span><strong>' +
      delta(r.delta_nm, 4) +
      ' nm</strong></div><div class="toolbar">' +
      select(
        "residue",
        model.residues.map((v, i) => [i, res(v)]),
        s.residue,
        "Inspect residue",
      ) +
      '</div><a class="chip" href="#contacts">Browse all distances</a></aside>'
    );
  }
  function structure(d, s) {
    const m = d.replay,
      c = counts(m.residues, s.cutoff),
      changes = m.residues.filter((r) => ["gained", "lost"].includes(classify(r, s.cutoff)));
    return (
      '<div class="layout">' +
      viewer(s) +
      focus(m, s) +
      "</div>" +
      facts([
        [c.gained, "Gained at " + n(s.cutoff, 3) + " nm"],
        [c.lost, "Lost"],
        [c.retained, "Retained"],
        [m.residues.length, "Protein residues examined"],
      ]) +
      '<div class="split">' +
      panel(
        "Gained and lost contacts",
        bound(s) +
          table(
            ["Residue", "Change", "Initial nm", "Final nm", "Δ nm"],
            changes.map((r) => [
              pick(r.index, r),
              badge(classify(r, s.cutoff)),
              n(r.initial_nm, 4),
              n(r.final_nm, 4),
              delta(r.delta_nm, 4),
            ]),
            "Changed endpoint contacts",
          ),
      ) +
      panel(
        "What the deposit contains",
        '<p>These are the starting and final prepared coordinates from the same trypsin–benzamidine calculation. A dashed segment joins the nearest heavy atoms for the selected residue in each state.</p><p>Two structures support a change in endpoint geometry. Persistence and fluctuations require observations between them.</p><div class="buttons">' +
          sourceLink +
          '<a class="chip" href="#series">Explore a five-frame example</a></div>',
      ) +
      "</div>"
    );
  }
  function filtered(d, s) {
    let rows = d.replay.residues.filter(
      (r) =>
        (s.category === "all" || classify(r, s.cutoff) === s.category) &&
        (s.inShell === "all" || r.reference_shell) &&
        (!s.query ||
          [res(r), r.initial_protein_name, r.final_protein_name]
            .join(" ")
            .toLowerCase()
            .includes(s.query.trim().toLowerCase())),
    );
    return rows.sort((a, b) =>
      s.sort === "sequence"
        ? a.index - b.index
        : s.sort === "delta"
          ? Math.abs(b.delta_nm) - Math.abs(a.delta_nm)
          : s.sort === "margin"
            ? Math.min(Math.abs(a.initial_nm - s.cutoff), Math.abs(a.final_nm - s.cutoff)) -
              Math.min(Math.abs(b.initial_nm - s.cutoff), Math.abs(b.final_nm - s.cutoff))
            : a.final_nm - b.final_nm,
    );
  }
  function contacts(d, s) {
    const rows = filtered(d, s),
      pages = Math.max(1, Math.ceil(rows.length / 24));
    s.page = Math.max(0, Math.min(s.page, pages - 1));
    return panel(
      "Residue contact ledger",
      "<p>Filter both states at an inclusive distance threshold. The threshold margin ranks contacts closest to changing class.</p>" +
        bound(s) +
        '<div class="toolbar"><label>Search <input type="search" data-key="query" value="' +
        e(s.query) +
        '" placeholder="SER 195"></label>' +
        select(
          "category",
          ["all", "gained", "lost", "retained", "absent"].map((v) => [v, v]),
          s.category,
          "Class",
        ) +
        select(
          "inShell",
          [
            ["all", "Whole protein"],
            ["shell", "Reference pocket"],
          ],
          s.inShell,
          "Scope",
        ) +
        select(
          "sort",
          [
            ["final", "Final distance"],
            ["delta", "Largest change"],
            ["margin", "Nearest threshold"],
            ["sequence", "Source order"],
          ],
          s.sort,
          "Sort",
        ) +
        action("download-contacts", "Export matching TSV") +
        "</div>" +
        table(
          ["Residue", "Class", "Initial nm", "Final nm", "Δ nm", "Nearest atoms changed"],
          rows
            .slice(s.page * 24, s.page * 24 + 24)
            .map((r) => [
              pick(r.index, r),
              badge(classify(r, s.cutoff)),
              n(r.initial_nm, 5),
              n(r.final_nm, 5),
              delta(r.delta_nm, 5),
              r.partner_changed ? "Yes" : "No",
            ]),
        ) +
        '<div class="toolbar">' +
        action("page", "Previous", -1) +
        "<span>" +
        rows.length +
        " matches · page " +
        (s.page + 1) +
        " of " +
        pages +
        "</span>" +
        action("page", "Next", 1) +
        "</div>",
    );
  }
  function sensitivity(d, s) {
    const m = d.replay,
      rows = m.cutoffs,
      c = counts(m.residues, s.cutoff),
      union = c.gained + c.lost + c.retained;
    const changed = m.residues.filter((r) => classify(r, s.cutoff) !== classify(r, m.registered_cutoff_nm));
    return (
      '<div class="split">' +
      panel(
        "Cutoff sweep",
        "<p>For each threshold, the Jaccard index is the number of retained contacts divided by the number present in either structure.</p>" +
          table(
            ["Cutoff nm", "Gained", "Lost", "Retained", "Jaccard"],
            rows.map((v) => [n(v.cutoff_nm, 2), v.gained, v.lost, v.retained, n(v.jaccard)]),
          ) +
          trace(
            [
              { label: "Initial contacts", color: "#78cbd4", values: rows.map((x) => x.lost + x.retained) },
              { label: "Final contacts", color: "#ffad6f", values: rows.map((x) => x.gained + x.retained) },
            ],
            "Contacts by threshold (nm)",
            rows.map((x) => n(x.cutoff_nm, 2)),
          ),
      ) +
      panel(
        "Threshold comparison",
        bound(s) +
          facts([
            [n(s.cutoff, 3), "Selected · nm"],
            [n(m.registered_cutoff_nm, 3), "Registered · nm"],
            [changed.length, "Changed classes"],
            [union ? n(c.retained / union) : "—", "Selected Jaccard"],
          ]) +
          table(
            ["Residue", "Registered", "Selected"],
            changed.map((r) => [
              pick(r.index, r),
              badge(classify(r, m.registered_cutoff_nm)),
              badge(classify(r, s.cutoff)),
            ]),
          ),
      ) +
      "</div>"
    );
  }
  function alignment(d, s) {
    const m = d.replay,
      fit = m.fits[s.fit];
    const ranked = m.residues.map((r) => [r, fit.ca_displacement_nm[r.index]]).sort((a, b) => b[1] - a[1]);
    return (
      '<div class="split">' +
      panel(
        "Protein fits",
        '<p>The same protein-derived rotation and translation are applied to every ligand atom. Select the reference alignment for the residue displacement profile and molecular viewer.</p><div class="toolbar">' +
          select(
            "fit",
            m.fits.map((v, i) => [i, v.label]),
            s.fit,
            "Fit for profile",
          ) +
          "</div>" +
          table(
            ["Fit selection", "Cα atoms", "Selected RMSD nm", "Ligand RMSD nm", "Centroid shift nm"],
            m.fits.map((v) => [
              e(v.label),
              v.count,
              n(v.fit_ca_rmsd_nm, 4),
              n(v.ligand_named_rmsd_nm, 4),
              n(v.centroid_shift_nm, 4),
            ]),
          ) +
          '<p class="note">The pocket consists of residues within ' +
          n(m.reference_shell_nm, 2) +
          ' nm of the reference ligand.</p><a class="chip" href="#structure">View selected alignment</a>',
      ) +
      panel(
        "Largest Cα displacements",
        table(
          ["Residue", "Cα serial", "Displacement nm"],
          ranked.slice(0, 10).map(([r, v]) => [pick(r.index, r), r.ca_serial, n(v, 4)]),
        ),
      ) +
      '</div><div class="spacer">' +
      panel(
        "Displacement along the deposited chain",
        trace(
          m.fits.map((v, i) => ({
            label: v.label,
            color: i ? "#ffad6f" : "#78cbd4",
            values: v.ca_displacement_nm,
          })),
          "Cα displacement (nm) by residue in deposited order",
          m.residues.map((r) => res(r)),
        ),
      ) +
      "</div>"
    );
  }
  function ligand(d, s) {
    const m = d.replay,
      f = m.fits[s.fit];
    return (
      '<div class="split">' +
      panel(
        "Ligand pose",
        '<div class="toolbar">' +
          select(
            "fit",
            m.fits.map((v, i) => [i, v.label]),
            s.fit,
            "Protein fit",
          ) +
          "</div>" +
          facts([
            [n(f.ligand_named_rmsd_nm, 4), "Named RMSD · nm"],
            [n(f.ligand_equivalent_rmsd_nm, 4), "Symmetry RMSD · nm"],
            [n(f.centroid_shift_nm, 4), "Centroid shift · nm"],
            [m.ligand.length, "Heavy atoms"],
          ]) +
          table(
            ["BEN atom", "Serial", "Motion after fit · nm"],
            m.ligand.map((v) => {
              const p = s.fit === 0 ? v.final : PocketViewer.adjust(v.final, m.fits[0], f);
              return [e(v.name), v.serial, n(Math.hypot(...p.map((a, i) => a - v.initial[i])), 5)];
            }),
          ) +
          '<p class="note">Allowed equivalent atom names follow the registered ligand graph. The minimum RMSD is computed over its typed mappings.</p>',
      ) +
      panel(
        "Internal bond lengths",
        "<p>These distances compare named bonded atoms within BEN. Rigid motions preserve bond lengths.</p>" +
          table(
            ["Bond", "Initial nm", "Final nm", "Δ nm"],
            m.bonds.map((v) => [
              e(v.left + " – " + v.right),
              n(v.initial_nm, 5),
              n(v.final_nm, 5),
              delta(v.delta_nm, 5),
            ]),
          ) +
          '<p class="note">Ligand radius of gyration · ' +
          m.ligand_radius_of_gyration_nm.map((x) => n(x, 5)).join(" → ") +
          " nm (equal heavy-atom weights).</p>",
      ) +
      "</div>"
    );
  }
  function ruler(d, s) {
    const m = d.replay,
      atoms = m.atom_map.atoms,
      opts = atoms.map((a) => [a.serial, rulerNames(a)]);
    let measurement = "";
    try {
      const v = atomDistances(m.atom_map, m.boxes_nm, s.atomA, s.atomB);
      measurement = facts([
        [n(v.initial_nm, 5), "Initial · nm"],
        [n(v.final_nm, 5), "Final · nm"],
        [delta(v.delta_nm, 5), "Final − initial · nm"],
        [2, "Mapped states"],
      ]);
    } catch (err) {
      measurement = '<div class="callout" role="alert">' + e(err.message) + "</div>";
    }
    return panel(
      "Measure a fixed atom pair",
      "<p>Choose any two of the " +
        atoms.length +
        ' mapped heavy atoms. Each measurement uses the wrapped coordinates and the corresponding orthorhombic periodic box.</p><div class="formgrid">' +
        select("atomA", opts, s.atomA, "First atom") +
        select("atomB", opts, s.atomB, "Second atom") +
        "</div>" +
        measurement +
        '<div class="toolbar">' +
        action("atom-preset", "SER 195 OG / BEN C6", "ser") +
        action("atom-preset", "BEN N1 / C1", "bond") +
        '</div><p class="note">The residue contact ledger chooses the nearest atom pair independently in each state. This ruler keeps both atom identities fixed.</p>',
    );
  }
  function network(d, s) {
    const m = d.replay,
      ids = m.residues.filter((r) => r.reference_shell).map((r) => r.index),
      pairs = m.pocket_distances;
    const map = new Map(pairs.map((x) => [x.a + ":" + x.b, x]));
    const key = (a, b) => Math.min(a, b) + ":" + Math.max(a, b);
    const current = map.get(key(s.pairA, s.pairB));
    const max = Math.max(...pairs.map((x) => Math.abs(x.delta_nm)));
    let grid = "";
    for (const a of ids)
      for (const b of ids) {
        const p = map.get(key(a, b));
        if (!p) {
          grid += '<i aria-hidden="true"></i>';
          continue;
        }
        const color = p.delta_nm >= 0 ? "255,174,117" : "110,207,224";
        const title = res(m.residues[a]) + " / " + res(m.residues[b]) + " · " + delta(p.delta_nm, 5) + " nm";
        grid +=
          '<button type="button" tabindex="-1" data-action="pair" data-value="' +
          a +
          "," +
          b +
          '" style="background:rgba(' +
          color +
          "," +
          (0.12 + (0.88 * Math.abs(p.delta_nm)) / max) +
          ')" aria-label="' +
          e(title) +
          '" title="' +
          e(title) +
          '"></button>';
      }
    const opts = ids.map((i) => [i, res(m.residues[i])]);
    return (
      '<div class="split">' +
      panel(
        "Pocket distance map",
        '<p>Every cell compares a pair of Cα atoms in the reference pocket. Orange marks expansion and blue marks contraction. Select cells with the pointer or use the two residue menus.</p><div class="matrix" style="grid-template-columns:repeat(' +
          ids.length +
          ',1fr)">' +
          grid +
          "</div>",
      ) +
      panel(
        "Residue-pair measurement",
        '<div class="formgrid">' +
          select("pairA", opts, s.pairA, "Residue A") +
          select("pairB", opts, s.pairB, "Residue B") +
          "</div>" +
          (current
            ? facts([
                [n(current.initial_nm, 4), "Initial · nm"],
                [n(current.final_nm, 4), "Final · nm"],
                [delta(current.delta_nm, 4), "Δ nm"],
                [pairs.length, "Unique pairs"],
              ])
            : "<p>Choose two different residues.</p>") +
          table(
            ["Largest absolute shifts", "Δ nm"],
            [...pairs]
              .sort((a, b) => Math.abs(b.delta_nm) - Math.abs(a.delta_nm))
              .slice(0, 8)
              .map((p) => [
                '<button class="linkbutton" data-action="pair" data-value="' +
                  p.a +
                  "," +
                  p.b +
                  '">' +
                  e(res(m.residues[p.a]) + " / " + res(m.residues[p.b])) +
                  "</button>",
                delta(p.delta_nm, 4),
              ]),
          ),
      ) +
      "</div>"
    );
  }
  return {
    classify,
    counts,
    filtered,
    atomDistances,
    structure,
    contacts,
    sensitivity,
    alignment,
    ligand,
    ruler,
    network,
  };
})();
