"use strict";
globalThis.PocketPolar = (() => {
  const { escape: e, n, table, panel, select, badge, facts, res } = PocketUI;
  function view(d, s) {
    const model = d.replay,
      hb = model.atom_map.hydrogen_bonds,
      dist = s.polarDistance ?? hb.distance_max_nm,
      angle = s.polarAngle ?? hb.dha_angle_strictly_above_degrees,
      show = s.polarShow || "active";
    const status = (r, side) =>
      r[side + "_da_nm"] <= Number(dist) + 8 * Number.EPSILON && r[side + "_dha_deg"] > Number(angle);
    const rows = hb.triples.map((r) => {
      const a = status(r, "initial"),
        b = status(r, "final");
      return { r, group: a ? (b ? "retained" : "lost") : b ? "gained" : "absent" };
    });
    const totals = (group) => rows.filter((v) => v.group === group).length;
    return (
      facts([
        [hb.donor_hydrogens, "TPR-bonded BEN hydrogens"],
        [hb.typed_acceptors, "Typed protein oxygens"],
        [totals("retained") + totals("lost"), "Initially qualify"],
        [totals("retained") + totals("gained"), "Finally qualify"],
      ]) +
      panel(
        "Directional contact geometry",
        '<p>Test the distance from a BEN nitrogen to the protein oxygen and the angle at its covalently attached hydrogen. Each row keeps all three atom identities fixed across states.</p><div class="toolbar">' +
          select(
            "polarDistance",
            [
              [0.28, "0.28 nm"],
              [0.3, "0.30 nm · registered"],
              [0.32, "0.32 nm"],
              [0.35, "0.35 nm"],
              [0.4, "0.40 nm"],
            ],
            dist,
            "Maximum D–A distance",
          ) +
          select(
            "polarAngle",
            [
              [120, "120°"],
              [135, "135°"],
              [150, "150° · registered"],
              [165, "165°"],
            ],
            angle,
            "D–H–A angle above",
          ) +
          select(
            "polarShow",
            [
              ["active", "Qualifies in either state"],
              ["all", "All nearby triples"],
            ],
            show,
            "Rows",
          ) +
          "</div>" +
          table(
            [
              "Protein acceptor",
              "BEN donor / H",
              "Class",
              "Initial nm",
              "Initial angle",
              "Final nm",
              "Final angle",
            ],
            rows
              .filter((v) => show === "all" || v.group !== "absent")
              .map(({ r, group }) => [
                e(res(model.residues[r.residue_index]) + " " + r.acceptor + " #" + r.acceptor_serial),
                e(r.donor + " #" + r.donor_serial + " / " + r.hydrogen + " #" + r.hydrogen_serial),
                badge(group),
                n(r.initial_da_nm, 5),
                n(r.initial_dha_deg, 2) + "°",
                n(r.final_da_nm, 5),
                n(r.final_dha_deg, 2) + "°",
              ]),
          ) +
          '<p class="note">All ' +
          hb.tested_triples +
          " typed triples were considered. The browser includes those within 0.40 nm in either state. Backbone carbonyls, unprotonated Asp/Glu carboxylates and Asn/Gln carbonyls are eligible acceptors. Water-mediated geometry and alternative donor classes are outside this selection.</p>",
      ) +
      '<div class="spacer">' +
      panel(
        "Independent endpoint check",
        table(
          ["State", "Matching triples", "Max distance error nm", "Max angle error °"],
          d.directional_checks.states.map((x) => [
            e(x.state),
            x.triples_identical,
            x.max_da_error_nm.toExponential(3),
            x.max_dha_error_deg.toExponential(3),
          ]),
        ) +
          '<p class="note">MDAnalysis HydrogenBondAnalysis used the same registered cutoffs (0.30 nm, angle above 150°) on each original structure.</p>',
      ) +
      "</div>"
    );
  }
  return { view };
})();
