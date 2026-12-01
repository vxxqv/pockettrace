"use strict";
globalThis.PocketMeasurements = (() => {
  const { escape: e, n, delta, pct, res, panel, facts, select, table } = PocketUI;

  function angles(data, state) {
    const kind = state.geometryType || "torsion";
    const rows = data.replay.internal_coordinates.filter((r) => r.type === kind);
    const chosen = rows.find((r) => r.atoms.join("-") === state.geometryPath) || rows[0];
    const order = [...rows].sort((a, b) => Math.abs(b.delta_deg ?? 0) - Math.abs(a.delta_deg ?? 0));
    const receipt = data.internal_geometry_checks;
    return (
      '<div class="split">' +
      panel(
        "A bonded path",
        '<div class="formgrid">' +
          select(
            "geometryType",
            [
              ["torsion", "Signed torsions"],
              ["angle", "Bond angles"],
            ],
            kind,
            "Geometry",
          ) +
          select(
            "geometryPath",
            rows.map((r) => [r.atoms.join("-"), r.atoms.join(" — ")]),
            chosen.atoms.join("-"),
            "Atoms in order",
          ) +
          "</div>" +
          facts([
            [n(chosen.initial_deg, 2) + "°", "Initial"],
            [n(chosen.final_deg, 2) + "°", "Final"],
            [delta(chosen.delta_deg, 2) + "°", "Signed change"],
            [chosen.serials.join(" / "), "GRO serials"],
          ]) +
          "<p>Atom order fixes the sign of a torsion. Each difference follows the shorter arc across the ±180° boundary.</p>",
      ) +
      panel(
        "Independent measurement",
        table(
          ["Endpoint", "Bond angles", "Torsions", "Largest error (degrees)"],
          Object.entries(receipt.states).map(([side, measured]) => [
            e(side),
            measured.angle.measured,
            measured.torsion.measured,
            n(Math.max(measured.angle.max_error_degrees, measured.torsion.max_error_degrees), 6),
          ]),
        ) +
          '<p class="note">MDAnalysis reads the source GRO coordinates afresh and uses each deposited periodic box.</p>',
      ) +
      '</div><div class="spacer">' +
      panel(
        "Mapped internal coordinates",
        table(
          ["Atom names", "GRO serials", "Initial °", "Final °", "Δ °"],
          order.map((r) => [
            e(r.atoms.join(" — ")),
            e(r.serials.join(" / ")),
            n(r.initial_deg, 3),
            n(r.final_deg, 3),
            delta(r.delta_deg, 3),
          ]),
        ) +
          '<p class="note">The measurement uses fixed atom names and unwrapped ligand coordinates. Chemically equivalent label choices can describe the same ring differently.</p>',
      ) +
      "</div>"
    );
  }

  function memory(data, state) {
    const sample = data.fixtures[state.variant],
      r = sample.contact_dynamics.residues[state.seriesResidue];
    const lag = r.retention_by_lag;
    return (
      '<div class="toolbar">' +
      select(
        "variant",
        Object.entries(PocketSeries.examples).map(([key, info]) => [key, info[0]]),
        state.variant,
        "Generated example",
      ) +
      select(
        "seriesResidue",
        sample.residues.map((row, i) => [i, res(row)]),
        state.seriesResidue,
        "Residue",
      ) +
      "</div>" +
      '<div class="split">' +
      panel(
        "Contact retention across saved frames",
        table(
          [
            "Lag (ps)",
            "Eligible starts",
            "On at end",
            "On throughout",
            "End fraction",
            "Continuous fraction",
          ],
          lag.map((v) => [
            n(v.lag_ps, 2),
            v.eligible_on_starts,
            v.on_at_lag,
            v.on_throughout,
            pct(v.endpoint_fraction),
            pct(v.continuous_fraction),
          ]),
        ) +
          '<p class="note">An eligible start has an observed contact and a recorded endpoint at that lag. An undefined fraction has zero eligible starts.</p>',
      ) +
      panel(
        "Return after a gap",
        table(
          ["Lag (ps)", "Interrupted then returned", "Observed per eligible start"],
          lag.map((v) => [
            n(v.lag_ps, 2),
            v.on_at_lag - v.on_throughout,
            pct(v.eligible_on_starts ? (v.on_at_lag - v.on_throughout) / v.eligible_on_starts : null),
          ]),
        ) +
          '<p class="note">Saved frames sample contact states at discrete times. Motion between samples is unresolved.</p>',
      ) +
      "</div>"
    );
  }
  function waters(data, state) {
    const view = state.waterState || "initial",
      cutoff = Number(state.waterCutoff || 0.35);
    const source = data.replay.solvent_paths[view],
      checks = data.solvent_checks.states[view];
    const rows = source.paths.filter(
      (r) => Math.max(r.ligand_water_nm, r.water_protein_nm) <= cutoff + 1e-12,
    );
    const ranked = rows
      .slice()
      .sort(
        (a, b) =>
          Math.max(a.ligand_water_nm, a.water_protein_nm) - Math.max(b.ligand_water_nm, b.water_protein_nm),
      );
    return (
      panel(
        "Water-mediated paths",
        '<div class="toolbar">' +
          select(
            "waterState",
            [
              ["initial", "Initial structure"],
              ["final", "Final structure"],
            ],
            view,
            "Structure",
          ) +
          select(
            "waterCutoff",
            [
              [0.3, "0.30 nm"],
              [0.32, "0.32 nm"],
              [0.35, "0.35 nm"],
              [0.375, "0.375 nm"],
              [0.4, "0.40 nm"],
            ],
            cutoff,
            "Maximum on each leg",
          ) +
          "</div>" +
          facts([
            [rows.length, "Qualifying paths"],
            [new Set(rows.map((r) => r.water_serial)).size, "Distinct water oxygens"],
            [new Set(rows.map((r) => r.protein_resid + "/" + r.protein_resname)).size, "Protein residues"],
            [source.water_oxygens.toLocaleString(), "Waters screened"],
          ]) +
          table(
            [
              "Ligand atom",
              "Water residue · O serial",
              "Protein residue",
              "Protein atom",
              "Ligand–O (nm)",
              "O–protein (nm)",
            ],
            ranked.map((r) => [
              e(r.ligand_name) + " #" + r.ligand_serial,
              r.water_resid + " · #" + r.water_serial,
              e(r.protein_resname) + " " + r.protein_resid,
              e(r.protein_name) + " #" + r.protein_serial,
              n(r.ligand_water_nm, 5),
              n(r.water_protein_nm, 5),
            ]),
          ) +
          '<p class="note">Both minimum-image distances must satisfy the threshold. These geometric paths say which atoms share a nearby water in this saved structure. Hydrogen-bond angles and water residence times require different measurements.</p>',
      ) +
      '<div class="spacer">' +
      panel(
        "Independent enumeration",
        facts([
          [checks.paths, "Paths at 0.40 nm"],
          [checks.measured_legs, "Distances remeasured"],
          [checks.max_error_nm.toExponential(2) + " nm", "Largest difference"],
        ]) + "<p>MDAnalysis enumerated the two distance legs from the original coordinates.</p>",
      ) +
      "</div>"
    );
  }
  return { angles, memory, waters };
})();
