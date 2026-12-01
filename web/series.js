"use strict";
globalThis.PocketSeries = (() => {
  const { escape: e, n, delta, pct, res, panel, facts, select, action, table, viewer, trace } = PocketUI;
  const examples = {
    intermittent: ["Intermittent contact", "The ligand moves away from the reference contact and returns."],
    stationary: ["Stationary coordinates", "Repeated coordinates test the zero-motion baseline."],
    rigid: ["Rigid body motion", "The protein and ligand move together before each frame is fitted."],
    boundary: [
      "Across a periodic boundary",
      "A wrapped translation exercises periodic imaging and molecular reconstruction.",
    ],
    outside: ["Outside the cutoff", "The ligand remains beyond the registered contact threshold."],
    threshold: ["Exactly at the cutoff", "A constructed contact tests the inclusive comparison at 0.400 nm."],
  };
  function choose(s) {
    return (
      '<div class="toolbar">' +
      select(
        "variant",
        Object.entries(examples).map(([k, v]) => [k, v[0]]),
        s.variant,
        "Generated example",
      ) +
      '<span class="note">' +
      e(examples[s.variant][1]) +
      "</span></div>"
    );
  }
  const chooser = (f, s) =>
    select(
      "seriesResidue",
      f.residues.map((r, i) => [i, res(r)]),
      s.seriesResidue,
      "Residue to inspect",
    );
  const labels = (f) => f.frames.map((r) => r.time_ps + " ps");
  const path = (f, field, label, color) => ({ values: f.frames.map((x) => x[field]), label, color });
  const capture = (f, i, j) => f.frame_contacts.active_zero_based_indexes[j].includes(i);
  function series(d, s) {
    const f = d.fixtures[s.variant],
      i = s.frame,
      r = f.frames[i];
    const contact = f.frame_contacts.active_zero_based_indexes[i].map((k) => res(f.residues[k]));
    return (
      choose(s) +
      '<div class="layout">' +
      viewer(s, true) +
      panel(
        "Saved frame " + (i + 1) + " of " + f.frames.length,
        '<div class="range"><label for="frame">Frame</label><input data-key="frame" id="frame" type="range" min="0" max="' +
          (f.frames.length - 1) +
          '" step="1" value="' +
          i +
          '"><output>' +
          n(r.time_ps, 1) +
          ' ps</output></div><div class="toolbar">' +
          action("step", "Previous frame", -1) +
          action("step", "Next frame", 1) +
          "</div>" +
          facts([
            [n(r.ligand_named_rmsd_nm, 4), "Named ligand RMSD · nm"],
            [n(r.ca_rmsd_nm, 4), "Cα RMSD · nm"],
            [r.contacts, "Contacting residues"],
            [n(r.ligand_centroid_displacement_nm, 4), "Centroid shift · nm"],
          ]) +
          "<p><b>Contacts at this frame</b><br>" +
          e(contact.length ? contact.join(" · ") : "No contacts at this frame.") +
          '</p><p class="note">Each position is read from this generated frame at its measured timestamp.</p>',
      ) +
      '</div><div class="spacer">' +
      panel(
        "Pose over saved time",
        trace(
          [
            path(f, "ligand_named_rmsd_nm", "Named BEN RMSD", "#ffad6f"),
            path(f, "ca_rmsd_nm", "Cα RMSD", "#78cbd4"),
          ],
          "RMSD (nm) over saved time",
          labels(f),
          i,
        ),
      ) +
      "</div>"
    );
  }
  function persistence(d, s) {
    const f = d.fixtures[s.variant],
      r = f.residues[s.seriesResidue],
      c = f.contact_dynamics.residues[s.seriesResidue];
    const sample = f.frames.map((v, j) => [
      v.time_ps,
      capture(f, s.seriesResidue, j) ? "Contact" : "Outside",
    ]);
    return (
      choose(s) +
      '<div class="split">' +
      panel(
        "Contact intervals",
        '<div class="toolbar">' +
          chooser(f, s) +
          "</div>" +
          facts([
            [pct(r.occupancy), "Observed occupancy"],
            [r.contact_frames + "/" + r.valid_frames, "Frames in contact"],
            [r.contact_entries, "Observed entries"],
            [r.contact_exits, "Observed exits"],
          ]) +
          table(
            ["First ps", "Last ps", "Frames", "Observed span ps", "At sampling boundary"],
            c.contact_windows.map((w) => [
              n(w.from_ps, 1),
              n(w.to_ps, 1),
              w.observations,
              n(w.observed_span_ps, 1),
              [w.starts_at_window_edge ? "Start" : "", w.ends_at_window_edge ? "End" : ""]
                .filter(Boolean)
                .join(" + ") || "No",
            ]),
          ) +
          '<p class="note">A boundary interval may extend beyond the sampled window. Its listed span is the time between its first and last saved contact.</p>',
      ) +
      panel(
        "Transition counts",
        table(
          ["From / to", "Outside", "Contact"],
          [
            ["Outside", ...c.transitions[0]],
            ["Contact", ...c.transitions[1]],
          ],
        ) +
          facts([
            [pct(c.first_half_occupancy), "First part"],
            [pct(c.second_half_occupancy), "Second part"],
            [pct(c.switch_fraction), "Adjacent states differ"],
            [r.longest_sampled_run_frames, "Longest run · frames"],
          ]) +
          table(["Time ps", "State for " + res(r)], sample),
      ) +
      "</div>"
    );
  }
  function fluctuation(d, s) {
    const f = d.fixtures[s.variant],
      q = f.contact_dynamics.pose_quantiles_nm;
    return (
      choose(s) +
      '<div class="split">' +
      panel(
        "Residue fluctuations",
        "<p>Cα RMSF is measured around the coordinate mean after fitting each valid frame to a common protein reference. Both the fit group and analysis group are recorded in the case receipt.</p>" +
          table(
            ["Residue", "Valid frames", "Cα RMSF nm", "Occupancy"],
            f.residues.map((r) => [e(res(r)), r.valid_frames, n(r.ca_rmsf_nm, 6), pct(r.occupancy)]),
          ),
      ) +
      panel(
        "Ligand pose distribution",
        table(
          ["Quantile", "Named RMSD nm"],
          Object.entries(q)
            .sort((a, b) => Number(a[0]) - Number(b[0]))
            .map(([p, v]) => [pct(+p), n(v, 6)]),
        ) +
          trace(
            [
              path(f, "ligand_named_rmsd_nm", "Named RMSD", "#ffad6f"),
              path(f, "ligand_equivalent_rmsd_nm", "Symmetry RMSD", "#78cbd4"),
              path(f, "ligand_centroid_displacement_nm", "Centroid shift", "#dceba4"),
            ],
            "Ligand displacement (nm)",
            labels(f),
          ),
      ) +
      "</div>"
    );
  }
  function cooccurrence(d, s) {
    const f = d.fixtures[s.variant],
      pairs = [];
    for (let a = 0; a < f.residues.length; a++)
      for (let b = a + 1; b < f.residues.length; b++) {
        let both = 0,
          either = 0;
        for (let j = 0; j < f.frames.length; j++) {
          const x = capture(f, a, j),
            y = capture(f, b, j);
          if (x || y) either++;
          if (x && y) both++;
        }
        pairs.push([res(f.residues[a]), res(f.residues[b]), both, either, either ? n(both / either) : "—"]);
      }
    return (
      choose(s) +
      panel(
        "Contact co-occurrence",
        "<p>For each residue pair, count frames where both residues contact BEN and frames where either does. The ratio is undefined when neither residue ever contacts BEN.</p>" +
          table(["Residue A", "Residue B", "Both · frames", "Either · frames", "Jaccard"], pairs) +
          '<p class="note">Shared contacts describe these saved configurations. They do not establish a residue–residue interaction.</p>',
      )
    );
  }
  function frameWindow(f, s) {
    const start = s.windowStart,
      stop = s.windowStop,
      stride = s.windowStride;
    if (start >= stop) throw Error("The exclusive stop must be greater than the starting frame.");
    const indexes = [];
    for (let i = start; i < stop; i += stride) indexes.push(i);
    if (indexes.length < 3) throw Error("Select at least three distinct saved frames to report occupancy.");
    const rows = f.residues.map((r, k) => {
      const positions = indexes.map((i) => f.frame_coordinates.frame_map[i].ca[k]),
        mean = [0, 1, 2].map((dim) => positions.reduce((v, p) => v + p[dim], 0) / positions.length);
      const variance =
        positions.reduce((v, p) => v + p.reduce((a, x, dim) => a + (x - mean[dim]) ** 2, 0), 0) /
        positions.length;
      const hits = indexes.filter((i) => capture(f, k, i)).length;
      return {
        residue: res(r),
        frames: indexes.length,
        hits,
        occupancy: hits / indexes.length,
        rmsf: Math.sqrt(variance),
      };
    });
    return { indexes, rows };
  }
  function windows(d, s) {
    const f = d.fixtures[s.variant],
      opts = f.frames.map((_, i) => [i, i]);
    let body;
    try {
      const a = frameWindow(f, s);
      body =
        '<p class="note">Saved times · ' +
        a.indexes.map((i) => f.frames[i].time_ps + " ps").join(", ") +
        "</p>" +
        table(
          ["Residue", "Frames", "Contacts", "Occupancy", "Cα RMSF nm"],
          a.rows.map((v) => [e(v.residue), v.frames, v.hits, pct(v.occupancy), n(v.rmsf, 6)]),
        );
    } catch (err) {
      body = '<div class="callout" role="status">' + e(err.message) + "</div>";
    }
    return (
      choose(s) +
      panel(
        "Frame window laboratory",
        '<p>Choose a zero-based start, exclusive stop and stride. Occupancy uses the original per-frame contact states. The browser estimates RMSF from registered coordinates stored to 0.000001 nm.</p><div class="formgrid">' +
          select("windowStart", opts, s.windowStart, "Start frame") +
          select(
            "windowStop",
            f.frames.map((_, i) => [i + 1, i + 1]),
            s.windowStop,
            "Stop, exclusive",
          ) +
          select(
            "windowStride",
            [
              [1, 1],
              [2, 2],
              [3, 3],
            ],
            s.windowStride,
            "Stride",
          ) +
          "</div>" +
          body +
          '<p class="note">PocketTrace requires at least three selected frames for these descriptive statistics. Use the CLI on original coordinates for full precision.</p>',
      )
    );
  }
  function replicas(d, s) {
    const p = d.replica,
      r = p.residues[s.replicaResidue];
    const series = p.replicas.map((v, i) => ({
      label: v.replica_id,
      color: ["#ffad6f", "#78cbd4", "#dceba4"][i],
      values: v.ligand_rmsd_nm,
    }));
    return (
      facts([
        [p.replicas.length, "Generated replicates"],
        [p.replicas[0].frames, "Frames per replicate"],
        [n(p.compatibility.cutoff_nm, 2), "Cutoff · nm"],
        [p.compatibility.residue_order.length, "Mapped residues"],
      ]) +
      '<div class="split">' +
      panel(
        "Replica-specific measurements",
        '<div class="toolbar">' +
          select(
            "replicaResidue",
            p.residues.map((v, i) => [i, res(v)]),
            s.replicaResidue,
            "Residue",
          ) +
          "</div>" +
          table(
            ["Replica", "Occupancy", "Cα RMSF nm"],
            r.replicas.map((v) => [e(v.replica_id), pct(v.occupancy), n(v.rmsf_nm, 6)]),
          ) +
          "<p>Equal-weight mean for " +
          e(res(r)) +
          " is <b>" +
          pct(r.mean_occupancy) +
          "</b>. The observed range spans " +
          pct(r.min_occupancy) +
          " to " +
          pct(r.max_occupancy) +
          ".</p>",
      ) +
      panel(
        "Matched time windows",
        trace(
          series,
          "Named ligand RMSD (nm) by saved time",
          p.replicas[0].time_ps.map((t) => t + " ps"),
        ) +
          '<p class="note">Three separately seeded fixture series share topology, selections, cutoff and sampling grid. The range describes these three examples.</p>',
      ) +
      "</div>"
    );
  }
  return { examples, series, persistence, fluctuation, cooccurrence, frameWindow, windows, replicas };
})();
