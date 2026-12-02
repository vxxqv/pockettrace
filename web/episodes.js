"use strict";

globalThis.PocketEpisodes = (() => {
  const data = POCKET_PUBLIC.series;
  const { select, panel, facts, table, n } = PocketUI;

  function episodes(distances, segment, residue, cutoff) {
    const result = [];
    let start = null;
    for (let index = segment.start; index <= segment.stop; index++) {
      const inside = index < segment.stop && distances[index][residue] <= cutoff;
      if (inside && start === null) start = index;
      if (!inside && start !== null) {
        const last = index - 1;
        result.push({ start, last, frames: index - start, left: start === segment.start, right: index === segment.stop });
        start = null;
      }
    }
    return result;
  }

  function view(_, state) {
    const segIndex = Number(state.publicSegment) || 0;
    const segment = data.segments[segIndex];
    const cutoff = Number(state.publicCut) || 0.4;
    const typical = segment.occupancy_fraction
      .map((fraction, id) => [Math.abs(fraction - 0.5), id])
      .sort((a, b) => a[0] - b[0] || a[1] - b[1])[0][1];
    const rid = state.episodeResidue == null ? typical : Number(state.episodeResidue);
    const names = data.residues.map((r, id) => [id, r.chain + " · " + r.name + " " + r.resid]);
    const runs = episodes(data.minimum_distances_nm, segment, rid, cutoff);
    const on = runs.reduce((total, r) => total + r.frames, 0);
    const header = ["Segment", "Chain", "Residue", "Residue number", "Cutoff (nm)", "First source frame", "Last source frame", "Saved frames", "Left censored", "Right censored"];
    const residue = data.residues[rid];
    const tsv = [header, ...runs.map((r) => [segment.id, residue.chain, residue.name, residue.resid, cutoff, r.start, r.last, r.frames, r.left, r.right])]
      .map((r) => r.join("\t")).join("\n") + "\n";
    const controls = '<div class="toolbar">' +
      select("publicSegment", data.segments.map((s, i) => [i, "Segment " + s.id]), segIndex, "Recorded segment") +
      select("episodeResidue", names, rid, "Residue") +
      select("publicCut", [0.30, 0.35, 0.40, 0.45, 0.50].map((c) => [c, n(c, 2) + " nm"]), cutoff, "Contact cutoff") + "</div>";
    const span = segment.stop - segment.start;
    const x = (i) => 20 + (i - segment.start) * 560 / span;
    const svg = '<svg viewBox="0 0 600 60" role="img" aria-label="Colored spans show consecutive saved frames in contact inside this segment"><rect x="20" y="13" width="560" height="18" fill="#35464b"/>' +
      runs.map((r) => '<rect x="' + x(r.start) + '" y="13" width="' + (x(r.last + 1) - x(r.start)) + '" height="18" fill="#a2e8ce"><title>Source frames ' + r.start + '–' + r.last + '</title></rect>').join("") +
      '<text x="20" y="50" fill="currentColor" font-size="12">Frame ' + segment.start + '</text><text x="580" y="50" fill="currentColor" font-size="12" text-anchor="end">Frame ' + (segment.stop - 1) + '</text></svg>';
    return controls + panel("Consecutive observations inside the cutoff",
      facts([[on + " / " + span, "Contact frames"], [runs.length, "Observed episodes"], [runs.filter((r) => !r.left && !r.right).length, "Bounded on both sides"]]) +
      svg + "<p>Each green block is a consecutive run of saved frames inside the selected distance. The first and last frames shown are inclusive. Boundaries of the source segment censor an episode already present or still present there.</p>") +
      panel("Episode boundaries",
        (runs.length ? table(["First source frame", "Last source frame", "Saved frames", "Left censored", "Right censored"],
          runs.map((r) => [r.start, r.last, r.frames, r.left ? "Yes" : "No", r.right ? "Yes" : "No"])) : "<p>No saved frame of this segment meets the selected cutoff.</p>") +
        '<a download="contact-episodes.tsv" href="data:text/tab-separated-values;charset=utf-8,' + encodeURIComponent(tsv) + '">Download episode boundaries</a><p>Lengths count saved observations. Timing resets split the source into separate segments. The sampling interval can hide shorter contact breaks between frames.</p>');
  }
  return { view };
})();
