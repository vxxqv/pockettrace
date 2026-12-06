"use strict";
(() => {
  const data = globalThis.POCKET_ATLAS;
  const byId = (id) => document.getElementById(id);
  const analysis = byId("atlas-analysis");
  if (!data?.cases?.length) {
    analysis.textContent = "The bundled atlas data could not be loaded.";
    return;
  }
  const { escape: e, n, pct } = PocketUI;
  const sides = ["reference", "comparison"];
  const palette = { reference: "#8bdce4", comparison: "#ffba84", highlight: "#dae7a0" };
  const kinds = {
    backbone: "Backbone only",
    "single-pocket": "One selected pocket",
    "matched-pocket": "Matched ligand contacts",
  };
  const pageSize = 12;
  const cases = new Map(data.cases.map((item) => [item.id, item]));
  const caseList = byId("atlas-case-list");
  const controls = ["atlas-search", "atlas-group", "atlas-kind"].map(byId);
  const view = { yaw: -0.58, pitch: 0.30, zoom: 0.98 };
  let current, layer, focus, cutoff, page;
  let focusHeadingAfterNavigation = false;

  function renderCatalog() {
    const [search, group, kind] = controls.map((el) => el.value);
    const terms = search.trim().toLowerCase().split(/\s+/).filter(Boolean);
    const matches = data.cases.filter((item) => {
      const text = [
        item.system, item.title, item.notes, item.group,
        ...sides.flatMap((side) => [item[side].pdb, item[side].label, item[side].ligand?.code]),
      ].join(" ").toLowerCase();
      return (!group || group === item.group) && (!kind || kind === item.kind)
        && terms.every((term) => text.includes(term));
    });
    byId("atlas-count").textContent = `${matches.length} of ${data.cases.length} comparisons`;
    caseList.innerHTML = matches.map((item) => `
      <a class="atlas-case-link" data-case="${e(item.id)}" href="#case=${e(item.id)}">
        <strong>${e(item.title)}</strong>
        <span>${e(item.system)}</span>
        <small>${e(item.reference.pdb)} → ${e(item.comparison.pdb)}</small>
      </a>`).join("") || '<p class="note">No comparisons match these filters.</p>';
    markCurrentCase();
  }

  function markCurrentCase() {
    for (const link of caseList.querySelectorAll("[data-case]")) {
      if (link.dataset.case === current?.id) link.setAttribute("aria-current", "true");
      else link.removeAttribute("aria-current");
    }
  }

  function sourceCard(side, index) {
    const state = current[side];
    const source = data.sources[state.pdb];
    const citation = /^10\.[0-9]{4,}\/\S+$/.test(source.doi ?? "")
      ? ` · <a href="https://doi.org/${e(source.doi)}">Paper</a>` : "";
    const method = source.method.includes("NMR") ? "NMR model 1"
      : source.method === "X-RAY DIFFRACTION" ? "X-ray model" : source.method;
    const resolution = source.resolution_angstrom === null ? "" : ` · ${n(source.resolution_angstrom, 2)} Å`;
    const selected = state.ligand
      ? `${state.ligand.code} ${state.ligand.chain ?? state.chain}:${state.ligand.residue}`
      : "Backbone only";
    return `<article class="atlas-state ${side}">
      <span class="atlas-role">${index === 0 ? "Reference" : "Comparison"}</span>
      <h3>${e(state.label)}</h3>
      <p><a href="https://www.rcsb.org/structure/${e(state.pdb)}" title="${e(source.title)}">${e(state.pdb)}</a>
      · Chain ${e(state.chain)}${citation}</p>
      <p>${e(method)}${resolution}</p>
      <p>${pct(current.coverage[index])} Cα coverage · ${e(selected)}</p>
    </article>`;
  }

  function caseLayout() {
    const contactControls = current.kind === "backbone" ? "" : `
      <label class="atlas-cutoff" for="atlas-cutoff">Contact cutoff <output id="atlas-cutoff-value"></output>
        <input type="range" id="atlas-cutoff" min="0.20" max="0.80" step="0.01" value="${cutoff}">
      </label>
      <label for="atlas-contact-filter">Contacts
        <select id="atlas-contact-filter"><option value="all">All residues</option>
          <option value="near">Within the cutoff</option>${current.kind === "matched-pocket"
            ? '<option value="changed">Gained or lost</option>' : ""}
        </select>
      </label>`;
    analysis.innerHTML = `
      <header class="atlas-case-head">
        <p class="atlas-system">${e(current.system)} · ${e(kinds[current.kind])}</p>
        <h2 tabindex="-1" id="atlas-case-title">${e(current.title)}</h2>
        <p>${e(current.notes)}</p>
      </header>
      <dl class="atlas-stats">
        <div><dt>Matched Cα</dt><dd>${current.matched_residues}</dd></div>
        <div><dt>Backbone RMSD</dt><dd>${n(current.rmsd_nm)} <span>nm</span></dd></div>
        <div><dt>Largest displacement</dt><dd>${n(current.max_shift_nm)} <span>nm</span></dd></div>
      </dl>
      <section class="atlas-section" aria-labelledby="atlas-view-title">
        <div class="atlas-bar">
          <h2 id="atlas-view-title">Aligned backbones</h2>
          <div class="atlas-inline-actions" role="group" aria-label="Visible structures">
            <button type="button" data-atlas-layer="overlay" aria-pressed="true">Overlay</button>
            <button type="button" data-atlas-layer="reference" aria-pressed="false">Reference</button>
            <button type="button" data-atlas-layer="comparison" aria-pressed="false">Comparison</button>
            <button type="button" id="atlas-reset-view">Reset</button>
          </div>
        </div>
        <div class="atlas-legend"><span><i></i>Reference</span><span class="comparison"><i></i>Comparison</span>
          <span class="highlight"><i></i>Selected residue</span></div>
        <p class="atlas-scene-help" id="atlas-scene-help">Drag or use the arrow keys to rotate. Select a residue in the plot or table.</p>
        <canvas class="atlas-scene" id="atlas-scene" aria-label="Aligned protein structures"
          aria-describedby="atlas-scene-help" tabindex="0"></canvas>
        <div class="atlas-bar atlas-plot-title"><strong>Cα displacement by residue</strong>
          <small>0–${n(current.max_shift_nm)} nm</small></div>
        <svg class="atlas-plot" id="atlas-plot" viewBox="0 0 700 110" preserveAspectRatio="none"
          role="img" aria-label="Fitted displacement by matched residue"></svg>
        <div id="atlas-focused" class="atlas-focused" aria-live="polite"></div>
      </section>
      <div class="atlas-states">${sides.map(sourceCard).join("")}</div>
      <section class="atlas-section" aria-labelledby="atlas-measure-title">
        <div class="atlas-bar">
          <h2 id="atlas-measure-title">Residue measurements</h2>
          <button type="button" id="atlas-export">Download full CSV ↓</button>
        </div>
        <div class="atlas-controls">
          <label for="atlas-residue-search">Find residue
            <input type="search" id="atlas-residue-search" placeholder="Number or name">
          </label>
          <label for="atlas-sort">Order
            <select id="atlas-sort">
              <option value="shift">Largest displacement</option>
              <option value="residue">Residue number</option>
            </select>
          </label>
          ${contactControls}
        </div>
        <p class="atlas-contacts" id="atlas-contact-summary" role="status"></p>
        <div class="atlas-measurements" tabindex="0" role="region" aria-label="Scrollable residue table">
          <table>
            <caption class="sr">Residue measurements in nanometers</caption>
            <thead><tr><th scope="col">Residue</th><th scope="col">Cα shift</th>
              <th scope="col">Reference distance</th><th scope="col">Comparison distance</th>
              <th scope="col">Contact</th></tr></thead>
            <tbody id="atlas-rows"></tbody>
          </table>
        </div>
        <div class="atlas-pager">
          <span id="atlas-row-count" role="status"></span>
          <button type="button" id="atlas-prev">Previous</button>
          <button type="button" id="atlas-next">Next</button>
        </div>
      </section>`;
  }

  function separation(a, b) {
    return Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
  }

  function drawScene() {
    const scene = { edges: [], points: [], labels: [], resHits: [], anchor: [0, 0, 0], radius: 1, scaleNm: 1 };
    for (const side of sides) {
      const trace = current.trace[side];
      const ligand = current.trace[side + "_ligand"];
      const extent = [...trace, ...ligand].reduce((far, pos) => Math.max(far, Math.hypot(...pos)), 1);
      scene.radius = Math.max(scene.radius, extent);
      if (layer !== "overlay" && side !== layer) continue;
      const color = palette[side];
      trace.forEach((pos, index) => {
        const prior = trace[index - 1];
        if (prior && separation(pos, prior) < 0.52
            && parseInt(current.residues[index].residue, 10) - parseInt(current.residues[index - 1].residue, 10) <= 1) {
          scene.edges.push({ a: prior, b: pos, color, width: 1.8, alpha: side === "reference" ? 0.72 : 0.90 });
        }
        scene.resHits.push({ pos, index });
        if (index === focus) scene.points.push({ pos, color: palette.highlight, r: 4.4, alpha: 1 });
      });
      for (const pos of ligand) scene.points.push({ pos, color, r: 2.7, alpha: 0.92 });
    }
    PocketViewer.mount(byId("atlas-scene"), scene, view, pickResidue);
  }

  function drawPlot() {
    const max = Math.max(current.max_shift_nm, 0.001);
    const x = (index) => 6 + 688 * index / (current.residues.length - 1);
    const y = (row) => 102 - 93 * row.shift_nm / max;
    const coords = current.residues.map((row, i) => `${x(i).toFixed(2)},${y(row).toFixed(2)}`).join(" ");
    byId("atlas-plot").innerHTML = `<path d="M6 102H694" class="atlas-plot-axis"></path>
      <polyline points="${coords}" class="atlas-plot-trace"></polyline>
      <line x1="${x(focus)}" x2="${x(focus)}" y1="6" y2="104" class="atlas-plot-marker"></line>`;
    const row = current.residues[focus];
    const detail = (contact, label) => contact
      ? `${label} ${n(contact[0])} nm between ${e(contact[1])} and ${e(contact[2])}` : "";
    const nearest = [detail(row.reference_contact, "Reference"), detail(row.comparison_contact, "Comparison")].filter(Boolean);
    byId("atlas-focused").innerHTML = `<strong>${e(row.name)} ${e(row.residue)}</strong>
      <p>Cα displacement ${n(row.shift_nm)} nm${nearest.length ? " · " + nearest.join(" · ") : ""}</p>`;
  }

  function contactState(row) {
    const first = row.reference_contact, second = row.comparison_contact;
    const inside = (value) => value !== null && value[0] <= cutoff;
    if (first && second) {
      if (inside(first)) return inside(second) ? "Retained" : "Lost";
      return inside(second) ? "Gained" : "Outside";
    }
    if (first || second) return inside(first ?? second) ? "Contact" : "Outside";
    return "—";
  }

  function showActiveRow() {
    for (const button of analysis.querySelectorAll("[data-atlas-residue]")) {
      const active = Number(button.dataset.atlasResidue) === focus;
      button.setAttribute("aria-pressed", String(active));
      button.closest("tr").classList.toggle("active-row", active);
    }
  }

  function pickResidue(index) {
    focus = index;
    drawScene();
    drawPlot();
    showActiveRow();
  }

  function renderTable() {
    const search = byId("atlas-residue-search").value.toLowerCase().trim();
    const order = byId("atlas-sort").value;
    const filter = byId("atlas-contact-filter")?.value ?? "all";
    const counts = { Gained: 0, Lost: 0, Retained: 0, Contact: 0 };
    const rows = [];
    current.residues.forEach((row, index) => {
      const status = contactState(row);
      if (Object.hasOwn(counts, status)) counts[status]++;
      if (!`${row.name} ${row.residue}`.toLowerCase().includes(search)) return;
      if (filter === "near" && !Object.hasOwn(counts, status)) return;
      if (filter === "changed" && status !== "Gained" && status !== "Lost") return;
      rows.push({ row, index, status });
    });
    if (order === "shift") rows.sort((a, b) => b.row.shift_nm - a.row.shift_nm || a.index - b.index);
    const pages = Math.max(1, Math.ceil(rows.length / pageSize));
    page = Math.min(page, pages - 1);
    const start = page * pageSize;
    const pageRows = rows.slice(start, start + pageSize);
    byId("atlas-rows").innerHTML = pageRows.map(({ row, index, status }) => `<tr>
      <td><button type="button" data-atlas-residue="${index}">${e(row.name)} ${e(row.residue)}</button></td>
      <td class="num">${n(row.shift_nm, 4)}</td>
      <td class="num">${n(row.reference_contact?.[0], 4)}</td>
      <td class="num">${n(row.comparison_contact?.[0], 4)}</td>
      <td>${e(status)}</td></tr>`).join("") || '<tr><td colspan="5">No residues match the selection.</td></tr>';
    const summary = byId("atlas-contact-summary");
    if (current.kind === "matched-pocket") {
      summary.textContent = `${counts.Gained} gained · ${counts.Lost} lost · ${counts.Retained} retained at ${n(cutoff, 2)} nm`;
    } else if (current.kind === "single-pocket") {
      summary.textContent = `${counts.Contact} measured contacts within ${n(cutoff, 2)} nm`;
    } else {
      summary.textContent = "Cα displacements after fitting the matched backbone.";
    }
    if (byId("atlas-cutoff-value")) byId("atlas-cutoff-value").value = n(cutoff, 2) + " nm";
    const countLabel = rows.length === 1 ? "residue" : "residues";
    byId("atlas-row-count").textContent = rows.length
      ? `${start + 1}–${start + pageRows.length} of ${rows.length} ${countLabel}` : "0 residues";
    byId("atlas-prev").disabled = page === 0;
    byId("atlas-next").disabled = page + 1 === pages;
    showActiveRow();
  }

  function downloadCsv() {
    const header = "case,reference_pdb,reference_chain,comparison_pdb,comparison_chain,residue,name,ca_shift_nm," +
      "reference_distance_nm,reference_protein_atom,reference_ligand_atom," +
      "comparison_distance_nm,comparison_protein_atom,comparison_ligand_atom,cutoff_nm,contact";
    const quote = (value) => '"' + String(value).replaceAll('"', '""') + '"';
    const body = current.residues.map((row) => [
      current.id, current.reference.pdb, current.reference.chain, current.comparison.pdb,
      current.comparison.chain, row.residue, row.name, row.shift_nm,
      ...(row.reference_contact ?? ["", "", ""]), ...(row.comparison_contact ?? ["", "", ""]),
      current.kind === "backbone" ? "" : cutoff, contactState(row),
    ].map(quote).join(","));
    const url = URL.createObjectURL(new Blob([[header, ...body].join("\r\n") + "\r\n"], { type: "text/csv" }));
    const link = Object.assign(document.createElement("a"), { href: url, download: current.id + ".csv" });
    link.click();
    setTimeout(() => URL.revokeObjectURL(url), 1500);
  }

  function openFromHash() {
    const id = new URLSearchParams(location.hash.slice(1)).get("case");
    const next = cases.get(id) ?? data.cases[0];
    if (next === current) return;
    current = next;
    layer = "overlay";
    cutoff = data.default_cutoff_nm;
    page = 0;
    focus = current.residues.findIndex((row) => row.shift_nm === current.max_shift_nm);
    if (focus < 0) focus = 0;
    caseLayout();
    drawScene();
    drawPlot();
    renderTable();
    markCurrentCase();
    if (focusHeadingAfterNavigation) {
      focusHeadingAfterNavigation = false;
      byId("atlas-case-title").focus();
    }
  }

  function resetFilters() {
    page = 0;
    renderTable();
  }

  const [search, group, kind] = controls;
  for (const item of [...new Set(data.cases.map((entry) => entry.group))].sort()) group.add(new Option(item, item));
  for (const [key, label] of Object.entries(kinds)) kind.add(new Option(label, key));
  search.addEventListener("input", renderCatalog);
  group.addEventListener("change", renderCatalog);
  kind.addEventListener("change", renderCatalog);
  byId("atlas-total").textContent = data.cases.length;
  byId("atlas-systems").textContent = new Set(data.cases.map((entry) => entry.system)).size;
  byId("atlas-deposits").textContent = Object.keys(data.sources).length;

  caseList.addEventListener("click", (event) => {
    const link = event.target.closest("[data-case]");
    if (!link || event.ctrlKey || event.metaKey || event.shiftKey || event.altKey) return;
    if (matchMedia("(max-width: 860px)").matches) {
      if (link.dataset.case === current.id) byId("atlas-case-title").focus();
      else focusHeadingAfterNavigation = true;
    }
  });

  analysis.addEventListener("input", (event) => {
    if (event.target.id === "atlas-cutoff") cutoff = Number(event.target.value);
    else if (event.target.id !== "atlas-residue-search") return;
    resetFilters();
  });
  analysis.addEventListener("change", (event) => {
    if (event.target.id === "atlas-sort" || event.target.id === "atlas-contact-filter") resetFilters();
  });
  analysis.addEventListener("click", (event) => {
    const button = event.target.closest("button");
    if (button?.dataset.atlasLayer) {
      layer = button.dataset.atlasLayer;
      analysis.querySelectorAll("[data-atlas-layer]").forEach((el) => {
        el.setAttribute("aria-pressed", String(el.dataset.atlasLayer === layer));
      });
      drawScene();
      return;
    }
    if (button?.dataset.atlasResidue) {
      pickResidue(Number(button.dataset.atlasResidue));
      return;
    }
    switch (button?.id) {
      case "atlas-reset-view":
        Object.assign(view, { yaw: -0.58, pitch: 0.30, zoom: 0.98 });
        drawScene();
        break;
      case "atlas-export":
        downloadCsv();
        break;
      case "atlas-prev":
      case "atlas-next":
        page += button.id.endsWith("next") ? 1 : -1;
        renderTable();
        break;
      default: {
        const chart = event.target.closest("#atlas-plot");
        if (!chart) return;
        const bounds = chart.getBoundingClientRect();
        const fraction = Math.min(1, Math.max(0, ((event.clientX - bounds.left) / bounds.width * 700 - 6) / 688));
        pickResidue(Math.round(fraction * (current.residues.length - 1)));
      }
    }
  });

  renderCatalog();
  openFromHash();
  window.addEventListener("hashchange", openFromHash);
})();

// Match visit measurement on the published workbench.
if (window.location.origin === "https://vxxqv.github.io") {
  const analytics = document.createElement("script");
  analytics.src = "/assets/web-analytics.js";
  document.head.append(analytics);
}
