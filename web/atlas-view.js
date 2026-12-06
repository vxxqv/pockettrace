"use strict";
globalThis.PocketAtlasView = (() => {
  const { escape: e, n, pct } = PocketUI;
  const sides = ["reference", "comparison"];
  const palette = { reference: "#8bdce4", comparison: "#ffba84", highlight: "#dae7a0" };
  const kinds = {
    backbone: "Backbone only",
    "single-pocket": "One selected pocket",
    "matched-pocket": "Matched ligand contacts",
  };
  const pageSize = 12;

  function create(analysis, { sources = {}, defaultCutoff = 0.4 } = {}) {
    const byId = (id) => analysis.querySelector("#" + id);
    const view = { yaw: -0.58, pitch: 0.30, zoom: 0.98 };
    let current, layer, focus, cutoff, page;

    function sourceCard(side, index) {
      const state = current[side];
      if (current.local) {
        return `<article class="atlas-state ${side}">
          <span class="atlas-role">${index === 0 ? "Reference" : "Comparison"}</span>
          <h3 class="atlas-file-name" dir="auto">${e(state.file)}</h3>
          <p>${e(state.label)} · ${e(state.format)} model ${e(state.model)}</p>
          <p>${current.matched_residues} of ${current.observed_ca[index]} Cα matched · ${pct(current.coverage[index])}</p>
        </article>`;
      }
      const source = sources[state.pdb];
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
      const local = current.local;
      const headers = local
        ? '<th scope="col">Reference residue</th><th scope="col">Comparison residue</th><th scope="col">Cα shift (nm)</th>'
        : '<th scope="col">Residue</th><th scope="col">Cα shift</th><th scope="col">Reference distance</th>' +
          '<th scope="col">Comparison distance</th><th scope="col">Contact</th>';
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
          <p class="atlas-system">${e(current.system)} · ${e(local ? current.mapping : kinds[current.kind])}</p>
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
                <option value="residue">${local ? "Reference chain order" : "Residue number"}</option>
              </select>
            </label>
            ${contactControls}
          </div>
          <p class="atlas-contacts" id="atlas-contact-summary" role="status"></p>
          <div class="atlas-measurements" tabindex="0" role="region" aria-label="Scrollable residue table">
            <table>
              <caption class="sr">Residue measurements in nanometers</caption>
              <thead><tr>${headers}</tr></thead>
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
        const field = current.local && side === "comparison" ? "comparison_residue" : "residue";
        trace.forEach((pos, index) => {
          const prior = trace[index - 1];
          const step = prior && parseInt(current.residues[index][field], 10) -
            parseInt(current.residues[index - 1][field], 10);
          if (prior && separation(pos, prior) < 0.52 && step >= 0 && step <= 1) {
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
      const identity = current.local
        ? `Reference ${row.name} ${row.residue} · Comparison ${row.comparison_name} ${row.comparison_residue}`
        : `${row.name} ${row.residue}`;
      byId("atlas-focused").innerHTML = `<strong>${e(identity)}</strong>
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
        const reference = `${row.name} ${row.residue}`;
        const other = current.local ? `${row.comparison_name} ${row.comparison_residue}` : "";
        if (![reference, other].some((label) => label.toLowerCase().includes(search))) return;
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
        ${current.local ? `<td>${e(row.comparison_name)} ${e(row.comparison_residue)}</td>
        <td class="num">${n(row.shift_nm, 4)}</td>` : `<td class="num">${n(row.shift_nm, 4)}</td>
        <td class="num">${n(row.reference_contact?.[0], 4)}</td>
        <td class="num">${n(row.comparison_contact?.[0], 4)}</td>
        <td>${e(status)}</td>`}</tr>`).join("") ||
        `<tr><td colspan="${current.local ? 3 : 5}">No residues match the selection.</td></tr>`;
      const summary = byId("atlas-contact-summary");
      if (current.kind === "matched-pocket") {
        summary.textContent = `${counts.Gained} gained · ${counts.Lost} lost · ${counts.Retained} retained at ${n(cutoff, 2)} nm`;
      } else if (current.kind === "single-pocket") {
        summary.textContent = `${counts.Contact} measured contacts within ${n(cutoff, 2)} nm`;
      } else if (current.local && current.mismatches) {
        const noun = current.mismatches === 1 ? "pair had" : "pairs had";
        summary.textContent = `${current.mismatches} excluded ${noun} different amino acids.`;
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
      const quote = (value) => '"' + String(value).replaceAll('"', '""') + '"';
      const safeLabel = (value) => /^[\\r\\n\\t]|^\\s*[=+@\\-＝＋－＠]/u.test(value) ? "'" + value : value;
      const header = current.local
        ? "reference_file,reference_chain,comparison_file,comparison_chain,reference_residue,reference_name," +
          "comparison_residue,comparison_name,ca_shift_nm,matching_method"
        : "case,reference_pdb,reference_chain,comparison_pdb,comparison_chain,residue,name,ca_shift_nm," +
          "reference_distance_nm,reference_protein_atom,reference_ligand_atom," +
          "comparison_distance_nm,comparison_protein_atom,comparison_ligand_atom,cutoff_nm,contact";
      const rows = current.residues.map((row) => (current.local ? [
        safeLabel(current.reference.file), safeLabel(current.reference.label),
        safeLabel(current.comparison.file), safeLabel(current.comparison.label),
        row.residue, row.name, row.comparison_residue, row.comparison_name, row.shift_nm.toFixed(6), current.mapping,
      ] : [
        current.id, current.reference.pdb, current.reference.chain, current.comparison.pdb,
        current.comparison.chain, row.residue, row.name, row.shift_nm,
        ...(row.reference_contact ?? ["", "", ""]), ...(row.comparison_contact ?? ["", "", ""]),
        current.kind === "backbone" ? "" : cutoff, contactState(row),
      ]).map(quote).join(","));
      const url = URL.createObjectURL(new Blob([[header, ...rows].join("\\r\\n") + "\\r\\n"], { type: "text/csv" }));
      const name = current.local ? "PocketTrace-comparison.csv" : current.id + ".csv";
      Object.assign(document.createElement("a"), { href: url, download: name }).click();
      setTimeout(() => URL.revokeObjectURL(url), 1500);
    }

    function resetFilters() {
      page = 0;
      renderTable();
    }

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

    function show(next, { focusHeading = false } = {}) {
      current = next;
      layer = "overlay";
      cutoff = defaultCutoff;
      page = 0;
      focus = Math.max(0, current.residues.findIndex((row) => row.shift_nm === current.max_shift_nm));
      caseLayout();
      drawScene();
      drawPlot();
      renderTable();
      if (focusHeading) byId("atlas-case-title").focus();
    }

    function clear() {
      current = null;
      PocketViewer.mount(null);
      analysis.replaceChildren();
    }

    return { show, clear };
  }

  return { create, kinds };
})();
