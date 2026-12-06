"use strict";
(() => {
  const data = globalThis.POCKET_ATLAS;
  const byId = (id) => document.getElementById(id);
  const analysis = byId("atlas-analysis");
  if (!data?.cases?.length) {
    analysis.textContent = "The bundled atlas data could not be loaded.";
    return;
  }
  const { escape: e } = PocketUI;
  const { kinds } = PocketAtlasView;
  const result = PocketAtlasView.create(analysis, { sources: data.sources, defaultCutoff: data.default_cutoff_nm });
  const sides = ["reference", "comparison"];
  const cases = new Map(data.cases.map((item) => [item.id, item]));
  const caseList = byId("atlas-case-list");
  const controls = ["atlas-search", "atlas-group", "atlas-kind"].map(byId);
  let current;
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

  function openFromHash() {
    const id = new URLSearchParams(location.hash.slice(1)).get("case");
    const next = cases.get(id) ?? data.cases[0];
    if (next === current) return;
    current = next;
    result.show(next, { focusHeading: focusHeadingAfterNavigation });
    focusHeadingAfterNavigation = false;
    markCurrentCase();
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
