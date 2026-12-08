"use strict";
(() => {
  const byId = (id) => document.getElementById(id);
  const panel = byId("atlas-analysis");
  const result = PocketAtlasView.create(panel);
  const form = byId("upload-comparison");
  const button = byId("compare-structures");
  const notice = byId("compare-notice");
  const empty = byId("compare-empty");
  const mapping = byId("compare-mapping");
  const fields = ["reference", "comparison"].map((side) => ({
    side, file: byId(side + "-file"), chains: byId(side + "-chain"),
    status: byId(side + "-status"), structure: null, revision: 0,
  }));

  function chainLabel(chain) {
    const author = chain.author ? "Chain " + chain.author : "Unlabeled chain";
    return chain.id === chain.author ? author : author + " (label " + chain.id + ")";
  }

  function invalidate() {
    result.clear();
    panel.hidden = true;
    empty.hidden = false;
    notice.textContent = "";
    button.disabled = fields.some((field) => !field.structure);
  }

  function clearField(field) {
    field.revision++;
    field.structure = null;
    field.chains.replaceChildren(new Option("Choose a file first", ""));
    field.chains.disabled = true;
    field.status.textContent = "";
    field.file.removeAttribute("aria-invalid");
  }

  async function loadField(field) {
    clearField(field);
    invalidate();
    const revision = field.revision;
    const file = field.file.files[0];
    if (!file) return;
    field.status.textContent = "Reading structure…";
    try {
      if (file.size > PocketStructureInput.maxBytes) {
        const limit = PocketStructureInput.maxBytes / (1024 * 1024);
        throw Error("Use a structure file up to " + limit + " MiB.");
      }
      const text = await file.text();
      if (revision !== field.revision) return;
      const structure = PocketStructureInput.parse(text);
      let longest = 0;
      field.chains.replaceChildren(...structure.chains.map((chain, index) => {
        if (chain.residues.length > structure.chains[longest].residues.length) longest = index;
        return new Option(chainLabel(chain) + " · " + chain.residues.length + " Cα", index);
      }));
      field.chains.value = String(longest);
      field.chains.disabled = false;
      field.structure = structure;
      field.status.textContent = structure.format + " · Model " + structure.model;
      button.disabled = fields.some((other) => !other.structure);
    } catch (error) {
      if (revision !== field.revision) return;
      field.file.setAttribute("aria-invalid", "true");
      field.status.textContent = error.message;
    }
  }

  for (const field of fields) {
    field.file.addEventListener("change", () => loadField(field));
    field.chains.addEventListener("change", invalidate);
    // A file can be selected while this deferred script is still loading.
    if (field.file.files.length) loadField(field);
  }
  mapping.addEventListener("change", invalidate);
  form.addEventListener("reset", () => {
    fields.forEach(clearField);
    invalidate();
  });
  form.addEventListener("submit", (event) => {
    event.preventDefault();
    if (fields.some((field) => !field.structure)) return;
    try {
      const chosen = fields.map((field) => field.structure.chains[Number(field.chains.value)]);
      const measures = PocketStructureFit.compare(chosen[0].residues, chosen[1].residues, mapping.value);
      const sources = Object.fromEntries(fields.map((field, index) => [field.side, {
        file: field.file.files[0].name, label: chainLabel(chosen[index]),
        format: field.structure.format, model: field.structure.model,
      }]));
      notice.textContent = "";
      panel.hidden = false;
      empty.hidden = true;
      result.show({
        ...measures, ...sources, local: true, kind: "backbone",
        title: "Your structure comparison", system: "Local files",
        notes: "Distances are measured after fitting the matched Cα atoms.",
      }, { focusHeading: true });
    } catch (error) {
      invalidate();
      notice.textContent = error.message;
    }
  });
})();
