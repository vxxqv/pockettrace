"use strict";
globalThis.PocketStructureInput = (() => {
  const maxBytes = 24 * 1024 * 1024;
  const aminoAcids = new Set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL SEC PYL".split(" "));
  const modified = new Map([["MSE", "MET"], ["HYP", "PRO"]]);
  const missing = (value) => value == null || value === "" || value === "." || value === "?";
  const integer = (value) => /^[+-]?\d+$/.test(value ?? "") && Number.isSafeInteger(Number(value));
  const numeric = /^([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)(?:\(\d+\))?$/;

  function readNumber(value, label) {
    const match = numeric.exec(value);
    const number = match ? Number(match[1]) : NaN;
    if (!Number.isFinite(number) || Math.abs(number) > 1e6) throw Error("Invalid " + label + " in a Cα record.");
    return number;
  }

  function collect() {
    const chains = new Map();
    return {
      add({ chainId, author, number, sequence, insertion, name, alt, occupancy, cartesian }) {
        const canonical = modified.get(name) ?? name;
        if (!aminoAcids.has(canonical)) return;
        const occupied = missing(occupancy) ? 1 : readNumber(occupancy, "occupancy");
        if (occupied < 0 || occupied > 1) throw Error("Cα occupancy must be between zero and one.");
        if (occupied === 0) return;
        if (!integer(number)) throw Error("A protein Cα record has no valid residue number.");
        if (insertion && !/^[A-Za-z0-9]+$/.test(insertion)) throw Error("Invalid residue insertion code.");
        const chain = chains.get(chainId) ?? { id: chainId, author, entries: new Map() };
        chains.set(chainId, chain);
        const id = String(Number(number)) + insertion;
        const order = integer(sequence) ? Number(sequence) : Number(number);
        const previous = chain.entries.get(id);
        if (previous && (previous.order !== order || previous.alternates.has(alt))) {
          throw Error("Duplicate Cα record for chain " + (author || chainId || "(unlabeled)") + ", residue " + id + ".");
        }
        const xyz = cartesian.map((value) => readNumber(value, "coordinate") * 0.1);
        const entry = { id, number: Number(number), insertion, order, name, canonical, xyz, occupied, alt };
        if (previous) {
          previous.alternates.add(alt);
          if (occupied > previous.best.occupied || (occupied === previous.best.occupied && alt < previous.best.alt)) {
            previous.best = entry;
          }
        } else {
          chain.entries.set(id, { order, alternates: new Set([alt]), best: entry });
        }
      },
      finish(format, model) {
        const resolved = [...chains.values()].map(({ id, author, entries }) => ({
          id, author,
          residues: [...entries.values()].map(({ best }) => best).sort((a, b) =>
            a.order - b.order || (a.insertion > b.insertion) - (a.insertion < b.insertion)),
        }));
        if (!resolved.length) throw Error("The first model has no recognized protein Cα atoms.");
        return { format, model: model ?? "1", chains: resolved };
      },
    };
  }

  function parsePdb(text) {
    const result = collect();
    let model = null;
    for (const line of text.split(/\r\n|\n|\r/)) {
      const record = line.slice(0, 6).trim();
      if (record === "ENDMDL" || record === "END") break;
      if (record === "MODEL") {
        if (model !== null) break;
        model = line.slice(6).trim() || "1";
        continue;
      }
      if (record !== "ATOM" && record !== "HETATM") continue;
      model ??= "1";
      if (line.slice(12, 16).trim() !== "CA") continue;
      const name = line.slice(17, 20).trim().toUpperCase();
      if (record === "HETATM" && !modified.has(name)) continue;
      const element = line.slice(76, 78).trim().toUpperCase();
      if (element && element !== "C") continue;
      const chainId = line.slice(21, 22).trim();
      result.add({
        chainId, author: chainId, name, alt: line.slice(16, 17).trim(),
        number: line.slice(22, 26).trim(), insertion: line.slice(26, 27).trim(),
        cartesian: [30, 38, 46].map((start) => line.slice(start, start + 8).trim()),
        occupancy: line.slice(54, 60).trim(),
      });
    }
    return result.finish("PDB", model);
  }

  function* cifTokens(text) {
    const space = (value) => value !== undefined && /\s/.test(value);
    let i = 0;
    while (i < text.length) {
      const first = text[i];
      if (space(first)) {
        i++;
      } else if (first === "#") {
        while (i < text.length && text[i] !== "\n" && text[i] !== "\r") i++;
      } else if (first === ";" && (i === 0 || text[i - 1] === "\n" || text[i - 1] === "\r")) {
        const close = /[\r\n];(?=\s|$)/g;
        close.lastIndex = i + 1;
        const end = close.exec(text);
        if (!end) throw Error("Unterminated mmCIF text field.");
        yield { value: text.slice(i + 1, end.index), literal: true };
        i = end.index + 2;
      } else if (first === "'" || first === '"') {
        let end = text.indexOf(first, i + 1);
        while (end >= 0 && end + 1 < text.length && !space(text[end + 1])) end = text.indexOf(first, end + 1);
        if (end < 0) throw Error("Unterminated quoted mmCIF field.");
        yield { value: text.slice(i + 1, end), literal: true };
        i = end + 1;
      } else {
        const start = i++;
        while (i < text.length && !space(text[i])) i++;
        yield { value: text.slice(start, i), literal: false };
      }
    }
  }

  const isItem = (token) => token && !token.literal && token.value.startsWith("_");
  const isControl = (token) => token && !token.literal && (
    isItem(token) || /^(?:loop_$|stop_$|global_$|save_|data_)/i.test(token.value)
  );

  function readAtomLoop(columns, first, next) {
    const index = (field) => columns.indexOf("_atom_site." + field);
    const atom = [index("label_atom_id"), index("auth_atom_id")];
    const compound = [index("auth_comp_id"), index("label_comp_id")];
    const cart = ["cartn_x", "cartn_y", "cartn_z"].map(index);
    const group = index("group_pdb");
    const element = index("type_symbol");
    const labelChain = index("label_asym_id");
    const authorChain = index("auth_asym_id");
    const authorResidue = index("auth_seq_id");
    const labelResidue = index("label_seq_id");
    const alt = index("label_alt_id");
    const insertion = index("pdbx_pdb_ins_code");
    const occupancy = index("occupancy");
    const modelId = index("pdbx_pdb_model_num");
    if (new Set(columns).size !== columns.length || cart.includes(-1) || atom.every((i) => i < 0)
        || compound.every((i) => i < 0) || (authorResidue < 0 && labelResidue < 0)) {
      throw Error("The mmCIF atom table is missing unambiguous coordinate, atom, or residue fields.");
    }
    const result = collect();
    let model = null;
    let token = first;
    while (token && !isControl(token)) {
      const row = [];
      for (let j = 0; j < columns.length; j++) {
        if (!token || isControl(token)) throw Error("Incomplete row in the mmCIF atom table.");
        row.push(token.value);
        token = next();
      }
      const value = (...candidates) => candidates.map((i) => row[i]).find((field) => !missing(field));
      const rowModel = value(modelId) ?? "1";
      model ??= rowModel;
      if (rowModel !== model) continue;
      if (value(...atom) !== "CA" || (value(element) && value(element).toUpperCase() !== "C")) continue;
      const record = value(group);
      const name = (value(...compound) ?? "").toUpperCase();
      if (record && record !== "ATOM" && !(record === "HETATM" && modified.has(name))) continue;
      const authorNumber = value(authorResidue);
      const labelNumber = value(labelResidue);
      const chainId = value(labelChain, authorChain) ?? "";
      result.add({
        chainId, author: value(authorChain) ?? chainId, name, sequence: labelNumber,
        number: integer(authorNumber) ? authorNumber : labelNumber,
        insertion: integer(authorNumber) ? (value(insertion) ?? "") : "",
        alt: value(alt) ?? "", occupancy: value(occupancy), cartesian: cart.map((i) => row[i]),
      });
    }
    return result.finish("mmCIF", model);
  }

  function parseCif(text) {
    const tokens = cifTokens(text);
    const next = () => tokens.next().value;
    let token = next();
    while (token) {
      if (!token.literal && token.value.toLowerCase() === "loop_") {
        const columns = [];
        token = next();
        while (isItem(token)) {
          columns.push(token.value.toLowerCase());
          token = next();
        }
        if (columns.length && columns.every((name) => name.startsWith("_atom_site."))) {
          return readAtomLoop(columns, token, next);
        }
      } else {
        token = next();
      }
    }
    throw Error("No mmCIF atom_site coordinate table was found.");
  }

  function parse(text) {
    if (typeof text !== "string" || !text.trim() || text.includes("\0")) {
      throw Error("Choose an uncompressed text PDB or mmCIF structure file.");
    }
    text = text.replace(/^\uFEFF/, "");
    const isCif = /^[ \t]*(?:data_\S+|loop_|_atom_site\.)/im.test(text);
    if (isCif) return parseCif(text);
    if (/^(?:ATOM  |HETATM|MODEL )/m.test(text)) return parsePdb(text);
    throw Error("Choose a PDB or mmCIF file containing protein coordinates.");
  }

  return { maxBytes, parse };
})();
