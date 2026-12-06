"use strict";
const assert = require("node:assert/strict");
const { test } = require("node:test");
require("../web/structure-input.js");
require("../web/structure-fit.js");

const { parse } = PocketStructureInput;
const { compare } = PocketStructureFit;

function pdbAtom({ serial = 1, kind = "ATOM", atom = "CA", residue = "GLY", chain = "A",
  number = 1, insertion = " ", xyz = [1, 2, 3], alternate = " ", occupancy = 1, element = "C" } = {}) {
  return kind.padEnd(6) + String(serial).padStart(5) + " " + atom.padStart(4) + alternate
    + residue.padStart(3) + " " + chain + String(number).padStart(4) + insertion + "   "
    + xyz.map((value) => value.toFixed(3).padStart(8)).join("") + occupancy.toFixed(2).padStart(6)
    + "  0.00          " + element.padStart(2);
}

test("PDB selects the first model, preserves negative IDs and insertions, and chooses the fuller alternate", () => {
  const first = pdbAtom({ number: -3, insertion: "B", xyz: [4, 5, 6], alternate: "A", occupancy: 0.3 });
  const chosen = pdbAtom({ serial: 2, number: -3, insertion: "B", xyz: [7, 8, 9], alternate: "B", occupancy: 0.7 });
  const absent = pdbAtom({ serial: 3, number: 8, occupancy: 0 });
  const selenomethionine = pdbAtom({ serial: 4, kind: "HETATM", residue: "MSE", number: 6, chain: " " });
  const calcium = pdbAtom({ serial: 5, kind: "HETATM", residue: "CA", number: 7, element: "CA" });
  const parsed = parse(["MODEL        3", first, chosen, absent, selenomethionine, calcium,
    "ENDMDL", "MODEL        4", pdbAtom({ number: 188 }), "ENDMDL", ""].join("\n"));
  assert.equal(parsed.format, "PDB");
  assert.equal(parsed.model, "3");
  assert.deepEqual(parsed.chains.map(({ id, residues }) => [id, residues.map((row) => row.id)]),
    [["A", ["-3B"]], ["", ["6"]]]);
  assert.ok(Math.abs(parsed.chains[0].residues[0].xyz[0] - 0.7) < 1e-14);
  assert.equal(parsed.chains[1].residues[0].canonical, "MET");
});

const cifHeader = [
  "loop_", "_atom_site.group_PDB", "_atom_site.label_atom_id", "_atom_site.label_comp_id",
  "_atom_site.label_asym_id", "_atom_site.auth_asym_id", "_atom_site.auth_seq_id", "_atom_site.label_seq_id",
  "_atom_site.pdbx_PDB_ins_code", "_atom_site.Cartn_x", "_atom_site.Cartn_y", "_atom_site.Cartn_z",
  "_atom_site.label_alt_id", "_atom_site.occupancy", "_atom_site.pdbx_PDB_model_num",
].join("\n");

test("mmCIF handles quotes, multiline metadata, author and label chains, and the first model", () => {
  const source = [
    "data_fixture", "_struct.title", ";Title with a line that resembles a keyword", "loop_", ";",
    "loop_", "_entity.id", "_entity.pdbx_description", "1 'metadata with spaces'",
    cifHeader,
    "ATOM 'CA' ALA X 'Left arm' 66 1 A 10.0 0 0 . 1 7",
    "ATOM CA GLY X 'Left arm' 67 2 ? 20.0 0 0 . 1 7",
    "ATOM CA SER Y 'Left arm' ? 3 ? 0 30.0 0 . 1 7 # end of model",
    "ATOM CA ALA X 'Left arm' 66 1 A 100 100 100 . 1 8", "#",
  ].join("\n");
  const parsed = parse(source);
  assert.equal(parsed.format, "mmCIF");
  assert.equal(parsed.model, "7");
  assert.deepEqual(parsed.chains.map((chain) => [chain.id, chain.author]), [["X", "Left arm"], ["Y", "Left arm"]]);
  assert.deepEqual(parsed.chains.map(({ residues }) => residues.map((row) => row.id)), [["66A", "67"], ["3"]]);
  assert.deepEqual(parsed.chains[0].residues[0].xyz, [1, 0, 0]);
});

test("text with invalid or incomplete native coordinate records is rejected", () => {
  assert.throws(() => parse("hello"), /PDB or mmCIF/);
  assert.throws(() => parse("data_fixture\n" + cifHeader + "\nATOM CA ALA A"), /Incomplete row/);
  assert.throws(() => parse("data_fixture\n" + cifHeader +
    "\nATOM CA ALA A A 1 1 ? ? 0 0 . 1 1"), /Invalid coordinate/);
  assert.throws(() => parse([pdbAtom(), pdbAtom({ serial: 2 })].join("\n")), /Duplicate Cα/);
});

const points = [[0, 0, 0], [1, 0, 0], [0, 1.5, 0], [0, 0, 2], [1, 1, 1]];
const aminoAcids = ["ALA", "GLY", "SER", "VAL", "THR"];
const residues = (positions, start = 1, names = aminoAcids) => positions.map((xyz, i) =>
  ({ id: String(start + i), name: names[i], canonical: names[i], xyz }));

test("a rotated and translated reference fits exactly with renumbered residues", () => {
  const a = residues(points);
  const b = residues(points.map(([x, y, z]) => [12 - y, x - 9, z + 3]), 98);
  const known = compare(a, b, "sequence");
  assert.deepEqual(known.coverage, [1, 1]);
  assert.equal(known.residues[0].residue, "1");
  assert.equal(known.residues[0].comparison_residue, "98");
  assert.ok(known.rmsd_nm < 1e-13);
  assert.ok(known.max_shift_nm < 1e-13);
  assert.throws(() => compare(a, b, "residue"), /three matching/);
});

test("sequence mode preserves gaps and excludes amino-acid substitutions from the fit", () => {
  const a = residues(points);
  const b = residues(points, 101);
  b[1] = { ...b[1], name: "TYR", canonical: "TYR" };
  b.splice(3, 0, { id: "103A", name: "CYS", canonical: "CYS", xyz: [8, 4, 1] });
  const result = compare(a, b, "sequence");
  assert.equal(result.mismatches, 1);
  assert.equal(result.matched_residues, 4);
  assert.deepEqual(result.coverage, [4 / 5, 4 / 6]);
  assert.deepEqual(result.residues.map((row) => row.comparison_residue), ["101", "103", "104", "105"]);
  assert.ok(result.rmsd_nm < 1e-13);
});

test("the fit distinguishes a changed or reflected backbone and rejects collinear samples", () => {
  const a = residues(points);
  const distorted = residues(points.map(([x, y, z], idx) => idx === 4 ? [x + 0.2, y, z] : [x, y, z]));
  const reflected = residues(points.map(([x, y, z]) => [-x, y, z]));
  assert.ok(compare(a, distorted, "residue").rmsd_nm > 0.02);
  assert.ok(compare(a, reflected, "residue").rmsd_nm > 0.2);
  const straight = residues(points.map((_, idx) => [idx, 0, 0]));
  assert.throws(() => compare(straight, straight, "residue"), /non-collinear/);
  const long = Array(2500).fill(a[0]);
  assert.throws(() => compare(long, long, "sequence"), /too long/);
});
