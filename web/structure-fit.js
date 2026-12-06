"use strict";
globalThis.PocketStructureFit = (() => {
  const maxAlignmentCells = 5000000;
  const methods = { sequence: "Sequence alignment", residue: "Residue IDs" };
  const gap = -2;

  function matchIds(reference, comparison) {
    const positions = new Map(comparison.map((residue) => [residue.id, residue]));
    const pairs = [];
    let mismatches = 0;
    for (const residue of reference) {
      const other = positions.get(residue.id);
      if (other?.canonical === residue.canonical) pairs.push([residue, other]);
      else if (other) mismatches++;
    }
    return { pairs, mismatches };
  }

  function alignSequence(reference, comparison) {
    const height = reference.length + 1;
    const width = comparison.length + 1;
    if (height * width > maxAlignmentCells) {
      throw Error("These chains are too long for sequence alignment in the browser. Try pairing by residue ID.");
    }
    const trace = new Uint8Array(height * width);
    let past = new Int32Array(width);
    let line = new Int32Array(width);
    for (let j = 1; j < width; j++) past[j] = gap * j;
    for (let i = 1; i < height; i++) {
      line[0] = gap * i;
      const leftResidue = reference[i - 1].canonical;
      for (let j = 1; j < width; j++) {
        const diagonal = past[j - 1] + (leftResidue === comparison[j - 1].canonical ? 3 : -2);
        const above = past[j] + gap;
        const left = line[j - 1] + gap;
        const direction = diagonal >= above && diagonal >= left ? 0 : above >= left ? 1 : 2;
        trace[i * width + j] = direction;
        line[j] = direction === 0 ? diagonal : direction === 1 ? above : left;
      }
      [past, line] = [line, past];
    }

    const pairs = [];
    let mismatches = 0;
    let i = height - 1, j = width - 1;
    while (i > 0 && j > 0) {
      switch (trace[i * width + j]) {
        case 0: {
          const a = reference[--i], b = comparison[--j];
          if (a.canonical === b.canonical) pairs.push([a, b]);
          else mismatches++;
          break;
        }
        case 1:
          i--;
          break;
        case 2:
          j--;
          break;
      }
    }
    return { pairs: pairs.reverse(), mismatches };
  }

  const diff = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const squaredLength = (a) => a[0] ** 2 + a[1] ** 2 + a[2] ** 2;
  const cross = (a, b) => [
    a[1] * b[2] - a[2] * b[1],
    a[2] * b[0] - a[0] * b[2],
    a[0] * b[1] - a[1] * b[0],
  ];

  function center(points) {
    const sum = [0, 0, 0];
    for (const point of points) {
      for (let axis = 0; axis < 3; axis++) sum[axis] += point[axis];
    }
    return sum.map((value) => value / points.length);
  }

  function requireNoncollinear(points) {
    const origin = points[0];
    let direction = [0, 0, 0];
    for (const point of points) {
      const candidate = diff(point, origin);
      if (squaredLength(candidate) > squaredLength(direction)) direction = candidate;
    }
    const length = squaredLength(direction);
    if (!points.some((point) => squaredLength(cross(direction, diff(point, origin))) > length ** 2 * 1e-16)) {
      throw Error("A 3D fit needs at least three non-collinear matched Cα atoms in each structure.");
    }
  }

  function largestEigenvector(matrix) {
    const vectors = Array.from({ length: 4 }, (_, i) =>
      Array.from({ length: 4 }, (_, j) => Number(i === j)));
    const tolerance = Math.max(...matrix.flat().map(Math.abs)) * 1e-14;
    // Jacobi rotations diagonalize the 4 × 4 symmetric quaternion matrix.
    for (let step = 0; step < 64; step++) {
      let p = 0, q = 1;
      for (let i = 0; i < 4; i++) {
        for (let j = i + 1; j < 4; j++) {
          if (Math.abs(matrix[i][j]) > Math.abs(matrix[p][q])) [p, q] = [i, j];
        }
      }
      const apq = matrix[p][q];
      if (Math.abs(apq) <= tolerance) {
        let best = 0;
        for (let i = 1; i < 4; i++) {
          if (matrix[i][i] > matrix[best][best]) best = i;
        }
        return vectors.map((row) => row[best]);
      }
      const app = matrix[p][p], aqq = matrix[q][q];
      const angle = Math.atan2(2 * apq, aqq - app) / 2;
      const c = Math.cos(angle), s = Math.sin(angle);
      for (let k = 0; k < 4; k++) {
        if (k !== p && k !== q) {
          const a = matrix[k][p], b = matrix[k][q];
          matrix[p][k] = matrix[k][p] = c * a - s * b;
          matrix[q][k] = matrix[k][q] = s * a + c * b;
        }
        const a = vectors[k][p], b = vectors[k][q];
        vectors[k][p] = c * a - s * b;
        vectors[k][q] = s * a + c * b;
      }
      matrix[p][p] = c * c * app - 2 * c * s * apq + s * s * aqq;
      matrix[q][q] = s * s * app + 2 * c * s * apq + c * c * aqq;
      matrix[p][q] = matrix[q][p] = 0;
    }
    throw Error("The backbone fit did not converge.");
  }

  function properRotation(reference, comparison) {
    const covariance = Array.from({ length: 3 }, () => [0, 0, 0]);
    for (let i = 0; i < reference.length; i++) {
      for (let x = 0; x < 3; x++) {
        for (let y = 0; y < 3; y++) covariance[x][y] += comparison[i][x] * reference[i][y];
      }
    }
    const [[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]] = covariance;
    const [w, x, y, z] = largestEigenvector([
      [xx + yy + zz, yz - zy, zx - xz, xy - yx],
      [yz - zy, xx - yy - zz, xy + yx, zx + xz],
      [zx - xz, xy + yx, yy - xx - zz, yz + zy],
      [xy - yx, zx + xz, yz + zy, zz - xx - yy],
    ]);
    return [
      [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
      [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
      [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
    ];
  }

  function compare(reference, comparison, method) {
    if (!Object.hasOwn(methods, method)) throw Error("Select a supported residue matching method.");
    const match = method === "sequence" ? alignSequence : matchIds;
    const { pairs, mismatches } = match(reference, comparison);
    if (pairs.length < 3) throw Error("At least three matching Cα residues are needed. Check the chains or change the matching method.");
    const axes = [0, 1].map((side) => pairs.map((pair) => pair[side].xyz));
    axes.forEach(requireNoncollinear);
    const centered = axes.map((points) => {
      const mean = center(points);
      return points.map((point) => diff(point, mean));
    });
    const rotation = properRotation(...centered);
    const fitted = centered[1].map(([x, y, z]) =>
      rotation.map((row) => row[0] * x + row[1] * y + row[2] * z));
    let sum = 0, maximum = 0;
    const residues = pairs.map(([a, b], index) => {
      const shift = squaredLength(diff(centered[0][index], fitted[index]));
      sum += shift;
      maximum = Math.max(maximum, shift);
      return {
        residue: a.id, name: a.name, comparison_residue: b.id, comparison_name: b.name,
        shift_nm: Math.sqrt(shift),
      };
    });
    return {
      matched_residues: pairs.length,
      observed_ca: [reference.length, comparison.length],
      coverage: [pairs.length / reference.length, pairs.length / comparison.length],
      mismatches,
      mapping: methods[method],
      residues,
      rmsd_nm: Math.sqrt(sum / pairs.length),
      max_shift_nm: Math.sqrt(maximum),
      trace: { reference: centered[0], comparison: fitted, reference_ligand: [], comparison_ligand: [] },
    };
  }

  return { compare };
})();
