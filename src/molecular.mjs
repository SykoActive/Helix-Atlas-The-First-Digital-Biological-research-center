import { ubiquitinRows } from './molecular-reference.mjs';

const aminoAcids = {
  ALA: 'A', ARG: 'R', ASN: 'N', ASP: 'D', CYS: 'C',
  GLN: 'Q', GLU: 'E', GLY: 'G', HIS: 'H', ILE: 'I',
  LEU: 'L', LYS: 'K', MET: 'M', PHE: 'F', PRO: 'P',
  SER: 'S', THR: 'T', TRP: 'W', TYR: 'Y', VAL: 'V',
};

const pdbUrl = 'https://www.rcsb.org/structure/1UBQ';
const sequenceMethod = 'Counts include every symbol in the reference sequence. Shannon entropy uses base-2 logarithms. Repeated words include overlapping occurrences and report one-based start positions.';
const betaSegments = [[1, 7], [10, 17], [40, 45], [48, 50], [64, 72]];
function secondaryStructure(index) {
  if (index >= 23 && index <= 34) return 'alpha helix';
  if (index >= 56 && index <= 59) return '3-10 helix';
  if (betaSegments.some(([start, end]) => index >= start && index <= end)) return 'beta strand';
  return 'coil';
}

const backbone = ubiquitinRows.trim().split('\n').map((row, i) => {
  const [residue, ...values] = row.trim().split(/\s+/);
  const [x, y, z, bFactor] = values.map(Number);
  const index = i + 1;
  return {
    index, residue, label: residue + ' ' + index, chain: 'A', letter: aminoAcids[residue],
    x, y, z, bFactor, secondaryStructure: secondaryStructure(index),
  };
});

const catalog = [
  {
    id: 'ubiquitin', name: 'Human ubiquitin', kind: 'protein',
    description: 'A 76-residue protein from the human erythrocyte. The 1UBQ crystal structure supplies its sequence, backbone coordinates and displacement factors.',
    sourceUrl: pdbUrl, source: 'Vijay-Kumar, Bugg and Cook, 1987 · PDB 1UBQ',
    sequence: backbone.map(point => point.letter).join(''),
  },
  {
    id: 'dna-demo', name: 'DNA composition standard', kind: 'DNA',
    description: 'A short, synthetic sequence for studying base composition and repeated words.',
    sourceUrl: null, source: 'Helix Atlas educational sequence', sequence: 'ACTGACCTGACTAGGC',
  },
  {
    id: 'rna-demo', name: 'RNA composition standard', kind: 'RNA',
    description: 'A short, synthetic sequence for comparing RNA base frequencies.',
    sourceUrl: null, source: 'Helix Atlas educational sequence', sequence: 'AUGCUACGUUACGCUA',
  },
];

export function referenceCatalog() {
  return catalog.map(({ sequence, ...entry }) => ({ ...entry, length: sequence.length }));
}

function round(value, digits = 5) {
  return Number(value.toFixed(digits));
}

function average(values) {
  return values.reduce((sum, value) => sum + value, 0) / values.length;
}

export function analyzeSequence(id = 'ubiquitin') {
  const reference = catalog.find(entry => entry.id === id);
  if (!reference) throw new RangeError('Choose a sequence from the reference catalog.');
  const { sequence, kind } = reference;
  const length = sequence.length;
  const alphabet = kind === 'protein' ? 'ACDEFGHIKLMNPQRSTVWY' : (kind === 'DNA' ? 'ACGT' : 'ACGU');
  const counts = Object.fromEntries([...alphabet].map(symbol => [symbol, 0]));
  for (const symbol of sequence) counts[symbol] += 1;
  const composition = Object.entries(counts).map(([symbol, count]) => ({
    symbol, count, percent: round(100 * count / length, 2),
  }));
  const observed = composition.filter(row => row.count);
  const entropyBits = -observed.reduce((sum, { count }) => {
    const frequency = count / length;
    return sum + frequency * Math.log2(frequency);
  }, 0);
  const occurrences = new Map();
  const wordLength = kind === 'protein' ? 2 : 3;
  for (let start = 0; start <= length - wordLength; start++) {
    const word = sequence.slice(start, start + wordLength);
    if (!occurrences.has(word)) occurrences.set(word, []);
    occurrences.get(word).push(start + 1);
  }
  const repeatedWords = [...occurrences].filter(([, positions]) => positions.length > 1)
    .map(([word, positions]) => ({ word, count: positions.length, positions }))
    .sort((a, b) => b.count - a.count || a.word.localeCompare(b.word, 'en'));
  const metrics = { length, distinctSymbols: observed.length, entropyBits: round(entropyBits) };
  if (kind !== 'protein') metrics.gcPercent = round(100 * (counts.G + counts.C) / length, 2);
  return { ...reference, length, composition, repeatedWords, metrics, method: sequenceMethod, evidence: kind === 'protein' ? 'Deposited sequence' : 'Synthetic teaching reference' };
}

function requireUbiquitin(id) {
  if (id !== 'ubiquitin') throw new RangeError('Select human ubiquitin for the backbone and dynamics experiments.');
}

export function getStructure(id = 'ubiquitin') {
  requireUbiquitin(id);
  const points = backbone.map(point => ({ ...point }));
  const center = {};
  for (const axis of ['x', 'y', 'z']) center[axis] = average(points.map(point => point[axis]));
  const squaredDistances = points.map(point => (point.x - center.x) ** 2 + (point.y - center.y) ** 2 + (point.z - center.z) ** 2);
  return {
    id, name: 'Human ubiquitin', pdbId: '1UBQ', chain: 'A', unit: 'Å',
    points, links: points.slice(1).map((_, i) => [i, i + 1]),
    center, metrics: { residues: points.length, resolutionAngstrom: 1.8, caRadiusOfGyrationAngstrom: round(Math.sqrt(average(squaredDistances))) },
    method: 'C-alpha backbone trace of chain A. Lines join successive residues. Secondary structure assignments come from the PDB HELIX and SHEET records. The radius of gyration uses equal-weight C-alpha atoms.',
    evidence: 'Experimental X-ray structure', source: catalog[0].source, sourceUrl: pdbUrl,
    coordinateUrl: 'https://files.rcsb.org/view/1UBQ.pdb',
  };
}

// Cholesky gives the norm of column i of L^-1 as sqrt(A^-1[i,i]).
// The graph is connected for every supported cutoff. We add J/n to make the
// Laplacian positive definite, then subtract J/n to remove global translation.
function covarianceDiagonal(neighbors) {
  const n = neighbors.length;
  const lower = Array.from({ length: n }, () => new Float64Array(n));
  for (let i = 0; i < n; i++) {
    for (let j = 0; j <= i; j++) {
      let value = i === j ? neighbors[i].length : (neighbors[i].includes(j) ? -1 : 0);
      value += 1 / n;
      for (let k = 0; k < j; k++) value -= lower[i][k] * lower[j][k];
      lower[i][j] = i === j ? Math.sqrt(value) : value / lower[j][j];
    }
  }
  return neighbors.map((_, column) => {
    const solution = new Float64Array(n);
    let normSquared = 0;
    for (let i = column; i < n; i++) {
      let value = i === column ? 1 : 0;
      for (let j = column; j < i; j++) value -= lower[i][j] * solution[j];
      solution[i] = value / lower[i][i];
      normSquared += solution[i] ** 2;
    }
    return normSquared - 1 / n;
  });
}

function correlation(first, second) {
  const meanFirst = average(first);
  const meanSecond = average(second);
  let product = 0, squaresFirst = 0, squaresSecond = 0;
  for (let i = 0; i < first.length; i++) {
    const a = first[i] - meanFirst, b = second[i] - meanSecond;
    product += a * b;
    squaresFirst += a * a;
    squaresSecond += b * b;
  }
  return product / Math.sqrt(squaresFirst * squaresSecond);
}

function relaxBackbone(neighbors) {
  // Shift the C-terminal bead by 1 Å along the deposited X direction; remove
  // the center-of-mass shift, then integrate du/dt = -K u with forward Euler.
  const dt = 0.5 / Math.max(...neighbors.map(row => row.length));
  const n = neighbors.length;
  let shifts = backbone.map((_, i) => (i === n - 1 ? 1 : 0) - 1 / n);
  const frames = [];
  for (let step = 0; step <= 120; step++) {
    if (step % 5 === 0) {
      frames.push({
        step, time: round(step * dt), rmsd: round(Math.sqrt(average(shifts.map(x => x * x))), 7),
        points: backbone.map(({ index, label, x, y, z }, i) => ({ index, label, x: round(x + shifts[i]), y, z })),
      });
    }
    const next = shifts.map((value, i) => {
      let force = 0;
      for (const j of neighbors[i]) force += shifts[j] - value;
      return value + dt * force;
    });
    shifts = next;
  }
  return { frames, dt };
}

export function analyzeDynamics(id = 'ubiquitin', options = {}) {
  requireUbiquitin(id);
  const cutoff = options.cutoff ?? options.cutoffAngstrom ?? 7;
  if (!Number.isFinite(cutoff) || cutoff < 6 || cutoff > 12) throw new RangeError('Choose a contact radius from 6 to 12 Å.');
  const neighbors = backbone.map(() => []);
  for (let i = 0; i < backbone.length; i++) {
    const a = backbone[i];
    for (let j = 0; j < i; j++) {
      const b = backbone[j];
      if (Math.hypot(a.x-b.x, a.y-b.y, a.z-b.z) <= cutoff) {
        neighbors[i].push(j);
        neighbors[j].push(i);
      }
    }
  }
  const variance = covarianceDiagonal(neighbors);
  const meanVariance = average(variance);
  const bFactors = backbone.map(point => point.bFactor);
  const meanB = average(bFactors);
  const { frames, dt } = relaxBackbone(neighbors);
  return {
    id, cutoff, unit: 'relative mean-square fluctuation', sourceUrl: pdbUrl,
    points: backbone.map(({ index, label, bFactor }, i) => ({
      index, label, value: round(variance[i] / meanVariance), observedRelativeB: round(bFactor / meanB),
      bFactor, contacts: neighbors[i].length,
    })),
    frames, metrics: {
      residues: backbone.length, contacts: neighbors.reduce((sum, row) => sum + row.length, 0) / 2,
      cutoffAngstrom: cutoff, pearsonWithBFactor: round(correlation(variance, bFactors)), frames: frames.length,
    },
    evidence: 'Coarse-grained harmonic model',
    method: 'Uniform springs connect C-alpha pairs within the chosen radius. The normalized diagonal of the Kirchhoff pseudoinverse estimates relative equilibrium mean-square fluctuations. The measured C-alpha B factors also reflect crystal packing, disorder and refinement.',
    dynamicsMethodUrl: 'https://doi.org/10.1016/S1359-0278(97)00024-2',
    trajectoryMethod: 'A 1 Å displacement of Gly76 along the crystal X axis is centered then relaxed with du/dt = −K u. Each frame spans five Euler steps. RMSD is measured from the deposited coordinates. Time is dimensionless. This deterministic relaxation describes one imposed perturbation.',
    timeUnit: 'model time', trajectoryUnit: 'Å', timeStep: dt,
  };
}
