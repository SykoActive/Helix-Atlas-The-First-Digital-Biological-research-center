// U.S. Coast Guard, CHRIS Hazardous Chemical Data (June 1999), data sheet §9.3.
// Normal boiling point at 1 atm, in kelvins at the precision printed on each sheet.
// These handbook entries provide no numerical measurement uncertainty.
const alcoholReference = [
  ['Methanol', 337.7, 'MAL'], ['Ethanol', 351.5, 'EAL'],
  ['1-Propanol', 370.4, 'PAL'], ['1-Butanol', 390.9, 'BAN'],
  ['1-Pentanol', 411.1, 'AAN'], ['1-Hexanol', 430.3, 'HXN'],
  ['1-Heptanol', 449, 'HTN'], ['1-Octanol', 468, 'OTA'],
  ['1-Nonanol', 486, 'NNN'], ['1-Decanol', 503, 'DAN'],
];

const atomicMass = { C: 12.011, H: 1.008, N: 14.007, O: 15.999 };
const normalValence = { C: 4, N: 3, O: 2 };
const rounded = (value, places = 3) => Number(value.toFixed(places));
const mean = (values) => values.reduce((sum, value) => sum + value, 0) / values.length;
const pubChem = cid => `https://pubchem.ncbi.nlm.nih.gov/compound/${cid}`;

function makeAlcohol(carbonCount) {
  const [name, boilingPointK, sheetCode] = alcoholReference[carbonCount - 1];
  const atoms = Array.from({ length: carbonCount + 1 }, (_, index) =>
    [index === carbonCount ? 'O' : 'C', rounded(index * 1.29904), index % 2 === 0 ? 0 : 0.75]);
  const bonds = atoms.slice(1).map((_, index) => [index, index + 1, 1]);
  return { id: name.toLowerCase(), name, smiles: 'C'.repeat(carbonCount) + 'O', atoms, bonds,
    boilingPointK, referenceSpreadK: null, sourceUrl: `https://cameochemicals.noaa.gov/chris/${sheetCode}.pdf`, modelEligible: true };
}

// Kekulé graphs use alternating single/double bonds. Coordinates are 2D depictions, with implicit H.
const ring = [['C', 1.5, 0], ['C', 0.75, 1.299], ['C', -0.75, 1.299], ['C', -1.5, 0], ['C', -0.75, -1.299], ['C', 0.75, -1.299]];
const ringBonds = [[0, 1, 2], [1, 2, 1], [2, 3, 2], [3, 4, 1], [4, 5, 2], [5, 0, 1]];
const extraStructures = [
  { id: 'aspirin', name: 'Aspirin', smiles: 'CC(=O)Oc1ccccc1C(=O)O', sourceUrl: pubChem(2244),
    atoms: [...ring, ['O', 3, 0], ['C', 3.75, -1.299], ['O', 3, -2.598], ['C', 5.25, -1.299], ['C', 1.5, 2.598], ['O', 3, 2.598], ['O', 0.75, 3.897]],
    bonds: [...ringBonds, [0, 6, 1], [6, 7, 1], [7, 8, 2], [7, 9, 1], [1, 10, 1], [10, 11, 2], [10, 12, 1]] },
  { id: 'acetaminophen', name: 'Acetaminophen', smiles: 'CC(=O)Nc1ccc(O)cc1', sourceUrl: pubChem(1983),
    atoms: [...ring, ['N', 3, 0], ['C', 3.75, 1.299], ['O', 3, 2.598], ['C', 5.25, 1.299], ['O', -3, 0]],
    bonds: [...ringBonds, [0, 6, 1], [6, 7, 1], [7, 8, 2], [7, 9, 1], [3, 10, 1]] },
  { id: 'glycine', name: 'Glycine', smiles: 'NCC(=O)O', sourceUrl: pubChem(750),
    atoms: [['N', 0, 0], ['C', 1.299, 0.75], ['C', 2.598, 0], ['O', 2.598, -1.5], ['O', 3.897, 0.75]],
    bonds: [[0, 1, 1], [1, 2, 1], [2, 3, 2], [2, 4, 1]] },
  { id: 'glycerol', name: 'Glycerol', smiles: 'OCC(O)CO', sourceUrl: pubChem(753),
    atoms: [['O', -1.299, 0.75], ['C', 0, 0], ['C', 1.299, 0.75], ['O', 1.299, 2.25], ['C', 2.598, 0], ['O', 3.897, 0.75]],
    bonds: [[0, 1, 1], [1, 2, 1], [2, 3, 1], [2, 4, 1], [4, 5, 1]] },
];

const library = [...alcoholReference.map((_, i) => makeAlcohol(i + 1)), ...extraStructures];
const byKey = new Map();
for (const item of library) {
  byKey.set(item.id, item);
  byKey.set(item.smiles, item);
  if (item.modelEligible) byKey.set('O' + 'C'.repeat(item.atoms.length - 1), item);
}
byKey.set('paracetamol', byKey.get('acetaminophen'));

function resolve(value) {
  if (typeof value !== 'string') throw new Error('Choose a compound from the reference library.');
  const key = value.trim();
  // SMILES are case-sensitive; names are not. Lowercased names always contain letters beyond C/N/O.
  const record = byKey.get(key) || byKey.get(key.toLowerCase());
  if (!record) throw new Error('Unknown reference compound. Use a library ID, name, or listed SMILES.');
  return record;
}

function descriptors(record) {
  const neighbors = record.atoms.map(() => []);
  for (const [a, b, order] of record.bonds) {
    neighbors[a].push([b, order]);
    neighbors[b].push([a, order]);
  }
  const count = { C: 0, H: 0, N: 0, O: 0 };
  let hydrogenBondDonors = 0;
  let hydrogenBondAcceptors = 0;
  for (const [index, [element]] of record.atoms.entries()) {
    count[element]++;
    const hydrogenCount = normalValence[element] - neighbors[index].reduce((sum, [, order]) => sum + order, 0);
    count.H += hydrogenCount;
    if (element === 'O' || element === 'N') {
      if (hydrogenCount > 0) hydrogenBondDonors++;
      const joinsCarbonyl = neighbors[index].some(([other, order]) => order === 1 && record.atoms[other][0] === 'C' &&
        neighbors[other].some(([next, nextOrder]) => nextOrder === 2 && record.atoms[next][0] === 'O'));
      const isAmideN = element === 'N' && joinsCarbonyl;
      const isAcidOH = element === 'O' && hydrogenCount === 1 && joinsCarbonyl;
      if (!isAmideN && !isAcidOH) hydrogenBondAcceptors++;
    }
  }
  const formula = Object.entries(count).filter(([, n]) => n > 0).map(([symbol, n]) => symbol + (n === 1 ? '' : n)).join('');
  const molarMass = rounded(Object.entries(count).reduce((sum, [symbol, n]) => sum + atomicMass[symbol] * n, 0));
  return { id: record.id, name: record.name, smiles: record.smiles, formula, molarMass,
    heavyAtoms: record.atoms.length, hydrogenBondDonors, hydrogenBondAcceptors, carbonCount: count.C,
    boilingPointK: record.boilingPointK ?? null, referenceSpreadK: record.referenceSpreadK ?? null,
    sourceUrl: record.sourceUrl, modelEligible: record.modelEligible === true };
}

export function listCompounds() { return library.map(descriptors); }

export function describeCompound(id) {
  const record = resolve(id);
  return { ...descriptors(record), atoms: record.atoms.map(([element, x, y]) => ({ element, x, y, z: 0 })),
    bonds: record.bonds.map(([from, to, order]) => ({ from, to, order })),
    coordinateType: '2D depiction with implicit hydrogens and zero-based bond indices.',
    method: 'Neutral graph valences determine the formula and average molar mass in g/mol. The acceptor count excludes amide nitrogen and acid hydroxyl.' };
}

const csvColumns = ['id', 'name', 'smiles', 'formula', 'molarMass', 'heavyAtoms', 'hydrogenBondDonors', 'hydrogenBondAcceptors', 'carbonCount', 'boilingPointK', 'referenceSpreadK', 'sourceUrl'];
function csv(rows) {
  const escape = value => /[",\r\n]/.test(value) ? `"${value.replace(/"/g, '""')}"` : value;
  const values = rows.map(row => csvColumns.map(key => escape(String(row[key] ?? ''))).join(','));
  return [csvColumns.join(','), ...values].join('\n') + '\n';
}

function sdf(record) {
  const cols = n => String(n).padStart(3);
  const coord = value => value.toFixed(4).padStart(10);
  const lines = [record.name, '  HelixLab              2D', 'Neutral reference graph in two dimensions',
    `${cols(record.atoms.length)}${cols(record.bonds.length)}  0  0  0  0            999 V2000`];
  for (const [element, x, y] of record.atoms) lines.push(`${coord(x)}${coord(y)}${coord(0)} ${element.padEnd(3)} 0  0  0  0  0  0  0  0  0  0  0  0`);
  for (const [a, b, order] of record.bonds) lines.push(`${cols(a + 1)}${cols(b + 1)}${cols(order)}  0  0  0  0`);
  lines.push('M  END', '>  <ID>', record.id, '', '>  <SOURCE>', record.sourceUrl, '', '$$$$', '');
  return lines.join('\n');
}

export function convertCompound(id, format = 'sdf') {
  const record = resolve(id);
  switch (format) {
    case 'sdf': return sdf(record);
    case 'mol': return sdf(record).split('M  END')[0] + 'M  END\n';
    case 'smi': case 'smiles': return record.smiles;
    case 'json': return JSON.stringify(describeCompound(record.id), null, 2);
    case 'csv': return csv([descriptors(record)]);
    default: throw new Error('Choose SMILES, SDF, MOL, CSV, or JSON as the output format.');
  }
}

// Compare labelled graphs independently of the SDF atom order and coordinate layout.
// An all-carbon six-cycle with alternating single/double bonds has two equivalent Kekulé forms.
function graphIndex(atoms, bonds) {
  const n = atoms.length, matrix = Array.from({ length: n }, () => Array(n).fill(0));
  for (const [a, b, order] of bonds) {
    if (!Number.isInteger(a) || !Number.isInteger(b) || a < 0 || b < 0 || a >= n || b >= n || a === b ||
        matrix[a][b] || ![1, 2, 3, 4].includes(order)) throw new Error('Unsupported molecular bond record.');
    matrix[a][b] = matrix[b][a] = order;
  }
  function markRing(path) {
    if (path.length === 6) {
      const cycle = path.map((a, i) => matrix[a][path[(i + 1) % 6]]);
      const alternating = cycle.every((order, i) => (order === 1 || order === 2) && order !== cycle[(i + 1) % 6]);
      if (alternating) path.forEach((a, i) => { const b = path[(i + 1) % 6]; matrix[a][b] = matrix[b][a] = 4; });
      return;
    }
    const last = path[path.length - 1];
    for (let next = path[0] + 1; next < n; next++) {
      if (atoms[next] === 'C' && matrix[last][next] && !path.includes(next)) markRing([...path, next]);
    }
  }
  for (let i = 0; i < n; i++) if (atoms[i] === 'C') markRing([i]);
  const signatures = atoms.map((symbol, i) => symbol + '|' + matrix[i].map((order, j) => order ? atoms[j] + order : '').filter(Boolean).sort().join(','));
  return { matrix, signatures };
}

function sameGraph(left, right) {
  const n = left.signatures.length, candidates = left.signatures.map(s => []);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
    if (left.signatures[i] === right.signatures[j]) candidates[i].push(j);
  }
  if (candidates.some(set => !set.length)) return false;
  const order = Array.from({length:n}, (_, i) => i).sort((a, b) => candidates[a].length - candidates[b].length);
  const map = Array(n).fill(-1), used = new Set();
  function match(depth) {
    if (depth === n) return true;
    const a = order[depth];
    for (const b of candidates[a]) {
      if (used.has(b) || map.some((mapped, k) => mapped >= 0 && left.matrix[a][k] !== right.matrix[b][mapped])) continue;
      used.add(b); map[a] = b;
      if (match(depth + 1)) return true;
      used.delete(b); map[a] = -1;
    }
    return false;
  }
  return match(0);
}

function matchReferenceGraph(elements, bonds) {
  if (elements.length < 2 || elements.length > 13 || bonds.length > 13 || elements.some(e => !['C','N','O'].includes(e))) {
    throw new Error('The drawing falls outside the curated reference library.');
  }
  const inputGraph = graphIndex(elements, bonds);
  const result = library.find(record => record.atoms.length === elements.length && record.bonds.length === bonds.length &&
    sameGraph(inputGraph, graphIndex(record.atoms.map(a => a[0]), record.bonds)));
  if (!result) throw new Error('No matching neutral molecular graph in the reference library.');
  return result;
}

function readMol(input) {
  const lines = input.replace(/\r\n?/g, '\n').split('\n'), counts = lines[3] ?? '';
  if (!counts.endsWith('V2000')) throw new Error('Use a single MDL V2000 structure record.');
  const n = Number(counts.slice(0,3)), m = Number(counts.slice(3,6));
  if (!Number.isInteger(n) || n < 2 || n > 13 || !Number.isInteger(m) || m < 1 || m > 13) throw new Error('Unsupported reference graph size.');
  const atoms = lines.slice(4, 4+n).map(line => {
    const fields = line.trim().split(/\s+/);
    if (fields.length < 4 || fields.slice(0,3).some(v => !Number.isFinite(Number(v))) ||
        fields.slice(4).some(v => Number(v) !== 0)) throw new Error('Use a neutral heavy-atom record with default atom properties.');
    return fields[3];
  });
  const bonds = lines.slice(4+n, 4+n+m).map(line => {
    if (line.slice(9).trim().split(/\s+/).some(v => Number(v) !== 0)) throw new Error('Use ordinary bonds with default bond properties.');
    return [Number(line.slice(0,3)) - 1, Number(line.slice(3,6)) - 1, Number(line.slice(6,9))];
  });
  const tail = lines.slice(4+n+m), firstSeparator = tail.indexOf('$$$$');
  if (atoms.length !== n || bonds.length !== m || tail[0]?.trim() !== 'M  END' ||
      (firstSeparator >= 0 && tail.slice(firstSeparator + 1).some(line => line.trim()))) throw new Error('Use one unmodified V2000 structure at a time.');
  return matchReferenceGraph(atoms, bonds);
}

export function convertMoleculeFile(input, inputFormat, outputFormat) {
  if (typeof input !== 'string' || !input.trim() || input.length > 131072) throw new Error('Supply one reference molecule, up to 128 KiB.');
  let record;
  switch (inputFormat) {
    case 'mol': case 'sdf': record = readMol(input); break;
    case 'json': {
      const value = JSON.parse(input);
      if (!Array.isArray(value?.atoms) || !Array.isArray(value?.bonds)) throw new Error('Use a reference JSON graph with atoms and bonds.');
      const allowedAtom = new Set(['element','x','y','z']), allowedBond = new Set(['from','to','order']);
      if (value.atoms.some(a => !a || typeof a !== 'object' || Object.keys(a).some(k => !allowedAtom.has(k))) ||
          value.bonds.some(b => !b || typeof b !== 'object' || Object.keys(b).some(k => !allowedBond.has(k)))) {
        throw new Error('Use the neutral reference JSON atom and bond fields.');
      }
      record = matchReferenceGraph(value.atoms.map(a => a?.element), value.bonds.map(b => [b?.from, b?.to, b?.order]));
      break;
    }
    case 'csv': {
      const data = prepareDataset(input);
      if (data.rows.length !== 1 || data.issues.length) throw new Error('Use a CSV with exactly one valid reference row.');
      record = resolve(data.rows[0].id);
      break;
    }
    case 'smi': case 'smiles': {
      if (/\r|\n/.test(input.trim())) throw new Error('Supply one SMILES record.');
      const smiles = input.trim().split(/\s+/)[0];
      record = resolve(smiles);
      if (smiles !== record.smiles && !(record.modelEligible && smiles === 'O' + 'C'.repeat(record.atoms.length - 1))) {
        throw new Error('Use the SMILES shown for this reference.');
      }
      break;
    }
    default: throw new Error('Choose SMILES, SDF, MOL, CSV, or JSON as the input format.');
  }
  return convertCompound(record.id, outputFormat);
}

// Row-wise CSV intentionally accepts only single-line fields. Unknown records are reported by line.
function fields(line) {
  const values = [];
  let field = '', inQuotes = false, closed = false;
  for (let index = 0; index < line.length; index++) {
    const char = line[index];
    if (inQuotes) {
      if (char !== '"') { field += char; continue; }
      if (line[index + 1] === '"') { field += '"'; index++; continue; }
      inQuotes = false;
      closed = true;
    } else if (char === ',') {
      values.push(field.trim()); field = ''; closed = false;
    } else if (char === '"' && !field && !closed) inQuotes = true;
    else if (char === '"' || (closed && char.trim())) throw new Error('Malformed quoted CSV field.');
    else field += char;
  }
  if (inQuotes) throw new Error('Unclosed quoted CSV field.');
  values.push(field.trim());
  return values;
}

export function prepareDataset(input) {
  if (typeof input !== 'string' || input.length > 131072) throw new Error('Paste up to 128 KiB of compound IDs, listed SMILES, or CSV.');
  const rows = [], issues = [], seen = new Set();
  let headers = null, started = false, duplicates = 0, rejected = 0;
  const lines = input.replace(/^\uFEFF/, '').split(/\r\n|\n|\r/);
  const identity = new Set(['id', 'compoundid', 'compound', 'name', 'smiles']);
  for (const [lineIndex, line] of lines.entries()) {
    if (!line.trim()) continue;
    try {
      const values = fields(line);
      if (!started) {
        started = true;
        const normalized = values.map(v => v.toLowerCase().replace(/[ _-]/g, ''));
        if (normalized.some(v => identity.has(v))) { headers = normalized; continue; }
      }
      if (headers && values.length !== headers.length) throw new Error('Column count differs from the header.');
      let tokens = headers ? values.filter((v, i) => identity.has(headers[i]) && v) : values;
      if (!headers && values.length === 1) tokens = [values[0].split(/\s+/)[0]];
      if (!tokens.length || !tokens[0]) throw new Error('Missing compound identifier.');
      const records = tokens.map(resolve);
      const record = records[0];
      if (records.some(r => r !== record)) throw new Error('Conflicting identifiers in this row.');
      if (seen.has(record.id)) {
        duplicates++; issues.push({line: lineIndex + 1, kind: 'duplicate', message: `Duplicate ${record.name}.`});
      } else {
        seen.add(record.id); rows.push(descriptors(record));
      }
    } catch (error) {
      rejected++; issues.push({line: lineIndex + 1, kind: 'invalid', message: error.message});
    }
  }
  return { rows, issues, summary: { accepted: rows.length, duplicates, rejected, total: rows.length + duplicates + rejected },
    csv: csv(rows), method: 'Resolve identity against the reference library, remove duplicates, and recompute all descriptor columns from the neutral graph.' };
}

function fit(records) {
  const xs = records.map(r => r.atoms.length - 1), ys = records.map(r => r.boilingPointK);
  const centerX = mean(xs), centerY = mean(ys);
  const variance = xs.reduce((sum, x) => sum + (x - centerX) ** 2, 0);
  const covariance = xs.reduce((sum, x, i) => sum + (x - centerX) * (ys[i] - centerY), 0);
  const slope = covariance / variance;
  return { intercept: centerY - slope * centerX, slope, baseline: centerY };
}

export function predictProperty(id, trainingIds) {
  const selected = resolve(id);
  const status = { compoundId: selected.id, property: 'Normal boiling point', unit: 'K',
    method: 'Ordinary least squares with carbon count as the single feature. Each validation compound is held out of its fit. Reference temperatures use USCG CHRIS data sheet section 9.3, which reports no numerical uncertainty.',
    domain: 'Neutral straight-chain 1-alcohols, C1–C10, at standard atmospheric pressure.' };
  if (!selected.modelEligible) return { ...status, status: 'outside-domain', predicted: null, measured: null, validation: null };
  if (trainingIds !== undefined && (!Array.isArray(trainingIds) || trainingIds.length > 128)) throw new Error('Choose a list of up to ten unique reference alcohols.');
  const pool = trainingIds === undefined ? library.filter(r => r.modelEligible) : [...new Set(trainingIds.map(resolve))];
  if (pool.length < 4 || pool.some(r => !r.modelEligible)) throw new Error('Select at least four distinct reference alcohols.');
  const folds = pool.map(held => {
    const train = pool.filter(r => r !== held), fitModel = fit(train);
    const predicted = fitModel.intercept + (held.atoms.length - 1) * fitModel.slope;
    return { compoundId: held.id, observed: held.boilingPointK, predicted, error: predicted - held.boilingPointK,
      baselineError: fitModel.baseline - held.boilingPointK };
  });
  const train = pool.filter(r => r !== selected), model = fit(train);
  const x = selected.atoms.length - 1, counts = train.map(r => r.atoms.length - 1);
  const predicted = rounded(model.intercept + x * model.slope, 2);
  const publicFolds = folds.map(f => ({ compoundId: f.compoundId, observed: f.observed, predicted: rounded(f.predicted, 2), error: rounded(f.error, 2) }));
  return { ...status, status: 'ok', predicted, measured: selected.boilingPointK, referenceSpreadK: selected.referenceSpreadK,
    sourceUrl: selected.sourceUrl, errorK: rounded(predicted - selected.boilingPointK, 2),
    trainingIds: train.map(r => r.id), parameters: { intercept: rounded(model.intercept, 6), slope: rounded(model.slope, 6) },
    extrapolation: x < Math.min(...counts) || x > Math.max(...counts),
    validation: { method: 'Leave-one-compound-out', count: folds.length, mae: rounded(mean(folds.map(f => Math.abs(f.error))), 2),
      rmse: rounded(Math.sqrt(mean(folds.map(f => f.error ** 2))), 2),
      baselineMae: rounded(mean(folds.map(f => Math.abs(f.baselineError))), 2), folds: publicFolds } };
}

export function exploreCandidates({targetMass = 100, tolerance = 10, limit = 5} = {}) {
  if (!Number.isFinite(targetMass) || targetMass <= 0 || targetMass > 1000) throw new Error('Target molar mass must be greater than zero and at most 1000 g/mol.');
  if (!Number.isFinite(tolerance) || tolerance < 0 || tolerance > 1000) throw new Error('Tolerance must be between 0 and 1000 g/mol.');
  if (!Number.isInteger(limit) || limit < 1 || limit > 10) throw new Error('Choose between one and ten ranked candidates.');
  function score(count) {
    const record = descriptors(makeAlcohol(count));
    const massError = rounded(Math.abs(record.molarMass - targetMass));
    return { ...record, massError, withinTolerance: massError <= tolerance };
  }
  let current = score(2);
  const iterations = [{ step: 0, ...current }];
  for (;;) {
    const neighbors = [current.carbonCount - 1, current.carbonCount + 1].filter(c => c >= 1 && c <= alcoholReference.length).map(score);
    neighbors.sort((a, b) => a.massError - b.massError);
    if (neighbors[0].massError >= current.massError) break;
    current = neighbors[0];
    iterations.push({ step: iterations.length, ...current });
  }
  const ranked = alcoholReference.map((_, i) => score(i + 1)).sort((a, b) => a.massError - b.massError || a.carbonCount - b.carbonCount);
  return { objective: 'Minimize absolute molar-mass error in g/mol.', targetMass, tolerance, candidates: ranked.slice(0, limit),
    iterations, best: current, totalCandidates: ranked.length, matches: ranked.filter(r => r.withinTolerance).length,
    method: 'Start at ethanol, grow or shorten the carbon graph one atom at a time, and accept strict improvements. Enumerate the C1–C10 family independently for the ranking. These graphs represent known homologs.' };
}
