// Short invented teaching molecules. No biological origin or experimental structure is implied.
const examples = [
  {id:'hairpin', name:'GC hairpin', sequence:'GGGAAACCC', description:'Three GC pairs can surround an AAA loop.'},
  {id:'wobble', name:'Wobble comparison', sequence:'GGGAAAUUU', description:'Compare the pairing pattern with and without GU wobble.'},
  {id:'two-loops', name:'Two stem loops', sequence:'GGAAACCACCAAAGG', description:'Inspect nested and independent pair choices along a longer strand.'},
  {id:'ties', name:'Alternative registers', sequence:'GGGAAACCCC', description:'An extra cytosine allows several equally scored pairing patterns.'},
];
export function rnaCatalog() { return examples.map(r => ({...r})); }

export function foldTeachingRna({id = 'hairpin', allowWobble = false} = {}) {
  const reference = examples.find(r => r.id === id);
  if (!reference) throw new Error('Choose a teaching RNA from the catalog.');
  if (typeof allowWobble !== 'boolean') throw new Error('Set allowWobble to true or false.');
  const {sequence} = reference, n = sequence.length;
  const pairTypes = new Set(['AU','UA','GC','CG']);
  if (allowWobble) {pairTypes.add('GU'); pairTypes.add('UG');}
  // Right endpoint is either unpaired or has exactly one left partner. These alternatives
  // are disjoint, so summing the products of optimal subinterval counts counts distinct folds.
  const matrix = init => Array.from({length:n},()=>Array(n).fill(init));
  const scores = matrix(0), ways = matrix(1), partners = matrix(-1);
  const score = (i,j) => i > j ? 0 : scores[i][j];
  const count = (i,j) => i > j ? 1 : ways[i][j];
  for (let span = 1; span < n; span++) {
    for (let left = 0; left + span < n; left++) {
      const right = left + span;
      let best = score(left,right-1), optima = count(left,right-1), partner = -1;
      for (let k = left; k + 4 <= right; k++) {
        if (!pairTypes.has(sequence[k]+sequence[right])) continue;
        const candidate = score(left,k-1) + 1 + score(k+1,right-1);
        if (candidate < best) continue;
        const alternatives = count(left,k-1) * count(k+1,right-1);
        if (candidate === best) optima += alternatives;
        else {best = candidate; optima = alternatives; partner = k;}
      }
      scores[left][right] = best; ways[left][right] = optima; partners[left][right] = partner;
    }
  }
  const dots = Array(n).fill('.'), pairs = [];
  function trace(left,right) {
    if (left >= right) return;
    const k = partners[left][right];
    if (k < 0) { trace(left,right-1); return; }
    dots[k] = '('; dots[right] = ')';
    pairs.push({left:k+1, right:right+1, type:sequence[k]+sequence[right]});
    trace(left,k-1); trace(k+1,right-1);
  }
  trace(0,n-1);
  pairs.sort((a,b)=>a.left-b.left);
  return { ...reference, allowWobble, length:n, minimumLoop:3, pairCount:scores[0][n-1],
    optimalStructures:ways[0][n-1], dotBracket:dots.join(''), pairs,
    allowedPairs:allowWobble ? ['AU','GC','GU'] : ['AU','GC'], evidence:'Computational secondary-structure prediction on a synthetic teaching sequence.',
    method:'Nussinov-style maximum-pair dynamic programming. Each noncrossing allowed pair scores one. At least three intervening bases separate paired positions. Pair positions start at one.',
    tieRule:'Among optimal alternatives, leave the rightmost base unpaired when possible, then prefer its leftmost partner.',
    limitations:'The score omits folding free energy, stacking, ions, concentration, kinetics, and pseudoknots. Equal pair counts can describe distinct folds.',
    sourceUrl:'https://doi.org/10.1073/pnas.77.11.6309' };
}
