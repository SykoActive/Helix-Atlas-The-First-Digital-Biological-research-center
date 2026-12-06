import {exploreCandidates} from './chemistry.mjs';

const mass = n => (12.011*n + 1.008*(2*n+2) + 15.999);
const round = n => Number(n.toFixed(6));
const compare = (a,b) => a.score-b.score || a.massError-b.massError || (a.smiles < b.smiles ? -1 : a.smiles > b.smiles ? 1 : 0);

// Carbon zero is bonded to the hydroxyl oxygen. A new C has exactly one parent.
// Sorting the rooted subtrees gives each constitutional isomer a single key.
function inspect(parents) {
  const children = parents.map(()=>[]);
  parents.forEach((parent,i)=>{ if (parent>=0) children[parent].push(i); });
  function encode(i) {
    const branches = children[i].map(encode).sort();
    const continuation = branches.pop() ?? '';
    return 'C'+branches.map(s=>'('+s+')').join('')+continuation;
  }
  const branchPoints = children.filter((desc,i)=>desc.length+(i===0 ? 0 : 1)>=3).length;
  return {children, branchPoints, smiles:'O'+encode(0)};
}

function depict(parents) {
  const {children} = inspect(parents);
  const atoms = [{element:'O',x:0,y:0}], bonds = [];
  let nextLeaf = 0;
  function place(i,depth) {
    const ys = children[i].map(child=>place(child,depth+1));
    const y = ys.length ? ys.reduce((sum,v)=>sum+v,0)/ys.length : nextLeaf++;
    atoms[i+1] = {element:'C',x:depth*1.3,y:y*1.3};
    bonds.push({from:parents[i]+1,to:i+1,order:1});
    return y;
  }
  atoms[0].y = place(0,1)*1.3;
  return {atoms,bonds};
}

export function generateAlcoholCandidates({targetMass=100,tolerance=10,limit=5,targetBranches=1,branchWeight=1,budget=32}={}) {
  if (!Number.isFinite(targetMass)||targetMass<=0||targetMass>1000) throw Error('Target molar mass must be greater than zero and at most 1000 g/mol.');
  if (!Number.isFinite(tolerance)||tolerance<0||tolerance>1000) throw Error('Mass tolerance must be between 0 and 1000 g/mol.');
  if (!Number.isInteger(limit)||limit<1||limit>10) throw Error('Choose one to ten results.');
  if (!Number.isInteger(targetBranches)||targetBranches<0||targetBranches>3) throw Error('Choose zero to three carbon branch points.');
  if (!Number.isFinite(branchWeight)||branchWeight<0||branchWeight>10) throw Error('Branch weight must be between zero and ten.');
  if (!Number.isInteger(budget)||budget<1||budget>200) throw Error('Choose one to 200 graph expansions.');

  const visited = new Map(), frontier = [];
  function add(parents,parentSmiles) {
    const {children,branchPoints,smiles} = inspect(parents);
    if (visited.has(smiles)) return;
    const n = parents.length, molarMass = round(mass(n)), massError = round(Math.abs(molarMass-targetMass));
    const row = {smiles,name:smiles,formula:'C'+(n===1?'':n)+'H'+(2*n+2)+'O',carbonCount:n,branchPoints,molarMass,massError,
      withinTolerance:massError<=tolerance, score:round(massError/14.027+branchWeight*Math.abs(branchPoints-targetBranches))};
    const entry = {row,parents,children,parentSmiles};
    visited.set(smiles,entry);
    if (n<8) frontier.push(entry);
  }
  add([-1],null);
  let expanded = 0;
  while (frontier.length && expanded<budget) {
    frontier.sort((a,b)=>compare(a.row,b.row));
    const current = frontier.shift();
    expanded++;
    for (let i=0;i<current.parents.length;i++) {
      // Each carbon already has one bond to its parent carbon or the oxygen.
      if (current.children[i].length<3) add([...current.parents,i],current.row.smiles);
    }
  }
  const ranked = Array.from(visited.values()).sort((a,b)=>compare(a.row,b.row));
  const winner = ranked[0], iterations = [];
  for (let step=winner;step;step=visited.get(step.parentSmiles)) iterations.unshift({...step.row});
  return {mode:'branched',targetMass,tolerance,targetBranches,branchWeight,budget,expanded,totalCandidates:ranked.length,
    exhaustive:frontier.length===0,matches:ranked.filter(e=>e.row.withinTolerance).length,
    best:{...winner.row,...depict(winner.parents)},candidates:ranked.slice(0,limit).map(e=>e.row),iterations,
    method:'Best-first growth from methanol, adding one carbon to an available valence. Score = absolute molar-mass error / (14.027 g/mol) + branch weight × absolute carbon-branch-count error. Lower is better.',
    domain:'Neutral, saturated, acyclic monohydric alcohols containing one to eight carbons. A branch point has at least three carbon neighbors. Hydroxyl position distinguishes structures. Stereochemical variants share one graph.'};
}

export function searchAlcohols({mode='linear',...settings}={}) {
  if (mode==='branched') return generateAlcoholCandidates(settings);
  if (mode!=='linear') throw Error('Choose linear or branched alcohol search.');
  if (['targetBranches','branchWeight','budget'].some(key=>Object.hasOwn(settings,key))) throw Error('Branch settings apply to the branched graph search.');
  return exploreCandidates(settings);
}
