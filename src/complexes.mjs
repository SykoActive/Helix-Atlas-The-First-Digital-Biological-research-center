import {snapshots} from './complexes-reference.mjs';

const complexes = [
  {
    id:'1TUP', name:'Human p53 core domain bound to DNA', kind:'protein–DNA',
    proteinChain:'B', nucleicChains:['E','F'], nucleicKind:'DNA', resolutionAngstrom:2.2,
    source:'Cho, Gorina, Jeffrey and Pavletich · PDB 1TUP', sourceUrl:'https://www.rcsb.org/structure/1TUP',
    methodNote:'One p53 core domain and both DNA strands from the deposited asymmetric unit.',
  },
  {
    id:'1URN', name:'Human U1A domain bound to an RNA hairpin', kind:'protein–RNA',
    proteinChain:'A', nucleicChains:['P'], nucleicKind:'RNA', resolutionAngstrom:1.92,
    source:'Oubridge, Ito, Evans, Teo and Nagai · PDB 1URN', sourceUrl:'https://www.rcsb.org/structure/1URN',
    methodNote:'One engineered human U1A domain and its RNA hairpin from the deposited asymmetric unit.',
  },
];

export function complexCatalog() {
  return complexes.map(r => ({...r,nucleicChains:[...r.nucleicChains]}));
}

function readPoints(rows, reference) {
  return rows.split('\n').map(line => {
    const [chain, position, residue, atom, x, y, z, b] = line.split(' ');
    const index = parseInt(position,10);
    return {chain, index, position, residue, atom, x:Number(x), y:Number(y), z:Number(z),
      label:chain+' · '+residue+' '+position, component:chain === reference.proteinChain ? 'protein' : reference.nucleicKind,
      ...(reference.id==='P69905' ? {plddt:Number(b)} : {bFactor:Number(b)}),
    };
  });
}

function traceLinks(points) {
  const links = [];
  for (let i=1; i<points.length; i++) {
    const a=points[i-1], b=points[i];
    if (a.chain === b.chain && b.index === a.index+1) links.push([i-1,i]);
  }
  return links;
}

export function inspectComplex(id='1TUP', cutoff=4) {
  const ref = complexes.find(r => r.id===id);
  if (!ref) throw new RangeError('Choose 1TUP or 1URN for an experimental interface.');
  if (!Number.isFinite(cutoff) || cutoff<2 || cutoff>6) throw new RangeError('Choose an interface distance from 2 to 6 Å.');
  const withFlags=readPoints(snapshots[id].interface, ref);
  const protein=withFlags.filter(a=>a.component==='protein');
  const nucleic=withFlags.filter(a=>a.component!=='protein');
  const points=readPoints(snapshots[id].trace, ref);
  const contacts=[];
  const residuePairs=new Set();
  for (const a of protein) {
    for (const b of nucleic) {
      const distance=Math.hypot(a.x-b.x, a.y-b.y, a.z-b.z);
      if (distance>cutoff) continue;
      residuePairs.add(a.label+'/'+b.label);
      contacts.push({proteinAtomLabel:a.label+' · '+a.atom, nucleicAtomLabel:b.label+' · '+b.atom, distance});
    }
  }
  contacts.sort((a,b)=>a.distance-b.distance);
  for (const row of contacts) row.distance=Number(row.distance.toFixed(3));
  return {...ref,nucleicChains:[...ref.nucleicChains],cutoff,points,links:traceLinks(points),contacts,
    metrics:{tracePoints:points.length,atomContacts:contacts.length,residuePairs:residuePairs.size,resolutionAngstrom:ref.resolutionAngstrom,cutoffAngstrom:cutoff},
    unit:'Å', evidence:'Experimental X-ray structure',sourceFileSha256:snapshots[id].sha256,
    coordinateUrl:'https://files.rcsb.org/view/'+id+'.pdb',
    method:ref.methodNote+' Traces follow protein Cα and nucleotide C4′. Distances join nonhydrogen protein and nucleic-acid atoms within the cutoff. Each row is one atom pair. The calculation uses the deposited coordinates and blank or A alternate positions. Proximity alone does not establish a chemical bond.',
  };
}

export function predictedStructure(id='P69905') {
  if (id!=='P69905') throw new RangeError('Choose P69905 for the archived AlphaFold model.');
  const points=readPoints(snapshots[id].trace, {id,proteinChain:'A'});
  const scores=points.map(p=>p.plddt);
  const sum=scores.reduce((a,b)=>a+b,0);
  return {id, name:'Human hemoglobin subunit alpha', modelId:'AF-P69905-F1',modelFileVersion:6,modelCreatedDate:'2025-08-01',
    points,links:traceLinks(points),unit:'Å',chain:'A',metrics:{residues:points.length,
      meanPlddt:Number((sum/points.length).toFixed(2)),minimumPlddt:Math.min(...scores),maximumPlddt:Math.max(...scores),
      veryHighConfidenceResidues:scores.filter(x=>x>=90).length},
    evidence:'Archived AlphaFold monomer prediction',source:'AlphaFold Protein Structure Database · EMBL-EBI and Google DeepMind',
    sourceUrl:'https://alphafold.ebi.ac.uk/entry/P69905', coordinateUrl:'https://alphafold.ebi.ac.uk/files/AF-P69905-F1-model_v6.pdb',
    license:'CC BY 4.0',licenseUrl:'https://creativecommons.org/licenses/by/4.0/', sourceFileSha256:snapshots[id].sha256,
    method:'Cα trace extracted from published model AF-P69905-F1, file v6. Per-residue pLDDT (0–100) estimates local structural confidence. This single-chain model omits heme and the hemoglobin tetramer.',
  };
}
