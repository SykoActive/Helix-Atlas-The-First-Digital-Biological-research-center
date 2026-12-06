import data from './fold-data.mjs';
import {align,distance,superposition} from './fold-geometry.mjs';

const amino=Object.fromEntries('ALA:A ARG:R ASN:N ASP:D CYS:C GLU:E GLN:Q GLY:G HIS:H ILE:I LEU:L LYS:K MET:M PHE:F PRO:P SER:S THR:T TRP:W TYR:Y VAL:V'.split(' ').map(entry=>entry.split(':').reverse()));
const records=[
  {id:'CA2',name:'Human carbonic anhydrase II',uniprot:'P00918',validationId:'3HS4'},
  {id:'CA1',name:'Human carbonic anhydrase I',uniprot:'P00915',validationId:'1AZM'},
];
export const round=(n,d=3)=>Number(n.toFixed(d));
export const sequenceOf=trace=>trace.map(r=>r.letter).join('');
export function unpackTrace(record) {
  return record.trace.split('\n').map(row=>{
    const [pos,letter,...xyz]=row.split(' ');
    return {pos,letter,xyz:xyz.map(Number)};
  });
}
export function foldCatalog(){
  return records.map(r=>({...r,templateId:'3D0N',secondaryTemplateId:'3MDZ',sourceUrl:'https://www.uniprot.org/uniprotkb/'+r.uniprot+'/entry'}));
}

// Use the largest shared core, by iteration on template-template distances
// only, to bring the second experimental isozyme into the primary frame.
function alignedSecondary(primary,secondary,primaryMap,secondMap){
  let pairs=primaryMap.flatMap((j,i)=>j<0||secondMap[i]<0?[]:[[secondary[secondMap[i]].xyz,primary[j].xyz]]);
  let transform;
  for(const radius of [6,3,Infinity]){
    transform=superposition(pairs.map(p=>p[0]),pairs.map(p=>p[1]));
    if(Number.isFinite(radius)) pairs=pairs.filter(([a,b])=>distance(transform(a),b)<=radius);
  }
  return secondary.map(r=>({...r,xyz:transform(r.xyz)}));
}

function consensusDisplacements(sequence,primary,secondary,mapping,mapping2){
  const moved=alignedSecondary(primary,secondary,mapping,mapping2);
  return mapping.map((j,i)=>{
    const accum=[0,0,0];let sum=0;
    if(j<0) return accum;
    for(let k=Math.max(0,i-2);k<=Math.min(sequence.length-1,i+2);k++){
      const a=primary[mapping[k]],b=moved[mapping2[k]];
      if(!a||!b||Math.abs(mapping[k]-j)!==Math.abs(k-i)) continue;
      const separation=distance(a.xyz,b.xyz);
      if(separation>3) continue;
      // A short moving window avoids abrupt changes at substitutions. Template
      // agreement and local sequence identity determine the contribution.
      const weight=3-Math.abs(k-i);
      const wa=sequence[k]===a.letter?2:1,wb=sequence[k]===b.letter?2:1;
      const blend=wb/(wa+wb);
      for(let c=0;c<3;c++) accum[c]+=(b.xyz[c]-a.xyz[c])*blend*weight;
      sum+=weight;
    }
    return sum?accum.map(v=>v/sum):accum;
  });
}

const xyzOf=a=>[a.x,a.y,a.z];
export function receptorSignature(id,mode,atoms,zinc){
  const text=[id,mode,...atoms.map(a=>[a.index,a.residue,a.name,a.element,...xyzOf(a).map(x=>x.toFixed(3))].join('/')),...xyzOf(zinc).map(x=>x.toFixed(3))].join('|');
  let h=2166136261;
  for(let i=0;i<text.length;i++) h=Math.imul(h^text.charCodeAt(i),16777619);
  return 'fnv1a32-'+(h>>>0).toString(16).padStart(8,'0');
}

function modelPocket(id,mode,rows) {
  const lookup=new Map(rows.map(p=>[p.templatePosition,p]));
  const atoms=[],coordinatingHistidines=[],metalShift=[0,0,0];
  for(const row of data.pocket.atoms.split('\n')){
    const [pos,name,element,...coords]=row.split(' '),p=lookup.get(pos);
    if(!p) continue;
    const sharedSidechain=p.confidenceClass==='identical';
    const sharedAtom=['N','CA','C','O'].includes(name)||(name==='CB'&&p.letter!=='G');
    if(!sharedSidechain&&!sharedAtom) continue;
    const xyz=coords.map(Number),[x,y,z]=xyz.map((v,i)=>round(v+p.shift[i]));
    const a={name,element,residue:p.residue,index:p.index,chain:'A',x,y,z};
    atoms.push(a);
    if(p.letter==='H'&&['NE2','ND1'].includes(name)&&distance(xyz,data.pocket.zinc)<2.5){
      coordinatingHistidines.push(a);
      for(let i=0;i<3;i++) metalShift[i]+=p.shift[i];
    }
  }
  if(coordinatingHistidines.length!==3) throw new Error('The conserved zinc framework could not be assigned.');
  const [x,y,z]=data.pocket.zinc.map((v,i)=>round(v+metalShift[i]/3));
  const zinc={name:'ZN',element:'Zn',x,y,z};
  const near=atoms.filter(a=>distance(xyzOf(a),[x,y,z])<=21);
  return {atoms:near,zinc,coordinatingHistidines,coordinateSignature:receptorSignature(id,mode,near,zinc),
    radiusAngstrom:21,
    method:'Primary-template backbone and conserved side-chain atoms are displaced along the predicted trace. Substituted residues retain shared backbone atoms and Cβ where available. Zinc uses the mean shift of its three conserved histidine donors. The returned pocket contains modeled atoms within 21 Å of zinc.'};
}

function source(id,role,sha256,isSequence=false){
  return {id,role,sha256,url:isSequence?'https://www.uniprot.org/uniprotkb/'+id+'/entry':'https://www.rcsb.org/structure/'+id,
    license:isSequence?'CC BY 4.0 · UniProt Consortium':'CC0 · wwPDB archive',
    licenseUrl:isSequence?'https://creativecommons.org/licenses/by/4.0/':'https://creativecommons.org/publicdomain/zero/1.0/'};
}

// This module imports only template coordinates and canonical target
// sequences. Experimental coordinates of CA1 and CA2 enter through a
// separate validation module after the model calculation finishes.
export function calculateFold({target='CA2',mode='consensus'}={}){
  const ref=foldCatalog().find(r=>r.id===target);
  if(!ref) throw new RangeError('Choose human CA1 or CA2.');
  if(!['consensus','single'].includes(mode)) throw new RangeError('Choose consensus or single-template mode.');
  const sequence=data.sequences[ref.uniprot].sequence,primary=unpackTrace(data.templates['3D0N']);
  const {map,...alignment}=align(sequence,sequenceOf(primary));
  const consensus=mode==='consensus';
  let shifts=map.map(()=>[0,0,0]);
  if(consensus){
    const secondary=unpackTrace(data.templates['3MDZ']);
    const match=align(sequence,sequenceOf(secondary));
    shifts=consensusDisplacements(sequence,primary,secondary,map,match.map);
  }
  const rows=[];
  for(let i=0;i<sequence.length;i++){
    const p=primary[map[i]];
    if(!p) continue;
    const [x,y,z]=p.xyz.map((v,k)=>round(v+shifts[i][k]));
    const residue=amino[sequence[i]],index=i+1;
    rows.push({index,residue,letter:sequence[i],chain:'A',label:residue+' '+index,x,y,z,
      confidenceClass:sequence[i]===p.letter?'identical':'substituted',templatePosition:p.pos,shift:shifts[i]});
  }
  const links=[],bonds=[];
  for(let i=1;i<rows.length;i++){
    if(rows[i].index!==rows[i-1].index+1) continue;
    const d=distance(xyzOf(rows[i]),xyzOf(rows[i-1]));
    bonds.push(d);
    if(d<=4.5) links.push([i-1,i]);
  }
  const identity=rows.filter(p=>p.confidenceClass==='identical').length;
  const sources=[source(ref.uniprot,'target sequence',data.sequences[ref.uniprot].sha256,true),
    source('3D0N','primary template · human CA XIII chain A',data.templates['3D0N'].sha256)];
  if(consensus) sources.push(source('3MDZ','secondary template · human CA VII chain A',data.templates['3MDZ'].sha256));
  return {...ref,mode,secondaryTemplateId:consensus?'3MDZ':null,modelVersion:'HA-CM-1',evidence:'New comparative model',sourceUrl:sources[0].url,sources,
    sequence,points:rows.map(({shift,...p})=>p),links,alignment,receptor:modelPocket(target,mode,rows),
    metrics:{targetLength:sequence.length,modeledResidues:rows.length,coveragePercent:round(100*rows.length/sequence.length,2),
      identityPercent:round(100*identity/rows.length,2),adjacentPairs:bonds.length,
      elongatedLinks:bonds.filter(d=>d>4.5).length,medianAdjacentDistanceAngstrom:round(bonds.sort((a,b)=>a-b)[Math.floor(bonds.length/2)])},
    method:'Global affine-gap sequence alignment transfers the Cα trace of human CA XIII to aligned positions in the selected human sequence. '+
      (consensus?'Human CA VII is independently aligned, structurally superposed by its shared core, and combined using a local sequence-weighted average in regions of template agreement.':'The trace comes from the primary homolog alone.'),
    limitations:['Target insertions without a primary-template match have no coordinates. Links across gaps or separations above 4.5 Å are omitted.',
      'Residue agreement labels describe sequence identity with the primary template. They are uncalibrated as prediction confidence.',
      'The pocket has incomplete side chains at substitutions and uses a transferred cofactor. Geometry and docking scores require independent verification.']};
}
