import {calculateFold} from './fold-model.mjs';
import {receptorData, ligandData, evaluationData} from './dock-run-data.mjs';

const targets = [
  {id:'CA1',label:'Human carbonic anhydrase I',pdbId:'1AZM',source:'https://www.rcsb.org/structure/1AZM'},
  {id:'CA2',label:'Human carbonic anhydrase II',pdbId:'3HS4',source:'https://www.rcsb.org/structure/3HS4'}
];
const compounds = [
  {id:'acetazolamide',label:'Acetazolamide',ccd:'AZM',donor:'N1',source:'https://www.rcsb.org/ligand/AZM'},
  {id:'brinzolamide',label:'Brinzolamide',ccd:'BZ1',donor:'N2',source:'https://www.rcsb.org/ligand/BZ1'}
];
const defaults = {target:'CA2',receptor:'computed-fold',mode:'consensus',ligand:'acetazolamide',seed:17,samples:400,limit:5};
const receptors=[{id:'computed-fold',label:'Fresh comparative fold'},{id:'experimental',label:'Experimental receptor'}];
export const dockCatalog = () => ({targets:targets.map(v=>({...v})),ligands:compounds.map(v=>({...v})),receptors:receptors.map(v=>({...v})),defaults:{...defaults}});
const method='Site-guided rigid docking of an isolated wwPDB CCD ideal ligand. The zinc and its three coordinating histidines define the search frame. The search explores ligand orientations around the open coordination direction, followed by local refinement of several independent starts. A steric, contact and metal-geometry heuristic ranks poses.';
const limitations='Rigid ligand and receptor, implicit hydrogens, approximate chemistry and no explicit water, electrostatics or desolvation. Scores are arbitrary units, with lower values favored. They describe geometric fit only. Absolute affinity, selectivity and biological activity require independent evidence. Experimental receptors come from ligand-bound crystals after removing the ligand.';
const pi=Math.PI;
const add=(a,b)=>a.map((v,i)=>v+b[i]);
const sub=(a,b)=>a.map((v,i)=>v-b[i]);
const mul=(a,k)=>a.map(v=>v*k);
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const norm=a=>Math.hypot(...a);
const unit=a=>mul(a,1/norm(a));
const xyz=a=>[a.x,a.y,a.z];
const round=(v,d=4)=>Number(v.toFixed(d));
const radii={C:1.70,N:1.55,O:1.52,S:1.80};
function decode(row) {
  const [name,element,residue,index,chain,x,y,z]=row;
  return {name,element,residue,index,chain,x,y,z};
}
function codeOf(p) { return [p.name,p.element,p.residue,p.index,p.chain,p.x,p.y,p.z]; }
function receptorText(r) { return JSON.stringify([r.atoms.map(codeOf),codeOf(r.zinc),r.coordinatingHistidines.map(codeOf)]); }
function fingerprint(text) {
  let value=2166136261;
  for(let i=0;i<text.length;i++) value=Math.imul((value^text.charCodeAt(i))>>>0,16777619);
  return 'fnv1a-'+(value>>>0).toString(16).padStart(8,'0');
}
const verifiedFolds = new Map();
function getReceptor(target,kind,mode,fold,secondaryBenchmark=false) {
  if(kind==='experimental'){
    if(fold) throw new RangeError('A supplied fold requires the computed-fold receptor.');
    const data=receptorData[secondaryBenchmark?'4M2R':target.id];
    const pdbId=secondaryBenchmark?'4M2R':target.pdbId;
    const r={atoms:data.atoms.map(decode),zinc:decode(data.zinc),coordinatingHistidines:data.donors.map(decode)};
    return {r,metadata:{...target,pdbId,source:'https://www.rcsb.org/structure/'+pdbId,model:'Deposited crystal receptor',
      coverage:null,foldMode:null,sourceSha256:data.sha256,templateIds:[],coordinateSignature:fingerprint(receptorText(r)),
      receptorMethod:'Protein heavy atoms within 21 Å of the experimental zinc, chain matching the metal; solvent, additives and deposited ligands removed. Blank or A alternate positions.'}};
  }
  if(kind!=='computed-fold') throw new RangeError('Choose a computed fold or an experimental receptor.');
  const cacheKey=target.id+'-'+mode;
  const generated=(fold&&verifiedFolds.get(cacheKey))||calculateFold({target:target.id,mode});
  if(fold){
    if(fold.id!==target.id||fold.mode!==mode||!fold.receptor)throw new RangeError('Fold must belong to the selected curated target and modeling mode.');
    if(receptorText(fold.receptor)!==receptorText(generated.receptor)||fold.receptor.coordinateSignature!==generated.receptor.coordinateSignature) throw new RangeError('Use the unmodified receptor produced for this target by predictFold.');
  }
  verifiedFolds.set(cacheKey,generated);
  return {r:fold?.receptor??generated.receptor,metadata:{...target,pdbId:null,source:'https://www.rcsb.org/structure/'+generated.templateId,
    model:generated.modelVersion,foldMode:mode,coverage:generated.metrics.coveragePercent,templateIds:mode==='single'?[generated.templateId]:[generated.templateId,generated.secondaryTemplateId],
    coordinateSignature:generated.receptor.coordinateSignature,uniprot:generated.uniprot,sources:generated.sources.map(s=>({...s})),
    receptorMethod:generated.receptor.method}};
}

function projection(vector,axis){return sub(vector,mul(axis,dot(vector,axis)));}
function basis(axis){
  const seed=Math.abs(axis[0])<0.7?[1,0,0]:[0,1,0];
  const a=unit(projection(seed,axis));
  return [a,cross(axis,a)];
}
function tilt(axis,theta,phi){
  const [a,b]=basis(axis);
  return add(mul(axis,Math.cos(theta)),add(mul(a,Math.sin(theta)*Math.cos(phi)),mul(b,Math.sin(theta)*Math.sin(phi))));
}
const aromaticN=new Set(['N2','N3']);
function ligandType(compound,atom){
  if(atom.element==='O') return 'acceptor';
  if(atom.element!=='N') return atom.element==='C'?'carbon':'sulfur';
  if(atom.name===compound.donor) return 'donor';
  if(compound.ccd==='AZM') return aromaticN.has(atom.name)?'acceptor':'donor';
  if(atom.name==='N1') return 'both'; // The BZ1 ethylamino group is treated as neutral in this heuristic.
  return 'neutral';
}
function proteinType(atom){
  if(atom.element==='C') return 'carbon';
  if(atom.element==='S') return 'sulfur';
  if(atom.element==='O') return ['OG','OG1','OH'].includes(atom.name)?'both':'acceptor';
  if(atom.element==='N') return atom.residue==='HIS'&&atom.name!=='N'?'both':'donor';
  return 'neutral';
}
function compatible(a,b){
  return ((a==='acceptor'||a==='both')&&(b==='donor'||b==='both'))||((b==='acceptor'||b==='both')&&(a==='donor'||a==='both'));
}
function ligandFrame(compound) {
  const data=ligandData[compound.ccd];
  const atoms=data.atoms.map(([name,element,x,y,z])=>({name,element,x,y,z}));
  const donor=atoms.findIndex(a=>a.name===compound.donor);
  const neighbor=data.bonds.find(pair=>pair.includes(donor)&&atoms[pair[0]===donor?pair[1]:pair[0]].element==='S');
  if(!neighbor)throw Error('Missing coordinating sulfonamide bond in CCD.');
  const sulfur=neighbor[0]===donor?neighbor[1]:neighbor[0];
  const origin=xyz(atoms[donor]),z=unit(sub(xyz(atoms[sulfur]),origin));
  const offsets=atoms.map(a=>sub(xyz(a),origin));
  const transverse=offsets.map(v=>projection(v,z)).sort((a,b)=>norm(b)-norm(a))[0];
  const x=unit(transverse),y=cross(z,x);
  return {atoms,bonds:data.bonds.map(pair=>[...pair]),donor,sulfur,local:offsets.map(v=>[dot(v,x),dot(v,y),dot(v,z)]),
    types:atoms.map(a=>ligandType(compound,a)),sourceSha256:data.sha256};
}
function vacancyOf(r) {
  if(r.coordinatingHistidines.length!==3)throw Error('The model must contain three zinc-coordinating histidines.');
  const metal=xyz(r.zinc);
  const vec=r.coordinatingHistidines.map(h=>unit(sub(xyz(h),metal))).reduce(add,[0,0,0]);
  return unit(mul(vec,-1));
}
function setupScores(r,ligand) {
  // Protein/ligand chemistry and radii are constant during a run.
  const p=r.atoms.filter(a=>Object.hasOwn(radii,a.element.toUpperCase()));
  const x=Float64Array.from(p,a=>a.x),y=Float64Array.from(p,a=>a.y),z=Float64Array.from(p,a=>a.z);
  const types=p.map(proteinType);
  const interactions=ligand.atoms.map((a,i)=>p.map((b,j)=>{
    const polar=compatible(ligand.types[i],types[j]);
    const nonpolar=['carbon','sulfur'].includes(ligand.types[i])&&['carbon','sulfur'].includes(types[j]);
    const contact=polar?2.95:nonpolar?3.95:3.70;
    const radius=radii[a.element]+radii[b.element.toUpperCase()];
    return [polar?2.65:radius*.85,contact,polar?1.6:nonpolar?.55:.16];
  }));
  const cells=new Map();
  function nearby(xx,yy,zz){
    // The cell covers all receptor atoms within 5 Å of any point in the cell.
    // The exact atom–atom distance is then checked by the scorer.
    const ix=Math.floor(xx/2.5),iy=Math.floor(yy/2.5),iz=Math.floor(zz/2.5);
    const key=(ix+512)*1048576+(iy+512)*1024+iz+512;
    let hits=cells.get(key);
    if(hits)return hits;
    hits=[];const cx=(ix+.5)*2.5,cy=(iy+.5)*2.5,cz=(iz+.5)*2.5;
    for(let j=0;j<p.length;j++){
      const dx=Math.max(0,Math.abs(x[j]-cx)-1.25);
      const dy=Math.max(0,Math.abs(y[j]-cy)-1.25);
      const dz=Math.max(0,Math.abs(z[j]-cz)-1.25);
      if(dx*dx+dy*dy+dz*dz<=25.0000001)hits.push(j);
    }
    cells.set(key,hits);return hits;
  }
  return {p,x,y,z,interactions,nearby};
}
function evaluate(state,ctx){
  const {ligand,r,field,vacancy}=ctx;
  const [radial,offset,heading,angle,azimuth,roll]=state;
  const out=tilt(vacancy,offset,heading),donor=add(xyz(r.zinc),mul(out,radial)),z=tilt(out,angle,azimuth);
  const [a,b]=basis(z),x=add(mul(a,Math.cos(roll)),mul(b,Math.sin(roll))),y=cross(z,x);
  const coords=new Float64Array(ligand.atoms.length*3);
  let steric=0,reward=0,clashes=0,contacts=0,metalOverlap=0;
  for(let i=0;i<ligand.atoms.length;i++){
    const [u,v,w]=ligand.local[i],k=3*i;
    const xx=coords[k]=donor[0]+u*x[0]+v*y[0]+w*z[0];
    const yy=coords[k+1]=donor[1]+u*x[1]+v*y[1]+w*z[1];
    const zz=coords[k+2]=donor[2]+u*x[2]+v*y[2]+w*z[2];
    const row=field.interactions[i];
    const neighbors=field.nearby(xx,yy,zz);
    for(let n=0;n<neighbors.length;n++){
      const j=neighbors[n];
      const dx=xx-field.x[j],dy=yy-field.y[j],dz=zz-field.z[j],sq=dx*dx+dy*dy+dz*dz;
      if(sq>25)continue;
      const d=Math.sqrt(sq),[hard,favorite,weight]=row[j];
      const overlap=hard-d;
      if(overlap>0)steric+=16*overlap**2;
      if(overlap>.35)clashes++;
      if(d<=4.0)contacts++;
      reward+=weight*Math.max(0,1-Math.abs(d-favorite)/.85);
    }
    if(i!==ligand.donor){
      const d=Math.hypot(xx-r.zinc.x, yy-r.zinc.y, zz-r.zinc.z);
      if(d<2.7)metalOverlap+=18*(2.7-d)**2;
      if(d<2.15)clashes++;
    }
  }
  const metalGeometry=7*(radial-2.04)**2+2.8*(1-Math.cos(offset))+1.2*(angle-1.0472)**2+metalOverlap;
  return {state,coords,score:(steric-reward)/ligand.atoms.length+metalGeometry,steric,reward,metalGeometry,clashes,contacts};
}
function rng(seed){
  let state=seed>>>0; return ()=>{
    state=(state+0x6d2b79f5)>>>0;
    let n=Math.imul(state^(state>>>15),state|1);n^=n+Math.imul(n^(n>>>7),n|61);
    return ((n^(n>>>14))>>>0)/4294967296;
  };
}
function randomState(random) {
  return [1.82+random()*.46,Math.acos(1-random()*(1-Math.cos(.55))),random()*2*pi,
          .55+random()*.96,random()*2*pi,random()*2*pi];
}
const clamp=(v,min,max)=>Math.min(max,Math.max(min,v));
function perturb(state,random,factor) {
  const s=state.map((v,i)=>v+(2*random()-1)*[.16,.20,1.0,.34,.72,.84][i]*factor);
  s[0]=clamp(s[0],1.80,2.30);s[1]=clamp(s[1],0,.60);s[3]=clamp(s[3],.48,1.65);
  return s;
}
function squaredRmsd(first,second) {
  let total=0;for(let i=0;i<first.length;i++)total+=(first[i]-second[i])**2;
  return 3*total/first.length;
}
function separated(values,limit,cutoff){
  const result=[];for(const v of values){
    if(!result.some(p=>squaredRmsd(v.coords,p.coords)<cutoff*cutoff))result.push(v);
    if(result.length>=limit)break;
  }return result;
}
function experimentalComparison(pdbId,compound,ligand) {
  const record=evaluationData[pdbId];
  if(!record||record.component!==compound.ccd)return null;
  const reference=record.atoms.map(decode);
  const byName=new Map(reference.map(a=>[a.name,a]));
  if(ligand.atoms.some(a=>!byName.has(a.name)))return null;
  const sameElementPermutations=[ligand.atoms.map(a=>byName.get(a.name))];
  // Oxygen pairs sharing a sulfonyl sulfur are chemically equivalent in this
  // metric. Other atoms retain the archived atom-name correspondence.
  for(let i=0;i<ligand.atoms.length;i++){
    if(ligand.atoms[i].element!=='S')continue;
    const oxygen=ligand.bonds.filter(p=>p.includes(i)).map(([a,b])=>a===i?b:a).filter(j=>ligand.atoms[j].element==='O');
    if(oxygen.length!==2)continue;
    const [a,b]=oxygen;
    for(const base of [...sameElementPermutations]){
      const swap=[...base];[swap[a],swap[b]]=[swap[b],swap[a]];sameElementPermutations.push(swap);
    }
  }
  const targets=sameElementPermutations.map(list=>list.flatMap(xyz));
  return {pdbId,source:'https://www.rcsb.org/structure/'+pdbId,positions:targets};
}
function assessedInputs(opts) {
  const p={...defaults,...opts};
  const target=targets.find(t=>t.id===p.target),compound=compounds.find(l=>l.id===p.ligand);
  if(!target||!compound||!receptors.some(r=>r.id===p.receptor)||!['single','consensus'].includes(p.mode))throw new RangeError('Choose a curated target, receptor, modeling mode and ligand.');
  for(const [k,min,max] of [['samples',50,1200],['limit',1,8],['seed',0,4294967295]]){
    if(!Number.isInteger(p[k])||p[k]<min||p[k]>max)throw new RangeError(k+' must be an integer between '+min+' and '+max+'.');
  }
  return {p,target,compound};
}
function dock(opts,fold,secondaryBenchmark) {
  const {p,target,compound}=assessedInputs({...opts,mode:opts?.mode??fold?.mode??defaults.mode});
  const {r,metadata}=getReceptor(target,p.receptor,p.mode,fold,secondaryBenchmark);
  const ligand=ligandFrame(compound),random=rng(p.seed);
  const ctx={r,ligand,field:setupScores(r,ligand),vacancy:vacancyOf(r)};
  const coarse=Array.from({length:p.samples},()=>evaluate(randomState(random),ctx));
  coarse.sort((a,b)=>a.score-b.score);
  const starts=separated(coarse,6,0.9),all=[...coarse];
  for(const start of starts){
    let best=start;
    for(let cycle=0;cycle<3;cycle++)for(let k=0;k<18;k++){
      const candidate=evaluate(perturb(best.state,random,[1,.55,.25][cycle]),ctx);
      if(candidate.score<best.score)best=candidate;
      all.push(candidate);
    }
  }
  all.sort((a,b)=>a.score-b.score);
  const selected=separated(all,p.limit,.75);
  // Only the evaluation stage can see a deposited ligand in the target frame.
  const native=experimentalComparison(metadata.pdbId,compound,ligand);
  const recovery=pose=>native?round(Math.sqrt(Math.min(...native.positions.map(coords=>squaredRmsd(pose.coords,coords))))):null;
  const poses=selected.map((pose,i)=>({
    id:'pose-'+(i+1),rank:i+1,score:round(pose.score),clashes:pose.clashes,contacts:pose.contacts,
    zincDistance:round(pose.state[0]),openSiteAngleDegrees:round(pose.state[1]*180/pi,2),
    stericPenalty:round(pose.steric),contactReward:round(pose.reward),metalPenalty:round(pose.metalGeometry),
    rmsd:recovery(pose),atoms:ligand.atoms.map((a,j)=>({name:a.name,element:a.element,x:pose.coords[j*3],y:pose.coords[j*3+1],z:pose.coords[j*3+2]}))
  }));
  const benchmark=native?{pdbId:native.pdbId,source:native.source,topRankRmsd:poses[0].rmsd,
    bestReportedRmsd:Math.min(...poses.map(v=>v.rmsd)),bestSampledRmsd:Math.min(...all.map(recovery)),
    criterionAngstrom:2,topRankWithin2A:poses[0].rmsd<=2,evidence:'Heavy-atom RMSD in the deposited receptor frame with equivalent sulfonyl oxygens allowed to exchange. The independent ligand input is the CCD ideal conformer. RMSD is computed after ranking.'}:null;
  const middle=Math.floor(coarse.length/2);
  const initialMedian=(coarse[middle].score+coarse[Math.floor((coarse.length-1)/2)].score)/2;
  return {engineVersion:'HA-ZnDock-1',parameters:{...p},target:metadata,
    ligand:{...compound,atoms:ligand.atoms,bonds:ligand.bonds,sourceSha256:ligand.sourceSha256,conformer:'wwPDB CCD calculated ideal coordinates'},
    pocket:{atoms:r.atoms.map(a=>({...a})),zinc:{...r.zinc},donors:r.coordinatingHistidines.map(a=>({...a})),vacantDirection:ctx.vacancy,
      radiusAngstrom:21,method:metadata.receptorMethod},
    poses,benchmark,method,limitations,scoreUnits:'Arbitrary geometry score',distanceUnits:'Å',
    sampling:{initial:p.samples,local:all.length-p.samples,total:all.length,minPoseSeparationAngstrom:.75,
      initialBestScore:round(coarse[0].score),initialMedianScore:round(initialMedian),bestScore:poses[0].score,refinementImprovement:round(coarse[0].score-all[0].score)},
    scoreFormula:'(16 × sum of squared soft overlaps − weighted close-contact rewards) / ligand heavy atoms + zinc distance, direction, orientation and metal-exclusion penalties. Smaller values are preferred. Contact pairs use a 4 Å cutoff.'};
}
export function dockLigand(options={},foldResult) {return dock(options,foldResult,false);}
export function benchmarkDocking({seed=17,samples=400,limit=5}={}) {
  const runs=[['CA1','acetazolamide',false],['CA2','acetazolamide',false],['CA2','brinzolamide',true]];
  return {method:'Three holo-receptor redocking cases. Each run starts from an independent isolated ideal CCD conformer; zinc coordination directs the search. Crystal ligand coordinates are reserved for evaluation.',
    parameters:{seed,samples,limit},results:runs.map(([target,ligand,secondary])=>{
      const r=dock({seed,samples,limit,target,ligand,receptor:'experimental'},undefined,secondary);
      return {target,ligand,...r.benchmark,score:r.poses[0].score,evaluations:r.sampling.total};
    })};
}
