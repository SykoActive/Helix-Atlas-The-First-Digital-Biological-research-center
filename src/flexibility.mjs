import templates from './fold-data.mjs';
import heldOutStructures from './fold-validation-data.mjs';
import {calculateFold,unpackTrace,sequenceOf} from './fold-model.mjs';
import {align} from './fold-geometry.mjs';
import labels from './flexibility-data.mjs';

const trainingIds=['3D0N','3MDZ'];
const features=['Nonlocal Cα neighbors within 7 Å','Nonlocal Cα neighbors within 10 Å',
  'Nonlocal Cα neighbors within 13 Å','Radius from chain centroid in units of mean radius','Proximity to a chain terminus'];
const mean=a=>a.reduce((sum,x)=>sum+x,0)/a.length;
const sd=(a,m)=>Math.sqrt(mean(a.map(v=>(v-m)**2)));
const xyz=p=>[p.x,p.y,p.z];
const round=(number,precision=4)=>Number(number.toFixed(precision));
const url=id=>'https://www.rcsb.org/structure/'+id;

function packing(coords,indices){
  const center=[0,1,2].map(k=>mean(coords.map(p=>p[k])));
  const radii=coords.map(p=>Math.hypot(...p.map((v,k)=>v-center[k])));
  const meanRadius=mean(radii);
  const counts=coords.map(()=>[0,0,0]);
  for(let i=0;i<coords.length;i++) for(let j=0;j<i;j++){
    if(Math.abs(indices[i]-indices[j])<=2) continue;
    const d=Math.hypot(...coords[i].map((v,k)=>v-coords[j][k]));
    for(const [k,cut] of [7,10,13].entries()) if(d<=cut){counts[i][k]++;counts[j][k]++;}
  }
  return counts.map((row,i)=>[...row,radii[i]/meanRadius,Math.exp(-Math.min(i,coords.length-i-1)/5)]);
}

function standardizedFactors(trace,id){
  const b=trace.map(p=>labels[id].factors[p.pos]);
  if(b.some(v=>!Number.isFinite(v))) throw Error('Missing residue B factor in '+id);
  const m=mean(b),s=sd(b,m);
  return b.map(v=>(v-m)/s);
}

// Cholesky solve for the positive-definite ridge normal matrix.
function solve(matrix,rhs){
  const n=rhs.length,L=matrix.map(()=>new Array(n).fill(0));
  for(let i=0;i<n;i++) for(let j=0;j<=i;j++){
    let x=matrix[i][j];
    for(let k=0;k<j;k++) x-=L[i][k]*L[j][k];
    L[i][j]=i===j?Math.sqrt(x):x/L[j][j];
  }
  const w=[...rhs];
  for(let i=0;i<n;i++){
    for(let j=0;j<i;j++) w[i]-=L[i][j]*w[j];
    w[i]/=L[i][i];
  }
  for(let i=n-1;i>=0;i--){
    for(let j=i+1;j<n;j++) w[i]-=L[j][i]*w[j];
    w[i]/=L[i][i];
  }
  return w;
}

function train(){
  const X=[],Y=[];
  for(const id of trainingIds){
    const rows=unpackTrace(templates.templates[id]);
    X.push(...packing(rows.map(p=>p.xyz),rows.map((_,i)=>i)));
    Y.push(...standardizedFactors(rows,id));
  }
  const means=features.map((_,i)=>mean(X.map(row=>row[i])));
  const scales=features.map((_,i)=>sd(X.map(row=>row[i]),means[i]));
  const standardize=row=>row.map((x,j)=>(x-means[j])/scales[j]);
  const matrix=features.map(()=>features.map(()=>0));
  const rhs=features.map(()=>0);
  const intercept=mean(Y),lambda=0.1;
  X.forEach((row,i)=>{
    const z=standardize(row);
    for(let j=0;j<z.length;j++){
      rhs[j]+=z[j]*(Y[i]-intercept)/Y.length;
      for(let k=0;k<z.length;k++) matrix[j][k]+=z[j]*z[k]/Y.length;
    }
  });
  for(let j=0;j<features.length;j++)matrix[j][j]+=lambda;
  const weights=solve(matrix,rhs);
  return {predict:row=>standardize(row).reduce((v,z,i)=>v+z*weights[i],intercept),
    fit:{trainingPdbIds:[...trainingIds],trainingResidues:Y.length,lambda,intercept,features:[...features],means,scales,weights}};
}

function evaluate(pairs){
  const truth=pairs.map(p=>p.observedZ),guess=pairs.map(p=>p.predictedZ),m=mean(truth),g=mean(guess);
  const error=pairs.map(p=>p.predictedZ-p.observedZ);
  return {matchedResidues:pairs.length,maeZ:round(mean(error.map(Math.abs))),
    baselineMaeZ:round(mean(truth.map(Math.abs))),rmseZ:round(Math.sqrt(mean(error.map(v=>v*v)))),
    pearsonR:round(mean(truth.map((v,i)=>(v-m)*(guess[i]-g)))/(sd(truth,m)*sd(guess,g)))};
}

export function predictProteinFlexibility({target='CA2',mode='consensus'}={}){
  const fold=calculateFold({target,mode});
  const {predict,fit}=train();
  const input=packing(fold.points.map(xyz),fold.points.map(p=>p.index));
  const profile=fold.points.map((p,i)=>({index:p.index,label:p.label,predictedZ:predict(input[i])}));
  const observed=unpackTrace(heldOutStructures[fold.validationId]);
  const actual=standardizedFactors(observed,fold.validationId);
  const {map}=align(fold.sequence,sequenceOf(observed));
  for(const p of profile){
    const j=map[p.index-1];
    p.observedZ=j>=0&&observed[j].letter===fold.sequence[p.index-1]?actual[j]:null;
  }
  const validation=evaluate(profile.filter(p=>p.observedZ!==null));
  return {target,mode,name:fold.name,model:'Cα packing ridge regression v1',profile:profile.map(p=>({...p,
    predictedZ:round(p.predictedZ),observedZ:p.observedZ===null?null:round(p.observedZ)})),fit,
    validation:{...validation,heldOutPdb:fold.validationId,baseline:'Predict the training mean chain-relative B factor (z = 0) for every residue.'},
    unit:'within-chain B-factor z-score',
    method:'A fixed ridge regression uses local Cα packing, chain radius and terminal proximity. It learns standardized Cα displacement factors from two human homologs. At prediction time it uses coordinates of the selected comparative fold. Held-out target displacement factors enter only for scoring.',
    limitations:'Crystallographic B factors combine motion, disorder, lattice contacts and refinement effects. Each chain has its own z-score scale. These two related held-out human isozymes support a family-specific benchmark.',
    sources:[...trainingIds,fold.validationId].map(id=>({id,role:trainingIds.includes(id)?'training':'held-out benchmark',url:url(id),sha256:labels[id].sha256,license:'wwPDB CC0 1.0'}))};
}
