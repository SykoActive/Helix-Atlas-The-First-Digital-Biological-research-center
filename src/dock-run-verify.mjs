// Run in Node 22+ after extracting the complete workflow bundle.
import assert from 'node:assert/strict';
import {dockLigand, benchmarkDocking} from './dock-run.mjs';
import {predictFold} from './fold.mjs';
import {evaluationData} from './dock-run-data.mjs';

const close=(a,b,tol=1e-8)=>assert.ok(Math.abs(a-b)<tol,`${a} differs from ${b}`);
const distance=(a,b)=>Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z);
const options={target:'CA2',receptor:'experimental',ligand:'acetazolamide',seed:17,samples:120,limit:4};
const run=dockLigand(options);
assert.deepEqual(run,dockLigand(options));
assert.equal(run.pocket.donors.length,3);
assert.equal(run.ligand.atoms.length,13);
assert.ok(run.poses.length>1);
assert.equal(run.sampling.initial,120);
assert.ok(run.sampling.refinementImprovement>=0);
assert.ok(run.pocket.atoms.every(a=>a.residue!=='AZM'&&a.residue!=='BZ1'));
for(const p of run.poses){
  assert.ok(Number.isFinite(p.rmsd));
  close(distance(p.atoms.find(a=>a.name==='N1'),run.pocket.zinc),p.zincDistance,0.000051);
  for(const [i,j] of run.ligand.bonds)close(distance(p.atoms[i],p.atoms[j]),distance(run.ligand.atoms[i],run.ligand.atoms[j]));
  const heavyContacts=p.atoms.reduce((sum,l)=>sum+run.pocket.atoms.filter(a=>distance(a,l)<=4).length,0);
  assert.equal(heavyContacts,p.contacts);
}
assert.notDeepEqual(run.poses,dockLigand({...options,seed:18}).poses);
// Move only the evaluation ligand. The predictions and scores must not budge.
const rows=evaluationData['3HS4'].atoms,original=rows.map(row=>row[5]);
try{
  rows.forEach(row=>{row[5]+=25;});
  const shifted=dockLigand(options);
  assert.deepEqual(run.poses.map(p=>p.atoms),shifted.poses.map(p=>p.atoms));
  assert.deepEqual(run.poses.map(p=>p.score),shifted.poses.map(p=>p.score));
  assert.ok(shifted.poses[0].rmsd>15);
}finally{rows.forEach((row,i)=>row[5]=original[i]);}

for(const target of ['CA1','CA2']){
  for(const mode of ['consensus','single']){
    const fold=predictFold({target,mode});
    for(const ligand of ['acetazolamide','brinzolamide']){
      const opts={target,mode,ligand,samples:50,limit:2,seed:18};
      const supplied=dockLigand(opts,fold),recomputed=dockLigand(opts);
      assert.deepEqual(supplied,recomputed);
      assert.equal(supplied.target.coordinateSignature,fold.receptor.coordinateSignature);
      assert.equal(supplied.target.foldMode,mode);
      assert.equal(supplied.pocket.atoms.length,fold.receptor.atoms.length);
      assert.equal(supplied.benchmark,null);
      assert.ok(supplied.poses.every(p=>p.rmsd===null));
    }
    const altered=structuredClone(fold);
    altered.receptor.atoms[0].x+=1;
    assert.throws(()=>dockLigand({target,mode},altered),/unmodified/);
  }
}
for(const opts of [{target:'other'},{ligand:'other'},{samples:1},{mode:'other'},{limit:9},{seed:-1}]){
  assert.throws(()=>dockLigand(opts),RangeError);
}
const trials=[17,73,91].flatMap(seed=>benchmarkDocking({seed}).results.map(r=>({seed,...r})));
assert.equal(trials.length,9);
for(const r of trials){
  assert.ok(r.bestSampledRmsd<=r.bestReportedRmsd&&r.bestReportedRmsd<=r.topRankRmsd);
  assert.equal(r.topRankWithin2A,r.topRankRmsd<=2);
}
console.table(trials.map(({seed,pdbId,topRankRmsd,bestReportedRmsd,bestSampledRmsd})=>({seed,pdbId,topRankRmsd,bestReportedRmsd,bestSampledRmsd})));
console.log('Passed coordinate-coupling, crystal-pose isolation, matching, score ranking, geometry, reproducibility and input-domain checks.');
