import {foldCatalog,predictFold} from './fold.mjs';
import {dockCatalog,dockLigand} from './dock-run.mjs';

export function discoveryCatalog(){
  return {proteins:foldCatalog(),foldModes:['consensus','single'],docking:dockCatalog()};
}

export function foldSummary(result){
  const {id,name,mode,modelVersion,templateId,secondaryTemplateId,metrics,validation,method,evidence,limitations,sources,sourceUrl}=result;
  const {residueErrors,...validationSummary}=validation;
  return {id,name,mode,modelVersion,templateId,secondaryTemplateId,coordinateSignature:result.receptor.coordinateSignature,metrics,validation:validationSummary,method,evidence,limitations,sources,sourceUrl};
}

export function dockSummary(result){
  const {target,parameters,sampling,method,scoreUnits,distanceUnits,limitations,benchmark}=result;
  return {target,parameters,ligand:result.ligand.id,sampling,method,scoreUnits,distanceUnits,limitations,benchmark,
    poses:result.poses.map(({atoms,...metrics})=>metrics)};
}

export function computeFold({detail='summary',...options}){
  const result=predictFold(options);
  return detail==='coordinates'?result:foldSummary(result);
}

export function computeDock({detail='summary',...options}){
  const result=dockLigand(options);
  return detail==='coordinates'?result:dockSummary(result);
}

export function compareDockingRuns({runs}){
  if(!Array.isArray(runs)||runs.length<2||runs.length>4)throw new Error('Compare two to four runs.');
  const lines=runs.map((options,index)=>{
    const r=dockLigand(options);
    const best=r.poses[0];
    return {run:index+1,target:r.parameters.target,receptor:r.parameters.receptor,mode:r.parameters.mode,
      coordinateSignature:r.target.coordinateSignature,ligand:r.ligand.id,seed:r.parameters.seed,samples:r.parameters.samples,
      bestScore:best.score,zincDistanceAngstrom:best.zincDistance,clashes:best.clashes,contacts:best.contacts,
      validationRmsdAngstrom:best.rmsd??null,scoreUnits:r.scoreUnits};
  });
  const first=lines[0];
  const sameReceptor=lines.every(r=>r.target===first.target && r.receptor===first.receptor &&
    r.coordinateSignature===first.coordinateSignature);
  return {runs:lines,sameReceptor,
    ranking:sameReceptor?[...lines].sort((a,b)=>a.bestScore-b.bestScore||a.run-b.run).map(r=>r.run):null,
    interpretation:sameReceptor?'Ordering uses the lowest geometric score found for each run on this receptor. Different molecules and sampling budgets can influence that score.':'The receptors differ. Compare the reported geometries side by side. Cross-receptor score differences do not establish selectivity.',
    evidence:'The search scores describe geometry in modeled or experimental structures. Experimental binding or potency requires independent measurement.'};
}
