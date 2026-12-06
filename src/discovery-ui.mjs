import { foldCatalog, predictFold } from './fold.mjs';
import { dockCatalog, dockLigand } from './dock-run.mjs';

const snapshotType = 'helix-atlas.fold-dock.v1';
const ligandColors = { C:'#a6ef9a', N:'#9abfff', O:'#ff9984', S:'#f6d174', F:'#a4e5c7' };
const style = `<style>
.discovery{display:grid;gap:16px}.discovery .panel{margin:0}.discovery .disc-fold-grid,.discovery .disc-pose-grid{display:grid;grid-template-columns:minmax(210px,1fr) minmax(0,1.6fr);gap:22px;align-items:start}.discovery .disc-stack{display:grid;gap:13px}.discovery .disc-controls{display:flex;gap:10px;align-items:end;flex-wrap:wrap}.discovery .disc-controls input[type=number]{width:9em}.discovery .disc-canvas{display:block;width:100%;height:268px;border-radius:8px;background:#17372c;touch-action:none}.discovery .disc-empty{display:grid;align-content:center;min-height:120px;border:1px dashed var(--line);border-radius:8px;padding:18px;background:#f5f8f0;color:var(--muted)}.discovery .disc-legend{display:flex;gap:15px;flex-wrap:wrap;font-size:13px}.discovery .disc-legend i{display:inline-block;width:.7em;height:.7em;background:var(--dot);border-radius:50%;margin-right:.35em}.discovery .disc-facts{margin:0;display:grid;grid-template-columns:auto minmax(0,1fr);gap:6px 12px;font-size:14px}.discovery .disc-facts dt{color:var(--muted)}.discovery .disc-facts dd{margin:0;overflow-wrap:anywhere}.discovery .disc-candidates{display:flex;gap:8px 16px;flex-wrap:wrap;border:0;margin:0;padding:0}.discovery .disc-candidates legend{font-weight:650;font-size:14px;margin-bottom:5px}.discovery .disc-candidates label{display:inline-flex;align-items:center;gap:6px;font-weight:500}.discovery .disc-candidates input{margin:0}.discovery .disc-notice:empty{display:none}.discovery .disc-notice{font-size:14px;color:var(--green);line-height:1.5}.discovery .disc-error{color:#913c24}.discovery .disc-comparison{padding-top:14px;border-top:1px solid var(--line)}.discovery details summary{cursor:pointer}.discovery .disc-selected{background:#edf5e8}.discovery .disc-links{display:flex;gap:12px;flex-wrap:wrap}.discovery .disc-tag{color:#41634e;font-size:13px;margin-left:auto}.discovery .disc-output{overflow-wrap:anywhere}.discovery .disc-score{font-variant-numeric:tabular-nums}.discovery table{min-width:unset}.discovery .disc-remember{font:inherit}.discovery button:disabled{cursor:default}.discovery .disc-export{margin-top:4px}
@media (max-width:850px){.discovery .disc-fold-grid,.discovery .disc-pose-grid{grid-template-columns:1fr}.discovery .disc-canvas{height:240px}}
</style>`;

const number = (v,digits=2) => typeof v==='number' && Number.isFinite(v) ? v.toFixed(digits) : '—';
const maybe = x => x ?? null;
const nextPaint = () => new Promise(resolve=>setTimeout(resolve,0));
const supportedSource = s => typeof s === 'string' && /^https?:\/\//.test(s);

function atomTuple(atom) { return [atom.name??'',atom.element??'',atom.x,atom.y,atom.z]; }
function poseSummary(pose) {
  return { id:pose.id, score:pose.score, rmsd:maybe(pose.rmsd), clashes:maybe(pose.clashes),
    contacts:maybe(pose.contacts), zincDistance:maybe(pose.zincDistance) };
}
function foldSummary(fold) {
  const {id,name,mode,modelVersion,templateId,secondaryTemplateId,metrics,validation,sourceUrl,evidence,method,limitations} = fold;
  return {id,name,mode,modelVersion,templateId,secondaryTemplateId,metrics,validation,sourceUrl,evidence,method,limitations,
    coordinateSignature:fold.coordinateSignature??fold.receptor?.coordinateSignature};
}
function renderPocket(kit,canvas,result,pose) {
  const ligand=pose.atoms;
  const zinc=result.pocket.zinc;
  const isZinc=atom=>String(atom.element||atom.name).toUpperCase()==='ZN';
  const distance=(a,b)=>(a.x-b.x)**2+(a.y-b.y)**2+(a.z-b.z)**2;
  const protein=result.pocket.atoms.filter(a=>!isZinc(a)).map(a=>({a,d:Math.min(...ligand.map(b=>distance(a,b)))}))
    .filter(item=>item.d<36).sort((a,b)=>a.d-b.d).slice(0,85).map(item=>item.a);
  const pocket=zinc?[...protein,zinc]:protein;
  const points=[...pocket,...ligand],offset=pocket.length;
  const links=result.ligand.bonds.map(([a,b])=>[offset+a,offset+b]);
  const colors=pocket.map(a=>isZinc(a)?'#e9be6c':'#849b9c').concat(ligand.map(a=>ligandColors[String(a.element).toUpperCase()] || '#a6ef9a'));
  const radii=pocket.map(a=>isZinc(a)?6:2.4).concat(ligand.map(()=>4.4));
  return kit.drawTrace(canvas,points,links,{colors,radii});
}

export function renderDiscoveryView(view,mount,kit) {
  if(view!=='discovery') throw new Error('Unknown discovery workspace.');
  const esc=kit.esc;
  const folds=foldCatalog(),catalog=dockCatalog();
  const targets=folds.filter(f=>catalog.targets.some(t=>t.id===f.id));
  const substances=catalog.ligands;
  if(!targets.length || !substances.length) {
    mount.innerHTML='<section class="panel"><h2>Research catalog unavailable</h2><p class="hint">A target and ligand entry are required to open this workspace.</p></section>';
    return ()=>{};
  }
  const state={
    target:targets.some(t=>t.id===catalog.defaults.target)?catalog.defaults.target:targets[0].id,
    mode:'consensus',receptor:'computed-fold',ligands:new Set(substances.map(l=>l.id)),seed:String(catalog.defaults.seed),samples:String(catalog.defaults.samples),
    fold:null,runs:[],activeLigand:null,activePose:null,foldBusy:false,dockBusy:false,
    foldNotice:'',dockNotice:'',foldError:false,dockError:false,recordNotice:'',compareA:'',compareB:''
  };
  let revision=0,disposed=false,disposers=[];
  const q=s=>mount.querySelector(s);
  const label=id=>substances.find(l=>l.id===id)?.label || id;
  const targetInfo=()=>targets.find(t=>t.id===state.target);
  const currentRun=()=>state.runs.find(r=>r.ligand.id===state.activeLigand);
  const currentPose=()=>currentRun()?.poses.find(p=>p.id===state.activePose);
  const field=(title,control)=>`<label class="field">${esc(title)}${control}</label>`;
  const opt=(value,title,active)=>`<option value="${esc(value)}" ${String(value)===String(active)?'selected':''}>${esc(title)}</option>`;
  const btn=(key,title,primary=false,disabled=false)=>`<button type="button" class="${primary?'primary':'secondary'}" data-disc="${key}" ${disabled?'disabled':''}>${esc(title)}</button>`;
  const notice=(txt,error=false)=>`<p class="disc-notice ${error?'disc-error':''}" role="status" aria-live="polite">${esc(txt)}</p>`;
  const facts=rows=>`<dl class="disc-facts">${rows.map(([k,v])=>`<dt>${esc(k)}</dt><dd>${esc(v)}</dd>`).join('')}</dl>`;
  const subheads=headers=>'<thead><tr>'+headers.map(h=>'<th scope="col">'+esc(h)+'</th>').join('')+'</tr></thead>';
  const source=(title,url)=>supportedSource(url)?`<a href="${esc(url)}" target="_blank" rel="noopener">${esc(title)} ↗</a>`:'';
  const dot=(color,name)=>`<span><i style="--dot:${color}"></i>${esc(name)}</span>`;
  const describeReceptor = mode=> mode==='computed-fold'?'Computed fold':'Experimental structure';

  function releaseScenes() { for(const dispose of disposers) if(typeof dispose==='function')dispose();disposers=[]; }
  function clearResults() { state.runs=[];state.activeLigand=null;state.activePose=null;state.dockNotice='';state.dockError=false;state.recordNotice=''; }
  function clearDock() { if(!state.foldBusy)revision++;state.dockBusy=false;clearResults(); }
  function isCurrent(token) { return !disposed && token===revision; }
  function settings() {
    if(!state.ligands.size)throw new Error('Select at least one candidate molecule.');
    const seed=Number(state.seed),samples=Number(state.samples);
    if(!state.seed.trim() || !Number.isInteger(seed) || seed<0 || seed>4294967295)throw new Error('Enter a seed from 0 to 4294967295.');
    if(!state.samples.trim() || !Number.isInteger(samples) || samples<50 || samples>1200)throw new Error('Enter 50 to 1200 trial poses per candidate.');
    return {target:state.target,mode:state.mode,receptor:state.receptor,seed,samples,limit:5};
  }
  function rank() {return state.runs.slice().sort((a,b)=>a.poses[0].score-b.poses[0].score || a.ligand.id.localeCompare(b.ligand.id));}
  function inputRecord() {
    return {...settings(),ligands:[...state.ligands],activeLigand:state.activeLigand,activePose:state.activePose};
  }
  function snapshot() {
    const first=state.runs[0],pose=currentPose();
    return {type:snapshotType,target:state.target,targetLabel:targetInfo().name,mode:state.mode,receptor:state.receptor,
      receptorLabel:describeReceptor(state.receptor),source:first.target.source,coordinateSignature:first.target.coordinateSignature,
      receptorPdb:maybe(first.target.pdbId),model:first.target.model,fold:foldSummary(state.fold),
      seed:first.parameters.seed,samples:first.parameters.samples,
      candidates:rank().map(r=>({id:r.ligand.id,label:r.ligand.label,source:r.ligand.source,best:poseSummary(r.poses[0]),poses:r.poses.map(poseSummary)})),
      selectedPose:{ligand:state.activeLigand,...poseSummary(pose),atoms:pose.atoms.map(atomTuple),bonds:currentRun().ligand.bonds},
      scoreUnit:'arbitrary geometry units',distanceUnit:'angstrom',method:first.method,limitations:first.limitations};
  }
  function stored() {
    if(typeof kit.savedRuns!=='function')return [];
    return (kit.savedRuns()||[]).filter(e=>e?.result?.type===snapshotType && Array.isArray(e.result.candidates));
  }

  function modelPanel() {
    const ref=targetInfo(),fold=state.fold,validation=fold?.validation;
    const options=targets.map(t=>opt(t.id,t.name,state.target)).join('');
    const primary=fold?.templateId??ref.templateId,secondary=state.mode==='consensus'?(fold?.secondaryTemplateId??ref.secondaryTemplateId??'3MDZ'):null;
    const recordRows=[['UniProt',ref.uniprot],['Model templates',[primary,secondary].filter(Boolean).join(', ')],['Validation structure',ref.validationId]];
    const modelLinks=[source('Sequence record',ref.uniprot?'https://www.uniprot.org/uniprotkb/'+encodeURIComponent(ref.uniprot)+'/entry':ref.sourceUrl),
      source('Template '+primary,primary?'https://www.rcsb.org/structure/'+encodeURIComponent(primary):null),
      source('Template '+secondary,secondary?'https://www.rcsb.org/structure/'+encodeURIComponent(secondary):null),
      source('Validation '+ref.validationId,ref.validationId?'https://www.rcsb.org/structure/'+encodeURIComponent(ref.validationId):null)].filter(Boolean).join('');
    const status=notice(state.foldNotice,state.foldError);
    const button=btn('fold',state.foldBusy?'Computing model…':fold?'Recompute model':'Predict structure',true,state.foldBusy||state.dockBusy);
    let scene='<div class="disc-empty"><h3>Model coordinates</h3><p>Predict the selected target to inspect its backbone and evaluate it against the held-out structure.</p></div>';
    if(fold) {
      const m=fold.metrics;
      const calibration=validation?facts([['Validation Cα RMSD',number(validation.rmsdAngstrom,2)+' Å'],['Matched Cα pairs',validation.matchedResidues],['Within 2 Å',number(validation.within2AngstromPercent,1)+'%']]):'';
      scene=`<div class="disc-stack"><canvas class="disc-canvas" data-disc="fold-canvas" aria-label="Predicted protein backbone. Drag to rotate, or use the arrow keys and plus or minus."></canvas>
        <div class="disc-legend">${dot('#ace78a','Template identity')}${dot('#eeb582','Aligned substitution')}</div>
        ${facts([['Modeled residues',m.modeledResidues+' / '+m.targetLength],['Sequence coverage',number(m.coveragePercent,1)+'%'],['Primary-template identity',number(m.identityPercent,1)+'%'],['Receptor coordinates',fold.receptor.coordinateSignature]])}
        <details><summary>Validation and model provenance</summary><div class="disc-stack">${calibration}<p class="hint">${esc(fold.method)}</p>
        ${(fold.limitations||[]).map(v=>'<p class="hint">'+esc(v)+'</p>').join('')}</div></details></div>`;
    }
    return `<section class="panel disc-stack"><div class="panel-head"><h2>Protein model</h2></div><div class="disc-fold-grid">
      <div class="disc-stack">${field('Human protein target','<select data-disc="target">'+options+'</select>')}
      ${field('Comparative modeling method','<select data-disc="mode">'+opt('consensus','Two-template consensus',state.mode)+opt('single','Single template',state.mode)+'</select>')}${facts(recordRows)}
      <div class="disc-links">${modelLinks}</div><div class="disc-controls">${button}</div>${status}</div>${scene}</div></section>`;
  }
  function dockingPanel() {
    const checkbox=substances.map(l=>`<label><input type="checkbox" value="${esc(l.id)}" data-disc-candidate ${state.ligands.has(l.id)?'checked':''}> ${esc(l.label)}</label>`).join('');
    const sourceSelect = '<select data-disc="receptor">'+opt('computed-fold','Computed model from this run',state.receptor)+opt('experimental','Deposited receptor for comparison',state.receptor)+'</select>';
    const receptorText = state.receptor==='computed-fold'?'The search uses the binding-pocket coordinates from the model generated above.':'The search uses deposited receptor coordinates for this target. Save a second run with the computed receptor to compare results.';
    return `<section class="panel disc-stack"><div class="panel-head"><h2>Candidate docking</h2></div><div class="disc-controls">
      ${field('Receptor coordinates',sourceSelect)}${field('Initial trials per candidate','<input data-disc="samples" type="number" min="50" max="1200" step="1" value="'+esc(state.samples)+'">')}
      ${field('Random seed','<input data-disc="seed" type="number" min="0" max="4294967295" step="1" value="'+esc(state.seed)+'">')}</div>
      <fieldset class="disc-candidates"><legend>Candidate molecules</legend>${checkbox}</fieldset>
      <p class="hint">${esc(receptorText)}</p><div class="disc-controls">${btn('dock',state.dockBusy?'Scoring poses…':'Run docking',true,!state.fold||state.foldBusy||state.dockBusy||!state.ligands.size)}</div>
      ${!state.fold?'<p class="hint">Complete the protein prediction to enable docking.</p>':''}${!state.ligands.size?'<p class="hint">Select a molecule to enable docking.</p>':''}${notice(state.dockNotice,state.dockError)}</section>`;
  }
  function resultsPanel() {
    if(!state.runs.length)return '';
    const r=currentRun(),p=currentPose(),winner=rank();
    const rows=winner.map((v,i)=>{
      const best=v.poses[0];
      return `<tr class="${v.ligand.id===state.activeLigand?'disc-selected':''}"><td>${i+1}</td><th scope="row">${esc(v.ligand.label)}</th><td>${number(best.score,3)}</td><td>${number(best.zincDistance)}</td><td>${number(best.clashes,0)}</td><td>${number(best.rmsd)}</td></tr>`;
    }).join('');
    const links=[source('Receptor source',r.target.source),source('Ligand reference',r.ligand.source)].filter(Boolean).join('');
    const ligandSelect='<select data-disc="show-ligand">'+winner.map(v=>opt(v.ligand.id,v.ligand.label,state.activeLigand)).join('')+'</select>';
    const poseSelect='<select data-disc="show-pose">'+r.poses.map((v,i)=>opt(v.id,'Pose '+(i+1)+' · '+number(v.score,3)+' au',p.id)).join('')+'</select>';
    return `<section class="panel disc-stack"><div class="panel-head"><h2>Candidate comparison</h2><span class="disc-tag">${esc(describeReceptor(state.receptor))} · ${esc(state.target)}</span></div>
      <div class="table-wrap"><table class="disc-score">${subheads(['Rank','Candidate','Best penalty (au)','Zn distance (Å)','Clashes','Crystal pose RMSD (Å)'])}<tbody>${rows}</tbody></table></div>
      <p class="hint">Lowest geometry penalty ranks first. The penalty depends on ligand size and pocket geometry. Crystal pose RMSD requires a measured ligand in a comparable coordinate frame. A dash marks an unavailable value.</p>
      <div class="disc-pose-grid disc-comparison"><div class="disc-stack">${field('Inspect candidate',ligandSelect)}${field('Inspect pose',poseSelect)}
      ${facts([['Pose penalty',number(p.score,3)+' au'],['Pose–zinc distance',number(p.zincDistance)+' Å'],['Steric clashes',number(p.clashes,0)],['Crystal pose RMSD',p.rmsd==null?'Unavailable':number(p.rmsd)+' Å'],['Receptor coordinates',r.target.coordinateSignature]])}
      <div class="disc-links">${links}</div></div><div class="disc-stack"><canvas class="disc-canvas" data-disc="pose-canvas" aria-label="Docked ligand with receptor atoms within six angstroms. Rotate with the arrow keys or by dragging."></canvas>
      <div class="disc-legend">${dot('#a6ef9a','Ligand carbons')}${dot('#849b9c','Receptor')}${dot('#e9be6c','Zinc')}</div></div></div>
      <details><summary>Scoring method and interpretation</summary><div class="disc-stack"><p class="hint">${esc(r.method)}</p><p class="hint">${esc(r.scoreFormula)}</p><p class="hint">${esc(r.limitations)}</p></div></details>
      <div class="disc-controls">${btn('save','Save run',true)}${btn('export','Export full run JSON')}</div>${notice(state.recordNotice)}</section>`;
  }
  function comparisonPanel() {
    const saved=stored();
    const entries=state.runs.length?[{id:'current',title:'Current run',result:snapshot()},...saved]:saved;
    if(entries.length<2)return `<section class="panel disc-stack"><h2>Compare runs</h2><p class="hint">${saved.length?'Complete a second run or save another result to compare receptor models and candidate scores.':'Save a completed docking run to compare it with a later run.'}</p></section>`;
    if(!entries.some(e=>e.id===state.compareA))state.compareA=entries[0].id;
    if(!entries.some(e=>e.id===state.compareB)||state.compareB===state.compareA)state.compareB=entries.find(e=>e.id!==state.compareA).id;
    const a=entries.find(e=>e.id===state.compareA),b=entries.find(e=>e.id===state.compareB);
    const optionName=e=>(e.id==='current'?'Current':new Date(e.date).toLocaleString())+' · '+e.result.target+' · '+e.result.receptorLabel+(e.result.receptor==='computed-fold'?' ('+(e.result.mode??'consensus')+')':'');
    const choices=(side,active,exclude)=>'<select data-disc="compare-'+side+'">'+entries.filter(e=>e.id!==exclude).map(e=>opt(e.id,optionName(e),active)).join('')+'</select>';
    const ids=[...new Set([...a.result.candidates,...b.result.candidates].map(c=>c.id))];
    const rows=ids.map(id=>{
      const x=a.result.candidates.find(c=>c.id===id),y=b.result.candidates.find(c=>c.id===id);
      return `<tr><th scope="row">${esc(x?.label||y.label)}</th><td>${number(x?.best.score,3)}</td><td>${number(y?.best.score,3)}</td><td>${number(x?.best.zincDistance)}</td><td>${number(y?.best.zincDistance)}</td></tr>`;
    }).join('');
    const grid=['target','receptorLabel','mode','coordinateSignature','seed','samples'].map((k,i)=>`<tr><th scope="row">${['Protein','Receptor','Fold mode','Coordinate signature','Seed','Trials per candidate'][i]}</th><td>${esc(a.result[k])}</td><td>${esc(b.result[k])}</td></tr>`).join('');
    return `<section class="panel disc-stack"><h2>Compare runs</h2><div class="disc-controls">${field('Run A',choices('a',a.id,null))}${field('Run B',choices('b',b.id,a.id))}</div>
      <div class="table-wrap"><table>${subheads(['Run setting','A','B'])}<tbody>${grid}</tbody></table></div>
      <div class="table-wrap"><table>${subheads(['Candidate','A penalty (au)','B penalty (au)','A Zn (Å)','B Zn (Å)'])}<tbody>${rows}</tbody></table></div>
      <p class="hint">Each column uses the best-scoring pose in that run. Coordinate signatures identify the receptor geometries used for scoring.</p></section>`;
  }

  function show(focus) {
    if(disposed)return;
    releaseScenes();
    mount.innerHTML=style+'<div class="discovery">'+modelPanel()+dockingPanel()+resultsPanel()+comparisonPanel()+'</div>';
    if(state.fold)disposers.push(kit.drawTrace(q('[data-disc=fold-canvas]'),state.fold.points,state.fold.links,{ribbon:true,colors:state.fold.points.map(p=>p.confidenceClass==='identical'?'#ace78a':'#eeb582')}));
    if(state.runs.length)disposers.push(renderPocket(kit,q('[data-disc=pose-canvas]'),currentRun(),currentPose()));
    const fieldEl=name=>q('[data-disc='+name+']');
    for(const fieldName of ['target','mode'])fieldEl(fieldName).onchange=e=>{
      state[fieldName]=e.target.value;state.fold=null;state.foldBusy=false;state.foldError=false;state.foldNotice='';state.receptor='computed-fold';clearDock();show(fieldName);
    };
    fieldEl('fold').onclick=runFold;
    fieldEl('dock').onclick=runDock;
    fieldEl('receptor').onchange=e=>{state.receptor=e.target.value;clearDock();show('receptor');};
    for(const name of ['seed','samples']) {
      fieldEl(name).oninput=e=>{state[name]=e.target.value;if(state.runs.length||state.dockBusy||state.dockNotice){clearDock();show(name);}};
    }
    for(const checkbox of mount.querySelectorAll('[data-disc-candidate]'))checkbox.onchange=e=>{
      const el=e.target; if(el.checked)state.ligands.add(el.value);else state.ligands.delete(el.value);
      clearDock();show();q('[data-disc-candidate][value="'+el.value+'"]')?.focus();
    };
    if(state.runs.length) {
      fieldEl('show-ligand').onchange=e=>{state.activeLigand=e.target.value;state.activePose=currentRun().poses[0].id;show('show-ligand');};
      fieldEl('show-pose').onchange=e=>{const chosen=currentRun().poses.find(p=>String(p.id)===e.target.value);if(chosen){state.activePose=chosen.id;show('show-pose');}};
      fieldEl('save').onclick=saveRun;
      fieldEl('export').onclick=()=>kit.download('helix-atlas-'+state.target.toLowerCase()+'-fold-dock.json',JSON.stringify({version:1,kind:snapshotType,input:inputRecord(),summary:snapshot(),fold:state.fold,docking:state.runs},null,2),'application/json');
    }
    for(const side of ['a','b'])if(fieldEl('compare-'+side))fieldEl('compare-'+side).onchange=e=>{
      state[side==='a'?'compareA':'compareB']=e.target.value;show('compare-'+side);
    };
    if(focus)fieldEl(focus)?.focus();
  }
  async function runFold() {
    const token=++revision;
    clearResults();state.fold=null;state.foldBusy=true;state.dockBusy=false;state.foldError=false;state.foldNotice='Computing the target alignment and model coordinates…';show();
    try {
      await nextPaint();if(!isCurrent(token))return;
      const params={target:state.target,mode:state.mode};
      const result=kit.runFold ? await kit.runFold(params) : predictFold(params);
      if(!isCurrent(token))return;
      if(result.mode!==params.mode || (result.id!==params.target && result.receptor?.target!==params.target))throw new Error('Returned fold does not match the selected protein and modeling method.');
      state.fold=result;state.foldNotice='Model ready for docking.';
    } catch(err) {if(isCurrent(token)){state.foldError=true;state.foldNotice=err.message||'The protein prediction could not complete.';}}
    finally {if(isCurrent(token)){state.foldBusy=false;show('fold');}}
  }
  async function runDock() {
    if(!state.fold||state.foldBusy||state.dockBusy)return;
    let params;
    try { params=settings(); } catch(err){state.dockError=true;state.dockNotice=err.message;show('dock');return;}
    const token=++revision,model=state.fold,ids=[...state.ligands];
    clearResults();state.dockBusy=true;state.dockNotice='Scoring '+ids.length+' candidate'+(ids.length===1?'':'s')+'…';show();
    try {
      const runs=[];
      for(const ligand of ids) {
        await nextPaint();if(!isCurrent(token))return;
        const options={...params,ligand};
        const result=kit.runDock ? await kit.runDock(options) : dockLigand(options,params.receptor==='computed-fold'?model:undefined);
        if(!isCurrent(token))return;
        if(result.target.id!==params.target || result.parameters.receptor!==params.receptor || result.ligand.id!==ligand)throw new Error('The scoring result does not match the selected target, receptor, and molecule.');
        if(params.receptor==='computed-fold') {
          const expectedSignature=model.coordinateSignature??model.receptor?.coordinateSignature;
          const resultMode=result.target.foldMode??result.parameters.mode;
          if(!expectedSignature || expectedSignature!==result.target.coordinateSignature)throw new Error('The docked receptor could not be matched to the protein coordinates shown above. Recompute the model before retrying.');
          if(resultMode!==params.mode)throw new Error('The docking service returned a different fold mode.');
        }
        if(!result.poses?.length)throw new Error('No docked poses returned for '+label(ligand)+'.');
        runs.push(result);
      }
      if(new Set(runs.map(r=>r.target.coordinateSignature)).size!==1)throw new Error('Candidate results refer to different receptor coordinate sets.');
      state.runs=runs;state.activeLigand=rank()[0].ligand.id;state.activePose=currentRun().poses[0].id;
      const placements=runs.reduce((sum,r)=>sum+r.sampling.total,0);
      state.dockNotice='Scored '+placements.toLocaleString()+' placements including local refinements across '+ids.length+' candidate'+(ids.length===1?'':'s')+'.';
    } catch(err) {if(isCurrent(token)){clearResults();state.dockError=true;state.dockNotice=err.message||'Docking could not complete.';}}
    finally {if(isCurrent(token)){state.dockBusy=false;show('dock');}}
  }
  async function saveRun() {
    const token=revision,summary=snapshot(),button=q('[data-disc=save]');button.disabled=true;
    try {
      await kit.record(state.target+' · '+summary.receptorLabel+' docking',inputRecord(),summary);
      if(isCurrent(token))state.recordNotice='Run saved to the lab notebook.';
    } catch(err){if(isCurrent(token))state.recordNotice=err.message||'The run could not be saved.';}
    finally {if(isCurrent(token))show('save');}
  }
  show();
  return ()=>{disposed=true;revision++;releaseScenes();};
}
