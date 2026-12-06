import {comparePoses} from './poses.mjs';
import {renderFlexibility} from './flexibility-ui.mjs';
import {analyzeDynamics, getStructure} from './molecular.mjs';
import {compareLigands} from './ligand-comparison.mjs';

const aqua = '#69d9c8';
const gold = '#efb56d';
const steel = '#8496a9';
const blue = '#6898ef';
const css = `<style>
.ha-model {display:grid;gap:16px}
.ha-model .model-columns {display:grid;grid-template-columns:minmax(0,1.55fr) minmax(240px,1fr);gap:16px;align-items:start}
.ha-model .panel {min-width:0}
.ha-model .model-viewer {position:relative;min-height:280px;overflow:hidden;background:#101d29;border-radius:9px}
.ha-model .model-viewer canvas {width:100%;height:300px;display:block;touch-action:none}
.ha-model .model-legend,.ha-model .model-actions {display:flex;align-items:center;gap:12px;flex-wrap:wrap}
.ha-model .model-legend {margin:12px 0 6px;font-size:.8rem}
.ha-model .model-legend span {display:inline-flex;align-items:center;gap:5px}
.ha-model .model-mark {width:.68rem;height:.68rem;display:inline-block;border-radius:50%;background:var(--tone)}
.ha-model .model-actions {margin:.7rem 0}
.ha-model .model-actions label {display:inline-flex;align-items:center;gap:6px}
.ha-model .model-actions input[type=checkbox],.ha-model [type=radio] {width:auto;min-width:0}
.ha-model .model-inputs {display:grid;gap:10px;grid-template-columns:repeat(2,minmax(0,1fr))}
.ha-model .model-inputs label {display:grid;gap:5px}
.ha-model .model-inputs input {width:100%;box-sizing:border-box}
.ha-model .model-scrub {display:grid;grid-template-columns:auto minmax(80px,1fr) auto;gap:12px;align-items:center;margin:12px 0}
.ha-model .model-scrub input {width:100%}
.ha-model .model-table tr[data-selected=true] {background:rgba(96,169,189,.11)}
.ha-model .model-table label {display:flex;align-items:center;gap:7px;white-space:nowrap;cursor:pointer}
.ha-model .model-table td,.ha-model .model-table th {white-space:nowrap}
.ha-model .model-plot {width:100%;height:auto;display:block;max-height:225px}
.ha-model .model-plot text {font-size:11px;font-family:inherit;fill:currentColor}
.ha-model .model-stats {display:flex;flex-wrap:wrap;gap:12px 25px;margin:12px 0}
.ha-model .model-stats span {display:grid;gap:3px}
.ha-model .model-stats small {font-size:.77rem;opacity:.78}
.ha-model .model-stats b {font-variant-numeric:tabular-nums}
.ha-model .model-notice {min-height:1.25em;font-size:.84rem}
.ha-model .model-parameters {margin:12px 0 0}
.ha-model .model-parameters summary {cursor:pointer}
@media(max-width:760px){.ha-model .model-columns{grid-template-columns:1fr}.ha-model .model-viewer canvas{height:240px}}
</style>`;

const mark = (color, label) => `<span><i class="model-mark" style="--tone:${color}"></i>${label}</span>`;
const stat = (label, value) => `<span><small>${label}</small><b>${value}</b></span>`;
const source = (label, url) => `<a href="${url}" target="_blank" rel="noopener noreferrer">${label}</a>`;
function modelPanel(content) { return `<section class="panel">${content}</section>`; }
function actions() {
  return '<div class="model-actions"><button type="button" class="primary" data-save>Save run</button><button type="button" class="secondary" data-export>Download JSON</button></div><div data-status class="model-notice run-status" role="status" aria-live="polite"></div>';
}
function wireActions(root, kit, title, snapshot, filename) {
  const button = root.querySelector('[data-save]');
  const status = root.querySelector('[data-status]');
  button.onclick = async () => {
    button.disabled = true;
    try {
      const {input, result} = snapshot();
      await kit.record(title, input, result);
      status.textContent = 'Run saved.';
    } catch (error) {
      status.textContent = error.message || 'Saving failed. Use Download JSON to keep a copy.';
    } finally {
      button.disabled = false;
    }
  };
  root.querySelector('[data-export]').onclick = () => {
    const output = snapshot();
    kit.download(filename, JSON.stringify(output, null, 2), 'application/json');
    status.textContent = 'JSON export prepared.';
  };
}

function encodePdb(pose, bonds) {
  const rows = ['REMARK 900 HELIX ATLAS ' + pose.label.toUpperCase(), 'REMARK 900 SOURCE 3HS4 CHAIN A AZM 701', 'REMARK 900 COORDINATES AND CONNECTIVITY ONLY; B FACTORS SET TO ZERO'];
  for (const a of pose.atoms) {
    const xyz = [a.x, a.y, a.z].map(v => v.toFixed(3).padStart(8)).join('');
    rows.push('HETATM' + String(a.serial).padStart(5) + '  ' + a.name.padEnd(3) + ' AZM A 701    ' + xyz + '  1.00  0.00          ' + a.element.padStart(2));
  }
  for (let i=0; i<pose.atoms.length; i++) {
    const adjacent=bonds.filter(pair=>pair.includes(i)).map(([a,b])=>pose.atoms[a===i?b:a].serial);
    if (adjacent.length) rows.push('CONECT'+[pose.atoms[i].serial,...adjacent].map(n=>String(n).padStart(5)).join(''));
  }
  return rows.concat('END').join('\n') + '\n';
}

function renderPoses(mount, kit) {
  mount.innerHTML = css + `<div class="ha-model"><div class="model-columns">
    ${modelPanel(`<div class="panel-head"><h3>Binding pocket</h3></div>
    <div class="viewer model-viewer"><canvas data-scene role="img" aria-label="Acetazolamide pose in the carbonic anhydrase II binding pocket"></canvas></div>
    <div class="model-legend">${mark(aqua,'Selected ligand')}${mark(steel,'Protein')}${mark(gold,'Zinc')}${mark(blue,'Crystal overlay')}</div>
    <div class="model-actions"><label><input data-overlay type="checkbox" checked> Overlay crystal ligand</label><button type="button" class="secondary" data-pdb>Download pose PDB</button></div>
    <div class="model-stats" data-pose-stats></div>`)}
    ${modelPanel(`<div class="panel-head"><h3>Local redocking</h3></div><p>Sample ligand rotations and translations around the deposited acetazolamide site in human carbonic anhydrase II.</p>
      <form data-search><div class="model-inputs"><label>Random seed<input name="seed" type="number" min="0" max="4294967295" step="1" value="17" required></label><label>Trial poses<input name="samples" type="number" min="1" max="1500" step="1" value="240" required></label></div>
      <div class="model-actions"><button type="submit" class="primary">Run pose search</button></div></form>
      <p class="hint">The geometry score penalizes steric overlap and deviations from zinc coordination. Lower values are better.</p>
      <div class="model-parameters"><b>Experimental reference</b><p>AZM 701 · chain A · 1.10 Å X-ray diffraction. ${source('PDB 3HS4','https://www.rcsb.org/structure/3HS4')}</p></div>`)}
    </div>
    ${modelPanel(`<div class="panel-head"><h3>Pose comparison</h3><label>Order <select data-order><option value="score">Geometry penalty</option><option value="neuralRmsd">Neural estimate</option><option value="rmsd">Actual RMSD</option></select></label></div>
    <div class="table-wrap"><table class="model-table"><thead><tr><th>Pose</th><th>Geometry penalty</th><th>Neural RMSD (Å)</th><th>Actual RMSD (Å)</th><th>Clashes</th></tr></thead><tbody data-poses></tbody></table></div>
    <p class="hint">Actual RMSD measures displacement from the deposited ligand in the receptor frame. The neural network estimates that displacement from 25 ligand–pocket distances.</p>
    <details class="model-parameters"><summary>Neural model and validation</summary><p data-neural></p><p>Both datasets use rigid displacements of this same complex. These scores describe pose geometry. Binding affinity and activity require separate evidence.</p></details>
    ${actions()}`)}
    ${modelPanel(`<div class="panel-head"><h3>Compare bound ligands</h3><label>Contact radius <select data-ligand-cutoff><option value="3">3 Å</option><option value="3.5">3.5 Å</option><option value="4" selected>4 Å</option><option value="4.5">4.5 Å</option><option value="5">5 Å</option></select></label></div>
    <p>Compare two experimental structures of the same human enzyme. Each row uses its own crystal coordinates.</p>
    <div class="table-wrap"><table class="model-table"><thead><tr><th>Compound</th><th>Crystal structure</th><th>Ligand atoms</th><th>Zn–N (Å)</th><th>Contact pairs</th><th>Contact residues</th></tr></thead><tbody data-ligands></tbody></table></div>
    <p data-shared class="hint"></p><p class="hint">Contact counts cover protein and ligand heavy atoms, excluding solvent and zinc. Ligand size and contact radius influence the counts.</p>
    <div class="model-actions"><button class="secondary" type="button" data-save-ligands>Save ligand comparison</button><button class="secondary" type="button" data-export-ligands>Download comparison JSON</button></div><div class="model-notice" role="status" data-ligand-status></div>`)}</div>`;
  let run = comparePoses(), selected = run.poses[0], stop = null;
  const q = name => mount.querySelector(name);
  function display() {
    const ref = run.reference;
    // Render the closest shell to keep the ligand visible. Scoring uses the full stored pocket.
    const shell = ref.pocket.filter(a => a.element === 'ZN' || ref.ligand.some(b => Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z) < 4.8));
    const points = [...shell, ...selected.atoms];
    const colors = shell.map(a => a.element === 'ZN' ? gold : steel).concat(selected.atoms.map(() => aqua));
    const radii = shell.map(a => a.element === 'ZN' ? 5.5 : 2.2).concat(selected.atoms.map(() => 4));
    const links = [];
    for (let i=0;i<shell.length;i++) {
      const a = shell[i];
      for (let j=0;j<i;j++) {
        const b = shell[j];
        if (a.residue === b.residue && Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z) < 1.9) links.push([i,j]);
      }
    }
    for (const [i,j] of ref.bonds) links.push([shell.length+i,shell.length+j]);
    if (q('[data-overlay]').checked && selected.kind !== 'experimental') {
      const offset = points.length;
      points.push(...ref.ligand);
      colors.push(...ref.ligand.map(() => blue));
      radii.push(...ref.ligand.map(() => 2.4));
      for(const [i,j] of ref.bonds) links.push([offset+i,offset+j]);
    }
    stop = kit.drawTrace(q('[data-scene]'), points, links, {colors,radii});
    q('[data-pose-stats]').innerHTML = stat('Displayed',selected.label) + stat('N1–Zn distance',selected.zincDistance.toFixed(2) + ' Å') + stat('Closest protein contact',selected.nearestContact.toFixed(2) + ' Å');
  }
  function updateRows() {
    const key = q('[data-order]').value;
    const poses = [run.reference, ...[...run.poses].sort((a,b) => a[key] - b[key])];
    q('[data-poses]').innerHTML = poses.map(p => `<tr data-selected="${p.id === selected.id}"><td><label><input type="radio" name="atlas-selected-pose" value="${p.id}" ${p.id === selected.id ? 'checked' : ''}>${p.label}</label></td><td>${p.score.toFixed(4)}</td><td>${p.neuralRmsd.toFixed(3)}</td><td>${p.rmsd.toFixed(3)}</td><td>${p.clashes}</td></tr>`).join('');
    for(const input of q('[data-poses]').querySelectorAll('input')) input.onchange = () => {
      selected = poses.find(p => p.id === input.value);
      for(const tr of q('[data-poses]').rows) tr.dataset.selected = tr.contains(input);
      display();
    };
  }
  q('[data-search]').onsubmit = e => {
    e.preventDefault();
    const inputs = new FormData(e.target);
    try {
      run = comparePoses({seed: Number(inputs.get('seed')), samples: Number(inputs.get('samples'))});
      selected = run.poses[0];
      updateRows(); display();
      q('[data-status]').textContent = `Scored ${run.parameters.samples} trial poses. Showing ${run.poses.length} distinct candidates.`;
    } catch (error) { q('[data-status]').textContent = error.message; }
  };
  q('[data-order]').onchange = updateRows;
  q('[data-overlay]').onchange = display;
  let comparison;
  function updateComparison() {
    comparison=compareLigands({cutoff:Number(q('[data-ligand-cutoff]').value)});
    q('[data-ligands]').innerHTML=comparison.compounds.map(c=>`<tr><th scope="row">${c.compound}</th><td>${source(c.pdbId,c.source)} · ${c.resolutionAngstrom.toFixed(2)} Å</td><td>${c.ligandHeavyAtoms}</td><td>${c.zincDistance.toFixed(2)}</td><td>${c.contactPairs}</td><td>${c.contactingResidues}</td></tr>`).join('');
    q('[data-shared]').textContent='Residues contacting both ligands at '+comparison.cutoff+' Å: '+comparison.sharedResidues.join(', ')+'.';
    q('[data-ligand-status]').textContent='';
  }
  q('[data-ligand-cutoff]').onchange=updateComparison;
  q('[data-export-ligands]').onclick=()=>kit.download('human-ca2-ligand-comparison.json',JSON.stringify(comparison,null,2),'application/json');
  q('[data-save-ligands]').onclick=async e=>{
    const button=e.currentTarget;
    button.disabled=true;
    try {
      await kit.record('Carbonic anhydrase II bound ligands',{cutoff:comparison.cutoff,pdbIds:comparison.compounds.map(c=>c.pdbId)},comparison);
      q('[data-ligand-status]').textContent='Comparison saved.';
    } catch(error) {q('[data-ligand-status]').textContent=error.message;}
    finally {button.disabled=false;}
  };
  updateComparison();
  q('[data-pdb]').onclick = () => kit.download('3hs4-' + selected.id + '.pdb',encodePdb(selected, run.reference.bonds),'chemical/x-pdb');
  const m = run.neuralModel.metrics;
  q('[data-neural]').textContent = `Two hidden layers of 24 and 12 ReLU units. Trained on ${m.trainCount.toLocaleString('en-US')} synthetic displacements. On ${m.testCount.toLocaleString('en-US')} held-out draws the mean absolute error was ${m.mae.toFixed(3)} Å, compared with ${m.baselineMae.toFixed(3)} Å for the constant training-median prediction.`;
  wireActions(mount,kit,'Acetazolamide pose comparison',() => ({input:{...run.parameters,pdbId:'3HS4',selected:selected.id},result:run}),'3hs4-pose-comparison.json');
  updateRows(); display();
  return () => stop?.();
}

function chart(series, yLabel, xLabel, selected) {
  const w=580, h=184, x0=48, x1=w-10, y0=12, y1=h-36;
  const ymax=Math.max(0.001,...series.flatMap(s=>s.values));
  const n=series[0].values.length;
  const xp=i=>x0+(x1-x0)*i/Math.max(1,n-1);
  const yp=v=>y1-(y1-y0)*v/ymax;
  const ticks=[0,0.5,1].map(t=>`<line x1="${x0}" x2="${x1}" y1="${yp(ymax*t)}" y2="${yp(ymax*t)}" stroke="currentColor" opacity=".15"/><text x="${x0-6}" y="${yp(ymax*t)+4}" text-anchor="end">${(t*ymax).toFixed(ymax<1?3:1)}</text>`).join('');
  const lines=series.map(s=>`<polyline points="${s.values.map((v,i)=>xp(i).toFixed(2)+','+yp(v).toFixed(2)).join(' ')}" fill="none" stroke="${s.color}" stroke-width="2.5" stroke-linejoin="round"/>`).join('');
  const indicator=selected==null?'':`<line y1="${y0}" y2="${y1}" x1="${xp(selected)}" x2="${xp(selected)}" stroke="currentColor" opacity=".45" stroke-dasharray="3 3"/><circle cx="${xp(selected)}" cy="${yp(series[0].values[selected])}" r="3.4" fill="${series[0].color}"/>`;
  return `<svg role="img" aria-label="${yLabel} by ${xLabel}" class="model-plot" viewBox="0 0 ${w} ${h}">${ticks}${lines}${indicator}<text x="${x0}" y="${y1+15}">1</text><text x="${x1}" y="${y1+15}" text-anchor="end">${n}</text><text x="${(x0+x1)/2}" y="${h-3}" text-anchor="middle">${xLabel}</text></svg>`;
}

function renderDynamics(mount, kit) {
  mount.innerHTML = css + `<div class="ha-model"><div class="model-columns">
    ${modelPanel(`<div class="panel-head"><h3>Ubiquitin relaxation</h3></div>
    <div class="viewer model-viewer"><canvas data-scene role="img" aria-label="Simulated ubiquitin C-alpha backbone"></canvas></div>
    <div class="model-scrub"><button type="button" class="secondary" data-play>Play</button><input data-frame type="range" min="0" max="24" step="1" value="0" aria-label="Trajectory frame"><output data-readout></output></div>
    <div data-frame-stats class="model-stats"></div>`)}
    ${modelPanel(`<div class="panel-head"><h3>Spring network</h3></div>
    <p>Displace the terminal Gly76 by 1 Å, then follow how the connected backbone relaxes toward its crystal coordinates.</p>
    <form data-network><label class="field">Contact radius (Å)<input name="cutoff" type="number" min="6" max="12" step="0.1" value="7" required></label>
    <div class="model-actions"><button type="submit" class="primary">Recalculate network</button></div></form>
    <div data-metrics class="model-stats"></div><p class="hint">Time is dimensionless. Each frame contains 76 C-alpha positions from a coarse-grained harmonic model.</p>
    <p>${source('PDB 1UBQ','https://www.rcsb.org/structure/1UBQ')} · ${source('Gaussian network method','https://doi.org/10.1016/S1359-0278(97)00024-2')}</p>`)}
    </div><div class="model-columns">
    ${modelPanel(`<div class="panel-head"><h3>Relative fluctuation by residue</h3></div>
    <div data-fluctuations></div><div class="model-legend">${mark('#228b82','Modeled fluctuation')}${mark('#b57c35','Deposited B factor')}</div>
    <p class="hint">Each curve is normalized to its own mean. Crystal B factors also reflect disorder, packing and refinement.</p>
    <label>Inspect residue <select data-residue></select></label><div class="model-stats" data-residue-detail></div>`)}
    ${modelPanel(`<div class="panel-head"><h3>Trajectory displacement</h3></div><div data-trajectory></div>
    <p class="hint">Backbone RMSD (Å) from the deposited structure at each saved frame. Move the frame control to inspect a point.</p>${actions()}`)}
    </div></div>`;
  const q=name=>mount.querySelector(name);
  const structure=getStructure('ubiquitin');
  let run=analyzeDynamics('ubiquitin',{cutoff:7}), index=0, timer=null, stop=null;
  function pause() { if (timer!==null) { clearInterval(timer); timer=null; } q('[data-play]').textContent='Play'; }
  function frame() {
    const f=run.frames[index];
    q('[data-readout]').textContent=(index+1)+' / '+run.frames.length;
    q('[data-frame]').value=index;
    q('[data-frame-stats]').innerHTML=stat('Model time',f.time.toFixed(3))+stat('Backbone RMSD',f.rmsd.toFixed(4)+' Å');
    const colors=structure.points.map((p,i)=>i===75?gold:p.secondaryStructure.includes('helix')?blue:aqua);
    stop=kit.drawTrace(q('[data-scene]'),f.points,structure.links,{colors,radii:f.points.map((_,i)=>i===75?4.5:2.7)});
    q('[data-trajectory]').innerHTML=chart([{color:'#228b82',values:run.frames.map(v=>v.rmsd)}],'RMSD in angstroms','Frame',index);
  }
  function residue() {
    const r=run.points[Number(q('[data-residue]').value)];
    q('[data-residue-detail]').innerHTML=stat('Modeled / mean',r.value.toFixed(2))+stat('B / mean',r.observedRelativeB.toFixed(2))+stat('Contacts',r.contacts);
  }
  function charts() {
    q('[data-metrics]').innerHTML=stat('Springs',run.metrics.contacts)+stat('B-factor Pearson r',run.metrics.pearsonWithBFactor.toFixed(3));
    q('[data-fluctuations]').innerHTML=chart([{color:'#228b82',values:run.points.map(p=>p.value)},{color:'#b57c35',values:run.points.map(p=>p.observedRelativeB)}],'Relative fluctuation','Residue');
    residue();frame();
  }
  q('[data-residue]').innerHTML=structure.points.map((r,i)=>`<option value="${i}">${r.label}</option>`).join('');
  q('[data-residue]').onchange=residue;
  q('[data-network]').onsubmit=e=>{
    e.preventDefault();pause();
    try {
      run=analyzeDynamics('ubiquitin',{cutoff:Number(new FormData(e.target).get('cutoff'))});
      index=0; charts();
      q('[data-status]').textContent='Recalculated '+run.metrics.contacts+' springs at '+run.cutoff+' Å.';
    } catch(error) { q('[data-status]').textContent=error.message; }
  };
  q('[data-frame]').oninput=e=>{pause();index=Number(e.target.value);frame();};
  q('[data-play]').onclick=()=>{
    if(timer!==null){pause();return;}
    if (index===run.frames.length-1) {index=0;frame();}
    q('[data-play]').textContent='Pause';
    timer=setInterval(()=>{ index++;frame();if(index===run.frames.length-1)pause(); },220);
  };
  wireActions(mount,kit,'Ubiquitin elastic-network dynamics',()=>({input:{pdbId:'1UBQ',cutoff:run.cutoff,selectedFrame:index+1},result:run}),'1ubq-dynamics.json');
  charts();
  const flexPanel=document.createElement('div');mount.append(flexPanel);renderFlexibility(flexPanel,kit);
  return ()=>{pause();stop?.();};
}

export function renderModelView(view, mount, kit) {
  if (view === 'poses') return renderPoses(mount, kit);
  if (view === 'dynamics') return renderDynamics(mount, kit);
  throw new RangeError('Unknown modeling view.');
}
