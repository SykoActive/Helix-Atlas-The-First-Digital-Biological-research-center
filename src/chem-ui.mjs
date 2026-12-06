import { listCompounds, describeCompound, convertCompound, convertMoleculeFile, prepareDataset, predictProperty } from './chemistry.mjs';
import {searchAlcohols} from './alcohol-design.mjs';

const compounds = listCompounds();
const options = (records, selected) => records.map(r => `<option value="${r.id}" ${r.id === selected ? 'selected' : ''}>${r.name}</option>`).join('');
const metrics = entries => '<div class="metrics">' + entries.map(([label,value]) => `<div class="metric"><span>${label}</span><strong>${value}</strong></div>`).join('') + '</div>';
const formatOptions = ['sdf','mol','smiles','csv','json'].map(fmt => `<option value="${fmt}">${fmt.toUpperCase()}</option>`).join('');
const extensions = {smiles:'smi', sdf:'sdf', mol:'mol', json:'json', csv:'csv'};
const mimes = {smiles:'chemical/x-daylight-smiles', sdf:'chemical/x-mdl-sdfile', mol:'chemical/x-mdl-molfile', csv:'text/csv', json:'application/json'};
const provenance = r => `<a href="${r.sourceUrl}" target="_blank" rel="noopener">${r.sourceUrl.startsWith('https://cameochemicals.noaa.gov/chris/') ? 'USCG CHRIS data sheet' : 'PubChem structure record'} ↗</a>`;
const panel = (title, content) => `<section class="panel"><div class="panel-head"><h2>${title}</h2></div>${content}</section>`;
const field = (label, control) => `<label class="field"><span>${label}</span>${control}</label>`;
const button = (action, label, primary = false) => `<button type="button" class="${primary ? 'primary' : 'secondary'}" data-action="${action}">${label}</button>`;
const table = (headers, rows) => '<div class="table-wrap"><table><thead><tr>' + headers.map(h => `<th scope="col">${h}</th>`).join('') + '</tr></thead><tbody>' + rows.map(row => '<tr>' + row.map(v => `<td>${v}</td>`).join('') + '</tr>').join('') + '</tbody></table></div>';
const select = (key, opts) => `<select data-key="${key}">${opts}</select>`;
const actionRow = (...buttons) => `<div class="controls">${buttons.join('')}</div>`;

function drawing(compound) {
  const x = compound.atoms.map(a => a.x), y = compound.atoms.map(a => -a.y);
  const xmin = Math.min(...x), xmax = Math.max(...x), ymin = Math.min(...y), ymax = Math.max(...y);
  const scale = Math.min(52, 445 / Math.max(1, xmax-xmin), 155 / Math.max(1, ymax-ymin));
  const pts = x.map((v, i) => [250 + (v-(xmax+xmin)/2)*scale, 108 + (y[i]-(ymax+ymin)/2)*scale]);
  const bonds = compound.bonds.map(({from,to,order}) => {
    const [x1,y1] = pts[from], [x2,y2] = pts[to], len = Math.hypot(x2-x1,y2-y1) || 1;
    const offsets = order === 2 ? [-2.4,2.4] : [0];
    return offsets.map(off => {
      const dx = off*(y2-y1)/len, dy = -off*(x2-x1)/len;
      return `<line x1="${x1+dx}" y1="${y1+dy}" x2="${x2+dx}" y2="${y2+dy}" stroke="#78949d" stroke-width="2.3"/>`;
    }).join('');
  }).join('');
  const atoms = compound.atoms.map(({element}, i) => {
    const [cx,cy] = pts[i], color = {C:'#b5d5ca',O:'#ffae92',N:'#92c5ff'}[element];
    return `<circle cx="${cx}" cy="${cy}" r="10" fill="#18252c"/><text x="${cx}" y="${cy+5}" text-anchor="middle" font-size="14" font-weight="600" fill="${color}">${element}</text>`;
  }).join('');
  return `<svg viewBox="0 0 500 215" width="100%" style="max-height:220px;background:#18252c;border-radius:8px;display:block" role="img" aria-label="Two-dimensional molecular graph of ${compound.name}">${bonds}${atoms}</svg>`;
}

function scatter(folds) {
  const vals = folds.flatMap(f => [f.predicted, f.observed]);
  const low = Math.floor(Math.min(...vals)/20)*20, high = Math.ceil(Math.max(...vals)/20)*20;
  const x = v => 47 + (v-low)/(high-low)*346, y = v => 165-(v-low)/(high-low)*135;
  const ticks = [low, (low+high)/2, high];
  const grid = ticks.map(v => `<path d="M${x(v)},30 V165 M47,${y(v)} H393" stroke="#385058" stroke-width=".7"/>
    <text x="${x(v)}" y="183" fill="#b9c9c8" text-anchor="middle">${v}</text><text x="39" y="${y(v)+4}" fill="#b9c9c8" text-anchor="end">${v}</text>`).join('');
  const points = folds.map(f => `<circle cx="${x(f.observed)}" cy="${y(f.predicted)}" r="4.2" fill="#77e4c4" stroke="#143f3e"><title>${f.compoundId}: reference ${f.observed} K, predicted ${f.predicted} K</title></circle>`).join('');
  return `<svg viewBox="0 0 420 213" width="100%" style="max-height:235px;background:#18252c;border-radius:8px" role="img" aria-label="Held-out boiling-point predictions plotted against USCG CHRIS reference temperatures in kelvins"><g font-size="11">
    ${grid}<line x1="47" x2="393" y1="165" y2="30" stroke="#85a7a6" stroke-dasharray="4 4"/>${points}
    <text x="220" y="204" text-anchor="middle" fill="#c7d6d5">Reference (K)</text><text x="10" y="96" text-anchor="middle" fill="#c7d6d5" transform="rotate(-90 10 96)">Predicted (K)</text></g></svg>`;
}

function handle(mount, action, fn) {
  mount.querySelector(`[data-action="${action}"]`).addEventListener('click', async () => {
    const status = mount.querySelector('[data-message]');
    if (status) status.textContent = '';
    try { await fn(); } catch (error) { if (status) status.textContent = error.message || 'This operation could not complete.'; }
  });
}
const key = (mount, name) => mount.querySelector(`[data-key="${name}"]`);

async function readFile(input) {
  const file = input.files?.[0];
  if (!file) return null;
  if (file.size > 131072) throw new Error('Choose a file under 128 KiB.');
  return file.text();
}
const statusLine = '<p class="run-status" data-message role="status" aria-live="polite"></p>';

function compoundsView(mount, kit) {
  mount.innerHTML = '<div class="grid2">' + panel('Molecule inspector', field('Reference compound', select('compound',options(compounds,'aspirin'))) + '<div data-properties></div>') +
    panel('Format conversion', field('Output format', select('format',formatOptions)) + field('Output preview', '<textarea readonly data-key="preview" rows="8" spellcheck="false"></textarea>') +
    actionRow(button('export','Download file',true),button('record','Save analysis')) +
    '<details style="margin-top:1em"><summary>Import a reference molecule</summary><p class="hint">Choose a file or paste one structure. SDF and MOL use neutral, heavy-atom V2000 graphs.</p>' +
    field('Input format',select('inputFormat',formatOptions)) + field('Molecule file','<input type="file" data-key="importFile" accept=".sdf,.mol,.smi,.smiles,.json,.csv,.txt">') +
    field('Molecular record','<textarea data-key="input" rows="4" spellcheck="false"></textarea>') + button('import','Load record') + '</details>' + statusLine) + '</div>';
  function update() {
    const r = describeCompound(key(mount,'compound').value);
    mount.querySelector('[data-properties]').innerHTML = drawing(r) +
      metrics([['Formula',r.formula],['Molar mass',r.molarMass+' g/mol'],['Heavy atoms',r.heavyAtoms]]) +
      table(['Neutral-graph descriptor','Value'],[['Donor sites',r.hydrogenBondDonors],['Acceptor sites',r.hydrogenBondAcceptors],['SMILES',`<code>${r.smiles}</code>`]]) +
      '<p class="hint">2D depiction with implicit hydrogens. '+provenance(r)+'</p>';
    key(mount,'preview').value = convertCompound(r.id, key(mount,'format').value);
  }
  key(mount,'compound').onchange = update;
  key(mount,'format').onchange = update;
  key(mount,'importFile').onchange = async event => {
    try {
      const text = await readFile(event.target);
      if (text === null) return;
      key(mount,'input').value = text;
      const ext = event.target.files[0].name.split('.').pop().toLowerCase();
      if (['sdf','mol','json','csv','smiles','smi'].includes(ext)) key(mount,'inputFormat').value = ext === 'smi' ? 'smiles' : ext;
    } catch (err) { mount.querySelector('[data-message]').textContent = err.message; }
  };
  handle(mount,'import',() => {
    const raw = key(mount,'input').value, format = key(mount,'inputFormat').value;
    const r = JSON.parse(convertMoleculeFile(raw,format,'json'));
    key(mount,'compound').value = r.id; update();
    mount.querySelector('[data-message]').textContent = 'Loaded ' + r.name + '.';
  });
  handle(mount,'export',() => {
    const id = key(mount,'compound').value, fmt = key(mount,'format').value;
    kit.download(id+'.'+extensions[fmt],convertCompound(id,fmt),mimes[fmt]);
  });
  handle(mount,'record',async () => {
    const r = describeCompound(key(mount,'compound').value);
    await kit.record('Compound inspection · '+r.name, {compound:r.id}, r);
    mount.querySelector('[data-message]').textContent = 'Analysis saved.';
  });
  update();
}

function datasetsView(mount, kit) {
  const sample = 'name,smiles\nEthanol,CCO\nAspirin,CC(=O)Oc1ccccc1C(=O)O\nGlycerol,OCC(O)CO\nEthanol,OCC\nUnknown,?';
  mount.innerHTML = '<div class="grid2">' + panel('Source records', field('CSV or compound list', '<textarea data-key="source" rows="8" spellcheck="false"></textarea>') +
    field('Load a text file','<input data-key="file" type="file" accept=".csv,.smi,.smiles,.txt,text/plain,text/csv">') +
    '<p class="hint">Use library IDs, listed SMILES, or CSV with a name, ID, or SMILES column. The output contains canonical descriptors.</p>' +
    actionRow(button('prepare','Prepare dataset',true),button('sample','Load example')) + statusLine) +
    panel('Prepared dataset','<div data-results></div>') + '</div>';
  let result = null;
  key(mount,'source').value = sample;
  function clear() {
    result = null;
    mount.querySelector('[data-results]').innerHTML = '<p class="hint">Prepare the source records to inspect accepted rows and line-level issues.</p>';
  }
  function analyze() {
    result = prepareDataset(key(mount,'source').value);
    const summary = result.summary;
    let markup = metrics([['Accepted',summary.accepted],['Duplicates',summary.duplicates],['Invalid',summary.rejected]]);
    if (result.rows.length) markup += table(['Compound','Formula','Mass (g/mol)'],result.rows.map(r => [r.name,r.formula,r.molarMass]));
    if (result.issues.length) markup += '<details open><summary>Row issues</summary>' + table(['Line','Issue'],result.issues.slice(0,80).map(issue => [issue.line,kit.esc(issue.message)])) + (result.issues.length > 80 ? '<p class="hint">Showing the first 80 issues.</p>' : '')+'</details>';
    if (result.rows.length) markup += actionRow(button('export','Download CSV'),button('record','Save preparation'));
    mount.querySelector('[data-results]').innerHTML = markup;
    if (!result.rows.length) return;
    handle(mount,'export',()=>kit.download('prepared-compounds.csv',result.csv,mimes.csv));
    handle(mount,'record',async () => {
      await kit.record('Dataset preparation', {inputRows:summary.total, accepted:result.rows.map(r=>r.id)}, {rows:result.rows,summary, issues:result.issues.slice(0,80)});
      mount.querySelector('[data-message]').textContent = 'Preparation saved.';
    });
  }
  key(mount,'source').oninput = clear;
  key(mount,'file').onchange = async event => {
    try { const text = await readFile(event.target); if (text !== null) { key(mount,'source').value = text; clear(); } }
    catch (err) { mount.querySelector('[data-message]').textContent = err.message; }
  };
  handle(mount,'sample',() => { key(mount,'source').value = sample; analyze(); });
  handle(mount,'prepare',analyze);
  analyze();
}

function propertiesView(mount, kit) {
  const alcohols = compounds.filter(r => r.modelEligible);
  mount.innerHTML = '<div class="grid2">' + panel('Boiling-point regression',
    field('Compound to predict',select('held',options(alcohols,'ethanol'))) +
    '<details style="margin:1em 0"><summary>Training references</summary><p class="hint">Select four or more. The selected prediction compound is always withheld from its fit.</p>' +
    alcohols.map(r => `<label style="display:inline-flex;align-items:center;gap:.4em;margin:.2em .7em .2em 0"><input type="checkbox" value="${r.id}" data-training checked>${r.name}</label>`).join('') +
    '</details>' + actionRow(button('fit','Fit model',true),button('saveModel','Save model run')) + statusLine + '<div data-fit></div>') +
    panel('Cross-validation','<div data-validation></div>')+'</div>';
  let prediction;
  function fit() {
    const ids = [...mount.querySelectorAll('[data-training]:checked')].map(el => el.value);
    prediction = predictProperty(key(mount,'held').value,ids);
    const r = prediction;
    mount.querySelector('[data-fit]').innerHTML = metrics([['Predicted',r.predicted+' K'],['USCG reference',r.measured+' K'],['Signed error',r.errorK+' K']]) +
      `<p class="hint">Fit on ${r.trainingIds.length} compounds using carbon count. CHRIS reports the 1 atm boiling point without a numerical uncertainty. ${r.extrapolation ? 'The selected compound lies outside the training carbon range.' : 'The selected compound lies within the training carbon range.'} ${provenance(r)}</p>`;
    mount.querySelector('[data-validation]').innerHTML = metrics([['Held-out MAE',r.validation.mae+' K'],['RMSE',r.validation.rmse+' K'],['Mean baseline MAE',r.validation.baselineMae+' K']]) + scatter(r.validation.folds) +
      '<p class="hint">Each point is one held-out reference. The dashed line marks agreement. The mean-only baseline uses each training fold’s average.</p>' +
      '<details><summary>Fold results</summary>'+table(['Held out','Reference K','Predicted K','Error K'],r.validation.folds.map(f => [f.compoundId,f.observed,f.predicted,f.error]))+'</details>';
  }
  function clear() {
    prediction = null;
    mount.querySelector('[data-fit]').innerHTML = '<p class="hint">Fit the model with these settings.</p>';
    mount.querySelector('[data-validation]').replaceChildren();
  }
  mount.querySelectorAll('select,input').forEach(el => el.onchange = clear);
  handle(mount,'fit',fit);
  handle(mount,'saveModel',async () => {
    if (!prediction) fit();
    await kit.record('Boiling-point model · '+prediction.compoundId,{compound:prediction.compoundId,trainingIds:prediction.trainingIds,validationIds:prediction.validation.folds.map(f=>f.compoundId)},prediction);
    mount.querySelector('[data-message]').textContent = 'Model run saved.';
  });
  fit();
}

function designView(mount, kit) {
  mount.innerHTML = '<div class="grid2">' + panel('Search objective',
    field('Search space',select('mode','<option value="linear">Linear C1–C10 alcohols</option><option value="branched">Generate C1–C8 alcohol isomers</option>')) +
    field('Target molar mass (g/mol)','<input data-key="mass" type="number" min="0.001" max="1000" step="any" value="100">') +
    field('Tolerance (± g/mol)','<input data-key="tolerance" type="number" min="0" max="1000" step="any" value="10">') +
    '<div data-branch-settings hidden>'+field('Target carbon branch points',select('targetBranches','<option>0</option><option selected>1</option><option>2</option><option>3</option>'))+
    field('Branch penalty per point','<input data-key="branchWeight" type="number" min="0" max="10" step="any" value="1">')+
    field('Maximum graph expansions','<input data-key="budget" type="number" min="1" max="200" step="1" value="32">')+'</div>'+
    field('Ranked structures',select('limit',[3,5,10].map(n=>`<option ${n===5?'selected':''}>${n}</option>`).join(''))) +
    actionRow(button('search','Run search',true),button('saveSearch','Save search')) + statusLine + '<div data-path></div>') +
    panel('Candidate ranking','<div data-ranking></div>')+'</div>';
  let result, settings;
  function run() {
    settings = { targetMass:key(mount,'mass').valueAsNumber, tolerance:key(mount,'tolerance').valueAsNumber, limit:Number(key(mount,'limit').value) };
    if (key(mount,'mode').value==='branched') {
      Object.assign(settings,{mode:'branched',targetBranches:Number(key(mount,'targetBranches').value),branchWeight:key(mount,'branchWeight').valueAsNumber,budget:key(mount,'budget').valueAsNumber});
      result = searchAlcohols(settings);
      mount.querySelector('[data-path]').innerHTML = '<h3>Path to the top graph</h3>'+table(['Step','SMILES','Score'],result.iterations.map((r,i)=>[i,r.smiles,r.score]))+
        '<p class="hint">'+result.method+'</p>';
      mount.querySelector('[data-ranking]').innerHTML = drawing(result.best)+metrics([['Unique structures',result.totalCandidates],['Graphs expanded',result.expanded],['Within mass tolerance',result.matches]])+
        table(['SMILES','Mass (g/mol)','Carbon branches','Score'],result.candidates.map(r=>[r.smiles,r.molarMass,r.branchPoints,r.score]))+
        '<p class="hint">'+(result.exhaustive?'All graphs in this family were visited.':'The ranking covers the graphs visited within the expansion budget.')+' '+result.domain+'</p>'+button('exportRank','Download search');
      handle(mount,'exportRank',()=>kit.download('generated-alcohols.json',JSON.stringify({settings,result},null,2),mimes.json));
      return;
    }
    result = searchAlcohols(settings);
    mount.querySelector('[data-path]').innerHTML = '<h3>Accepted steps</h3>'+table(['Step','Homolog','Error (g/mol)'],result.iterations.map(r=>[r.step,r.name,r.massError])) +
      '<p class="hint">The search starts at ethanol and adds or removes one carbon when the mass error decreases.</p>';
    const best = result.best;
    mount.querySelector('[data-ranking]').innerHTML = drawing(describeCompound(best.id)) + metrics([['Closest',best.name],['Mass error',best.massError+' g/mol'],['In tolerance',result.matches+' of '+result.totalCandidates]]) +
      table(['Homolog','Mass (g/mol)','Error','In range'],result.candidates.map(r=>[r.name,r.molarMass,r.massError,r.withinTolerance?'Yes':'No'])) +
      '<p class="hint">The ranking checks every known C1–C10 linear alcohol against the same objective.</p>' + button('exportRank','Download ranking');
    handle(mount,'exportRank',()=>kit.download('mass-ranked-homologs.csv','rank,id,smiles,molarMass,massError,withinTolerance\n'+result.candidates.map((r,i)=>[i+1,r.id,r.smiles,r.molarMass,r.massError,r.withinTolerance].join(',')).join('\n')+'\n',mimes.csv));
  }
  function clear() {
    result = null;
    mount.querySelector('[data-branch-settings]').hidden = key(mount,'mode').value!=='branched';
    mount.querySelector('[data-message]').textContent = '';
    mount.querySelector('[data-path]').replaceChildren();
    mount.querySelector('[data-ranking]').innerHTML = '<p class="hint">Run the search with these settings.</p>';
  }
  mount.querySelectorAll('input,select').forEach(el=>el.oninput = clear);
  handle(mount,'search',run);
  handle(mount,'saveSearch',async () => {
    if (!result) run();
    await kit.record('Molar-mass search · '+settings.targetMass+' g/mol',settings,result);
    mount.querySelector('[data-message]').textContent = 'Search saved.';
  });
  run();
}

export function renderChemView(view, mount, kit) {
  const pages = {compounds:compoundsView,datasets:datasetsView,properties:propertiesView,design:designView};
  if (!Object.hasOwn(pages, view)) throw new Error('Unknown chemistry view.');
  pages[view](mount, kit);
}
