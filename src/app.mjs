import {drawTrace} from './viewer.mjs';
import {renderChemView} from './chem-ui.mjs';
import {renderModelView} from './model-ui.mjs';
import {renderRnaView} from './rna-ui.mjs';
import {renderDiscoveryView} from './discovery-ui.mjs';
import {researchClient} from './research-client.mjs';
import {getStructure,referenceCatalog,analyzeSequence} from './molecular.mjs';
import {complexCatalog,inspectComplex,predictedStructure} from './complexes.mjs';
import {sourceFiles} from './generated-source.mjs';

const views = {
  structure:['Structural biology','Structure explorer','Inspect experimental structures and a published AI prediction in three dimensions.','structure'],
  discovery:['Structural biology','Fold & dock','Build a protein model, dock candidate molecules, and compare their predicted poses.','discovery'],
  sequence:['Structural biology','Sequence analysis','Read a reference sequence and measure its composition and recurring patterns.','sequence'],
  folding:['Structural biology','RNA folding','Predict base pairing in teaching RNAs and inspect competing folds.','folding'],
  dynamics:['Structural biology','Molecular dynamics','Explore ubiquitin motion and predict residue flexibility in human carbonic anhydrases.','dynamics'],
  poses:['Structural biology','Binding poses','Compare candidate orientations of acetazolamide in human carbonic anhydrase II.','poses'],
  compounds:['Cheminformatics','Compound library','Inspect molecular structures, calculate descriptors and convert chemical records.','compounds'],
  datasets:['Cheminformatics','Dataset preparation','Resolve compound identities and prepare a reproducible descriptor table.','datasets'],
  properties:['Cheminformatics','Property models','Fit a boiling-point model and examine its held-out errors.','properties'],
  design:['Cheminformatics','Molecular design','Generate alcohol structures and rank them by molar mass and carbon branching.','design'],
  notebook:['Research records','Lab notebook','Reopen a saved result with its inputs, method and output.','notebook'],
  methods:['Research records','Methods & code','Inspect the algorithms, source records and executable research workflows.','methods']
};
const paths = {
  discovery:'M4 7l4-4 5 2 1 6-5 3-5-3z M14 11l4 3 M17 14l3-1 2 3-2 4-4-1-1-3z',
  structure:'M5 6l7-3 7 4v9l-7 4-7-4z M5 6l7 5 7-4 M12 11v9',
  sequence:'M5 3c0 7 14 9 14 18 M19 3c0 7-14 9-14 18 M7 5h10 M8 18h8 M9 9h6 M9 15h6',
  folding:'M4 17l4-5c3-4 5-8 8-7s4 4 2 6-4 2-5 1 M7 16l4 3 M9 13l4 3 M4 19l3 2',
  dynamics:'M2 12h4l3-7 5 13 3-8 2 2h3',poses:'M5 6l6 3 6-5 M11 9l2 8 7 2 M4 17l9 0 M3 5h3v3H3z M16 2h3v3h-3z M18 17h3v3h-3z',
  compounds:'M6 5l6-2 6 4v8l-6 4-6-4z M18 7l4-2 M6 15l-4 3 M9 6l3-1',
  datasets:'M3 4h18v16H3z M3 9h18 M3 14h18 M9 4v16',properties:'M3 20V4 M3 20h18 M6 15l4-5 4 2 5-7',design:'M10 3h4 M11 3v6l-6 10q-1 2 2 2h11q2 0 1-2L13 9V3 M8 15h8',notebook:'M5 3h14v18H5z M8 3v18 M11 8h5 M11 12h5',methods:'M8 6l-6 6 6 6 M16 6l6 6-6 6 M14 3l-4 18'
};
const icon = key=>'<svg viewBox="0 0 24 24" aria-hidden="true" fill="none" stroke="currentColor" stroke-width="1.65" stroke-linecap="round" stroke-linejoin="round"><path d="'+paths[key]+'"/></svg>';
const $=selector=>document.querySelector(selector);
const esc = value=>String(value??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const json=v=>JSON.stringify(v,null,2);
const download=(name,content,mime='application/json')=>{
  const blob=new Blob([typeof content==='string'||ArrayBuffer.isView(content)||content instanceof ArrayBuffer?content:json(content)],{type:mime}),url=URL.createObjectURL(blob);
  const link=document.createElement('a');link.href=url;link.download=name;document.body.append(link);link.click();link.remove();setTimeout(()=>URL.revokeObjectURL(url),5000);
};
let toastTimer;
function tell(text){$('#toast').textContent=text;clearTimeout(toastTimer);toastTimer=setTimeout(()=>$('#toast').textContent='',4500);}
let entries=[],persist=true;
const storageKey='helix-atlas.notebook.v1';
try{const data=JSON.parse(localStorage.getItem(storageKey)||'[]');entries=Array.isArray(data)?data.filter(x=>x&&typeof x.title==='string'&&typeof x.date==='string'):[];}catch{persist=false;}
function count(){$('#book-count').textContent=String(entries.length);}
function record(title,input,result){
  const item={id:crypto.randomUUID(),date:new Date().toISOString(),labVersion:'1.2.0',view:current,title:String(title),input,result};
  entries=[item,...entries];if(persist)try{localStorage.setItem(storageKey,JSON.stringify(entries));}catch{persist=false;}
  count();tell(persist?'Saved to your lab notebook.':'Saved for this session. Export the notebook to keep a copy.');
}
const kit={record,download,esc,drawTrace,savedRuns:()=>entries.slice(),...researchClient};
let current='structure',cleanup=null,selected='ubiquitin',cutoff=4,seq='ubiquitin';
const menuGroups=[...new Set(Object.values(views).map(x=>x[0]))];
$('#nav').innerHTML=menuGroups.map(g=>'<div class="nav-group">'+g+'</div>'+Object.entries(views).filter(([,v])=>v[0]===g).map(([key,v])=>'<a class="nav-item" href="#'+key+'"><i>'+icon(v[3])+'</i>'+v[1]+'</a>').join('')).join('');
document.querySelectorAll('i[data-icon]').forEach(i=>i.innerHTML=icon(i.dataset.icon));
$('#book-shortcut').onclick=()=>location.hash='notebook';
function toggleMenu(open){document.body.classList.toggle('menu-open',open);$('#menu').setAttribute('aria-expanded',String(open));if(open)$('#rail a[aria-current]')?.focus();else $('#menu').focus();}
$('#menu').onclick=()=>toggleMenu(!document.body.classList.contains('menu-open'));
document.addEventListener('keydown',e=>{if(e.key==='Escape'&&document.body.classList.contains('menu-open'))toggleMenu(false);});
document.addEventListener('click',e=>{if(document.body.classList.contains('menu-open')&&!e.target.closest('#menu')&&(!e.target.closest('#rail')||e.target.closest('.nav-item')))toggleMenu(false);});
const propertyList=entries=>'<dl class="props">'+entries.map(([key,value])=>'<dt>'+esc(key)+'</dt><dd>'+esc(value)+'</dd>').join('')+'</dl>';
const option=(value,label,which)=>'<option value="'+esc(value)+'"'+(value===which?' selected':'')+'>'+esc(label)+'</option>';
function structure(mount){
  const isComplex=['1TUP','1URN'].includes(selected),pred=selected==='P69905';
  const snap=isComplex?inspectComplex(selected,cutoff):pred?predictedStructure(selected):getStructure();
  const options=[['ubiquitin','Human ubiquitin · 1UBQ'],['1TUP','p53 bound to DNA · 1TUP'],['1URN','U1A bound to RNA · 1URN'],['P69905','Hemoglobin α · AlphaFold']];
  const descriptors={
    ubiquitin:['Human ubiquitin','A compact protein that helps mark other proteins for cellular processing. The trace follows one Cα atom per residue.','PDB 1UBQ','X-ray diffraction'],
    '1TUP':['p53 bound to DNA','Explore the DNA interface of the human tumor suppressor p53 in this deposited crystal structure.','PDB 1TUP','X-ray diffraction'],
    '1URN':['U1A bound to RNA','Inspect the interface between a human spliceosomal U1A protein domain and an RNA hairpin.','PDB 1URN','X-ray diffraction'],
    P69905:['Hemoglobin α','Inspect the published single-chain AlphaFold model and its confidence at each residue.','AF · P69905','AlphaFold prediction']
  };
  const [name,desc,acc,method]=descriptors[selected];
  const rows=[['Method',method],['Trace points',snap.points.length]];
  if(!isComplex&&!pred){rows.push(['Resolution','1.80 Å'],['Radius of gyration',snap.metrics.caRadiusOfGyrationAngstrom.toFixed(2)+' Å']);}
  if(isComplex){rows.push(['Contact radius',cutoff+' Å'],['Contacts reported',snap.contacts.length]);}
  if(pred){const conf=snap.points.map(p=>p.plddt??p.pLDDT).filter(Number.isFinite);if(conf.length)rows.push(['Mean pLDDT',(conf.reduce((a,b)=>a+b,0)/conf.length).toFixed(1)+' / 100']);}
  const legend=isComplex?[['Protein','#aee784'],[selected==='1TUP'?'DNA':'RNA','#ffa77e']]:pred?[['pLDDT ≥90','#78a8fc'],['70–90','#74d8e9'],['<70','#f1b65e']]:[['Helix','#f0ac78'],['Sheet','#bcea83'],['Loop','#81c8b1']];
  const colors=snap.points.map(p=>isComplex?(String(p.component).toLowerCase()==='protein'?legend[0][1]:legend[1][1]):pred?((p.plddt??p.pLDDT)>=90?legend[0][1]:(p.plddt??p.pLDDT)>=70?legend[1][1]:legend[2][1]):p.secondaryStructure.includes('helix')?legend[0][1]:p.secondaryStructure.includes('strand')?legend[1][1]:legend[2][1]);
  mount.innerHTML='<div class="specbar"><label for="specimen">Specimen</label><select id="specimen">'+options.map(x=>option(...x,selected)).join('')+'</select><button class="secondary save" id="save-structure">Save snapshot</button></div>'+
    '<div class="structure-grid"><section class="scene" aria-label="Three-dimensional structure viewer"><canvas id="trace" aria-label="Rotate the structure by dragging or using the arrow keys. Use plus and minus to zoom."></canvas><div class="scene-top"><span class="scene-tag">'+esc(acc)+'</span><button class="icon-button" id="reset-trace">Reset view</button></div><div class="scene-bottom"><div class="legend">'+legend.map(([l,c])=>'<span><b style="background:'+c+'"></b>'+esc(l)+'</span>').join('')+'</div><small>Drag to rotate</small></div></section>'+
    '<section class="panel metadata"><div class="eyebrow">Specimen record</div><h2>'+esc(name)+'</h2><p class="hint">'+esc(desc)+'</p>'+propertyList(rows)+'<a class="ref" href="'+esc(snap.sourceUrl)+'" rel="noopener" target="_blank">'+(pred?'AlphaFold DB record':'RCSB structure record')+' ↗</a></section></div>';
  let draw;
  function paint(){draw=drawTrace($('#trace'),snap.points,snap.links,{colors,ribbon:true});}
  paint();$('#reset-trace').onclick=paint;
  $('#specimen').onchange=e=>{selected=e.target.value;render();};
  $('#save-structure').onclick=()=>record(name+' snapshot',{specimen:selected,...(isComplex?{cutoff}: {})},{evidence:snap.evidence,metrics:snap.metrics,sourceUrl:snap.sourceUrl,method:snap.method});
  if(isComplex){
    const block=document.createElement('section');block.className='panel result';
    block.innerHTML='<div class="panel-head"><h2>Interface contacts</h2><label>Distance cutoff <select id="cutoff">'+[3,4,5].map(x=>option(String(x),x+' Å',String(cutoff))).join('')+'</select></label></div><p class="hint">'+esc(snap.method)+'</p><div class="table-wrap table-scroll"><table><thead><tr><th>Protein atom</th><th>Nucleic acid atom</th><th>Distance (Å)</th></tr></thead><tbody>'+snap.contacts.slice(0,40).map(c=>'<tr><td>'+esc(c.proteinAtomLabel??c.proteinAtom??c.protein)+'</td><td>'+esc(c.nucleicAtomLabel??c.nucleicAtom??c.nucleic)+'</td><td>'+esc(c.distance??c.distanceAngstrom)+'</td></tr>').join('')+'</tbody></table></div><p class="hint">Showing '+Math.min(snap.contacts.length,40)+' of '+snap.contacts.length+' reported contacts.</p>';
    mount.append(block);$('#cutoff').onchange=e=>{cutoff=Number(e.target.value);render();};
  }else if(pred){const block=document.createElement('section');block.className='panel result';block.innerHTML='<div class="panel-head"><h2>Residue confidence</h2><span class="hint">pLDDT · 0–100</span></div><p class="hint">'+esc(snap.method)+'</p><label>Residue <select id="residue-pred">'+snap.points.map((p,i)=>option(String(i),p.label??('Residue '+(i+1)),'0')).join('')+'</select></label><output id="conf"></output>';mount.append(block);const show=()=>{const p=snap.points[Number($('#residue-pred').value)];$('#conf').textContent=(p.label??'Residue')+' · pLDDT '+(p.plddt??p.pLDDT);};$('#residue-pred').onchange=show;show();}
  const shortcuts=document.createElement('div');shortcuts.innerHTML='<div class="section-head"><h2>Related workflows</h2></div><div class="workflow-grid">'+[['sequence','Sequence analysis','Find recurring words and residue frequencies.'],['dynamics','Molecular dynamics','Track motion and relative flexibility.'],['poses','Binding poses','Compare geometric and neural rankings.']].map(([v,t,d])=>'<a class="workflow-link" href="#'+v+'"><i>'+icon(v)+'</i><strong>'+t+'</strong><span>'+d+'</span></a>').join('')+'</div>';mount.append(shortcuts);
  return ()=>draw?.();
}
function sequence(mount){
  const r=analyzeSequence(seq),m=r.metrics;
  mount.innerHTML='<div class="specbar"><label for="seq-choice">Reference</label><select id="seq-choice">'+referenceCatalog().map(x=>option(x.id,x.name,seq)).join('')+'</select><button class="secondary save" id="seq-save">Save analysis</button></div>'+
    '<section class="panel"><div class="panel-head"><h2>'+esc(r.name)+'</h2><span class="group-pill">'+esc(r.evidence)+'</span></div><div class="seq">'+esc(r.sequence)+'</div><div class="toolbar"><span class="hint">'+esc(r.source)+'</span></div>'+propertyList([['Length',m.length+' symbols'],['Distinct symbols',m.distinctSymbols],['Shannon entropy',m.entropyBits+' bits'],...(m.gcPercent===undefined?[]:[['GC content',m.gcPercent+'%']])])+'</section>'+
    '<div class="grid2 result"><section class="panel"><div class="panel-head"><h2>Composition</h2></div><table><thead><tr><th>Symbol</th><th>Count</th><th>Share</th></tr></thead><tbody>'+r.composition.filter(x=>x.count).sort((a,b)=>b.count-a.count).map(x=>'<tr><td class="mono">'+x.symbol+'</td><td>'+x.count+'</td><td><span class="mini-bar" style="width:'+Math.min(80,x.percent*3)+'px"></span> '+x.percent+'%</td></tr>').join('')+'</tbody></table></section><section class="panel"><div class="panel-head"><h2>Repeated words</h2></div><p class="hint">'+esc(r.method)+'</p><table><thead><tr><th>Word</th><th>Positions</th></tr></thead><tbody>'+r.repeatedWords.map(w=>'<tr><td class="mono">'+w.word+'</td><td>'+w.positions.join(', ')+'</td></tr>').join('')+'</tbody></table><button class="secondary result" id="seq-export">Export JSON</button></section></div>';
  $('#seq-choice').onchange=e=>{seq=e.target.value;render();};$('#seq-save').onclick=()=>record(r.name+' sequence',{id:seq},r);$('#seq-export').onclick=()=>download(seq+'-sequence.json',json(r));
}
function notebook(mount){
  mount.innerHTML='<div class="panel-head"><p class="hint">'+(persist?'Entries are stored in this browser.':'Entries are held in this session.')+' Export a notebook to retain its complete record.</p><button id="export-book" class="secondary" '+(entries.length?'':'disabled')+'>Export notebook</button></div><div class="result-list">'+(entries.length?entries.map((n,i)=>'<article class="panel note-item"><div class="panel-head"><h2>'+esc(n.title)+'</h2><time>'+esc(new Date(n.date).toLocaleString())+'</time></div><details><summary>Inputs and result</summary><pre>'+esc(json({input:n.input,result:n.result}))+'</pre></details><button class="secondary result" data-export="'+i+'">Export run</button></article>').join(''):'<section class="panel"><h2>Your first lab record</h2><p class="hint result">Open a specimen and choose Save snapshot, or record an analysis from one of the research workspaces.</p><a class="button result" href="#structure">Open structure explorer</a></section>')+'</div>';
  $('#export-book').onclick=()=>download('helix-atlas-notebook.json',json({version:1,entries}));mount.querySelectorAll('[data-export]').forEach(b=>b.onclick=()=>download('helix-atlas-run.json',json(entries[b.dataset.export])));
}
function methods(mount){
  const entries=[['Deposited coordinates','Ubiquitin (1UBQ), p53–DNA (1TUP), U1A–RNA (1URN) and the 3HS4 acetazolamide and 4M2R brinzolamide complexes are bundled coordinate selections.','https://www.rcsb.org/structure/1UBQ'],['AI structure archive','The Cα trace and confidence values come from AlphaFold DB model AF-P69905-F1 v6, by Google DeepMind and EMBL-EBI (CC BY 4.0).','https://alphafold.ebi.ac.uk/entry/P69905'],['Motion and binding','The motion model uses a uniform spring network. Redocking perturbs a fixed crystallographic ligand and compares steric geometry and a reference-specific neural RMSD estimate.','https://www.rcsb.org/structure/3HS4'],['Chemical measurements','The alcohol regression uses the normal boiling temperatures reported in section 9.3 of the U.S. Coast Guard CHRIS chemical data sheets. Each reported validation fold omits its target compound from training.','https://cameochemicals.noaa.gov/chris/EAL.pdf']];
  mount.innerHTML='<div class="grid2">'+entries.map(([t,d,url])=>'<section class="panel"><h2>'+t+'</h2><p class="hint result">'+d+'</p><a class="ref" target="_blank" rel="noopener" href="'+url+'">Source record ↗</a></section>').join('')+'</div><section class="panel result"><div class="panel-head"><h2>Research workflow code</h2></div><p class="hint">Download the modules and reference data to reproduce the calculations in JavaScript. Start with the workflow example.</p><div class="toolbar"><label>Source file <select id="source-file">'+Object.keys(sourceFiles).map(k=>option(k,k,'workflow.mjs')).join('')+'</select></label><button id="get-file" class="secondary">Download file</button><button id="get-bundle" class="primary">Download workflow bundle</button></div><details><summary>Preview selected source</summary><pre id="source-preview"></pre></details></section>';
  function update(){$('#source-preview').textContent=sourceFiles[$('#source-file').value];}$('#source-file').onchange=update;update();$('#get-file').onclick=()=>download($('#source-file').value,sourceFiles[$('#source-file').value],'text/plain');
  $('#get-bundle').onclick=async()=>{const {archiveSources}=await import('./zip.mjs');download('helix-atlas-research.zip',archiveSources(sourceFiles),'application/zip');};
}
function render(){
  cleanup?.();cleanup=null;const key=location.hash.slice(1).split('?')[0];current=Object.hasOwn(views,key)?key:'structure';
  const [group,title,sub]=views[current];$('#group').textContent=group;$('#title').textContent=title;$('#subtitle').textContent=sub;document.title=title+' · Helix Atlas';count();
  document.querySelectorAll('.nav-item').forEach(a=>{if(a.hash==='#'+current)a.setAttribute('aria-current','page');else a.removeAttribute('aria-current');});
  const mount=$('#panel-mount');mount.replaceChildren();
  if(current==='structure')cleanup=structure(mount);else if(current==='discovery')cleanup=renderDiscoveryView(current,mount,kit);else if(current==='sequence')sequence(mount);else if(current==='notebook')notebook(mount);else if(current==='methods')methods(mount);else if(current==='folding')cleanup=renderRnaView(current,mount,kit);else if(['poses','dynamics'].includes(current))cleanup=renderModelView(current,mount,kit);else cleanup=renderChemView(current,mount,kit);
  if(typeof cleanup!=='function')cleanup=null;
}
window.addEventListener('hashchange',()=>{render();window.scrollTo(0,0);});
if(window.parent!==window){
  const id='helix-ui-init';let hostReady=false;
  window.addEventListener('message',event=>{
    const msg=event.data;if(event.source!==window.parent||msg?.jsonrpc!=='2.0')return;
    if(msg.id===id&&msg.result&&!hostReady){hostReady=true;researchClient.connectHost(event.origin,msg.result.hostCapabilities);window.parent.postMessage({jsonrpc:'2.0',method:'ui/notifications/initialized'},event.origin==='null'?'*':event.origin);}
    if(msg.method==='ui/notifications/tool-result'){const view=msg.params?.structuredContent?.view;if(Object.hasOwn(views,view))location.hash=view;}
    if(msg.method==='ui/resource-teardown'){cleanup?.();window.parent.postMessage({jsonrpc:'2.0',id:msg.id,result:{}},'*');}
  });
  const host=window.helixHostSession?.takeOver();
  if(host) {
    hostReady=true;researchClient.connectHost(host.origin,host.capabilities);
    if(Object.hasOwn(views,host.view))location.hash=host.view;
  } else window.parent.postMessage({jsonrpc:'2.0',id,method:'ui/initialize',params:{protocolVersion:'2026-01-26',appInfo:{name:'Helix Atlas',version:'1.2.0'},appCapabilities:{availableDisplayModes:['fullscreen','inline']}}},'*');
}
render();

