import { rnaCatalog, foldTeachingRna } from './rna.mjs';

function arcs(r) {
  const padding=19, width=Math.max(300,r.length*40), height=178, step=(width-2*padding)/(r.length-1);
  const pos = i=>padding+i*step;
  const paths = r.pairs.map(p=>{
    const x1=pos(p.left-1), x2=pos(p.right-1), h=Math.min(111,(p.right-p.left)*10);
    const color=p.type.includes('G')&&p.type.includes('U')?'#f0ad79':'#9ee0ad';
    return `<path d="M${x1},130 Q${(x1+x2)/2},${130-2*h} ${x2},130" fill="none" stroke="${color}" stroke-width="2.7"><title>${p.type} at positions ${p.left} and ${p.right}</title></path>`;
  }).join('');
  const bases = [...r.sequence].map((base,i)=>`<text x="${pos(i)}" y="145" text-anchor="middle" fill="#eff8ec" font-size="15" font-weight="600">${base}</text><text x="${pos(i)}" y="164" text-anchor="middle" fill="#a5baae" font-size="11">${i+1}</text>`).join('');
  return `<svg viewBox="0 0 ${width} ${height}" width="100%" style="background:#19362c;border-radius:8px;max-height:250px" role="img" aria-label="Base-pair arc map for ${r.name}. The table below lists every predicted pair.">${paths}${bases}</svg>`;
}

export function renderRnaView(view,mount,kit) {
  if (view !== 'folding') throw new Error('Unknown RNA view.');
  const catalog=rnaCatalog();
  mount.innerHTML = `<div class="grid2"><section class="panel"><div class="panel-head"><h2>Folding conditions</h2></div>
    <label class="field">Teaching sequence<select data-rna>${catalog.map(r=>`<option value="${r.id}">${r.name}</option>`).join('')}</select></label>
    <p class="hint" data-desc></p><label style="display:block;margin:12px 0"><input type="checkbox" data-wobble> Allow GU wobble</label>
    <div class="controls"><button type="button" class="primary" data-run>Predict fold</button><button type="button" class="secondary" data-save>Save prediction</button></div>
    <p data-status role="status" class="run-status"></p><div data-detail></div></section>
    <section class="panel"><div class="panel-head"><h2>Base-pair map</h2></div><div data-result></div></section></div>`;
  const el = selector=>mount.querySelector(selector);
  let folded;
  function change() {
    folded = null;
    el('[data-desc]').textContent = catalog.find(r=>r.id === el('[data-rna]').value).description;
    el('[data-status]').textContent = ''; el('[data-detail]').replaceChildren();
    el('[data-result]').innerHTML = '<p class="hint">Predict the fold with the selected settings.</p>';
  }
  function run() {
    folded = foldTeachingRna({id:el('[data-rna]').value, allowWobble:el('[data-wobble]').checked});
    const r=folded;
    el('[data-detail]').innerHTML = `<div class="metrics"><div class="metric"><span>Bases</span><strong>${r.length}</strong></div><div class="metric"><span>Pairs</span><strong>${r.pairCount}</strong></div><div class="metric"><span>Optimal folds</span><strong>${r.optimalStructures}</strong></div></div>
      <h3>Sequence and dot-bracket structure</h3><pre class="seq" style="overflow:auto">${r.sequence}\n${r.dotBracket}</pre>
      <p class="hint">Matching parentheses indicate a base pair. Dots mark unpaired bases. Each allowed pair scores one.</p>
      <details style="margin-top:12px"><summary>Model assumptions</summary><p class="hint">${r.method} ${r.tieRule} ${r.limitations} <a href="${r.sourceUrl}" target="_blank" rel="noopener">Nussinov and Jacobson (1980) ↗</a></p></details>`;
    el('[data-result]').innerHTML = arcs(r) + `<p class="hint">Predicted pairs on a synthetic teaching RNA. Green arcs show AU or GC pairs. Orange arcs show GU pairs.</p>
      <div class="table-wrap"><table><thead><tr><th>5′ position</th><th>3′ position</th><th>Pair</th></tr></thead><tbody>${r.pairs.map(p=>`<tr><td>${p.left}</td><td>${p.right}</td><td>${p.type}</td></tr>`).join('')}</tbody></table></div>
      <button type="button" data-download class="secondary">Download dot-bracket file</button>`;
    el('[data-download]').onclick = ()=>kit.download(r.id+'.dbn','>'+r.id+'\n'+r.sequence+'\n'+r.dotBracket+'\n','text/plain');
  }
  el('[data-rna]').onchange=change; el('[data-wobble]').onchange=change;
  el('[data-run]').onclick=run;
  el('[data-save]').onclick=async ()=>{
    try {
      if (!folded) run();
      const r=folded;
      await kit.record('RNA fold · '+r.name,{id:r.id,allowWobble:r.allowWobble},r);
      el('[data-status]').textContent = 'Prediction saved.';
    } catch (error) { el('[data-status]').textContent = error.message || 'Could not save this prediction.'; }
  };
  change(); run();
}
