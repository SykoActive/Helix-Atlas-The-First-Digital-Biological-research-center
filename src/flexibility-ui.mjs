import {predictProteinFlexibility} from './flexibility.mjs';

function drawProfile(points) {
  const width=680,height=170,left=40,right=width-14,top=15,bottom=height-29;
  const values=points.flatMap(p=>p.observedZ===null?[p.predictedZ]:[p.predictedZ,p.observedZ]);
  const min=Math.floor(Math.min(...values)),max=Math.ceil(Math.max(...values));
  const x=i=>left+i/(points.length-1)*(right-left);
  const y=v=>bottom-(v-min)/(max-min)*(bottom-top);
  const line=(key,color)=>{
    let connected=false,d='';
    points.forEach((p,i)=>{
      if(p[key]===null){connected=false;return;}
      d+=(connected?'L':'M')+x(i).toFixed(1)+' '+y(p[key]).toFixed(1)+' ';connected=true;
    });
    return '<path d="'+d+'" fill="none" stroke="'+color+'" stroke-width="1.6"/>';
  };
  const labels=[min,0,max].map(v=>'<text x="'+(left-5)+'" y="'+(y(v)+4)+'" fill="currentColor" text-anchor="end">'+v+'</text>').join('');
  return '<svg viewBox="0 0 '+width+' '+height+'" class="model-plot" role="img" aria-label="Estimated and held-out C-alpha B-factor z-scores by residue"><g font-size="10">'+labels+
    '<line x1="'+left+'" x2="'+right+'" y1="'+y(0)+'" y2="'+y(0)+'" stroke="currentColor" opacity=".25"/>'+
    line('observedZ','#b57c35')+line('predictedZ','#228b82')+
    '<text x="'+left+'" y="'+(height-5)+'" fill="currentColor">Residue 1</text><text x="'+right+'" y="'+(height-5)+'" text-anchor="end" fill="currentColor">'+points.at(-1).index+'</text></g></svg>';
}

export function renderFlexibility(mount,kit) {
  mount.innerHTML='<section class="panel result"><div class="panel-head"><h3>Predict protein flexibility</h3></div>'+
    '<p class="hint">Estimate which residues have high crystallographic displacement factors from the packing of a computed carbonic anhydrase fold.</p>'+
    '<form class="toolbar"><label>Human protein<select name="target"><option value="CA2">Carbonic anhydrase II</option><option value="CA1">Carbonic anhydrase I</option></select></label>'+
    '<label>Fold model<select name="mode"><option value="consensus">Two-template consensus</option><option value="single">Single template</option></select></label>'+
    '<button class="primary" type="submit">Predict flexibility</button></form><div data-report></div></section>';
  const form=mount.querySelector('form'),report=mount.querySelector('[data-report]');
  form.onsubmit=e=>{
    e.preventDefault();
    const input={target:form.elements.target.value,mode:form.elements.mode.value};
    const r=predictProteinFlexibility(input),v=r.validation;
    report.innerHTML='<h4>'+r.name+'</h4><p>Trained on '+r.fit.trainingResidues+' residues from human CA VII and XIII. The plot compares predictions with '+v.matchedResidues+' deposited residues from the held-out target.</p>'+
      '<div class="model-legend"><span style="color:#228b82">● Estimated</span> <span style="color:#b57c35">● Experimental</span> · Within-chain B-factor z-score</div>'+
      drawProfile(r.profile)+'<p>Mean absolute error <strong>'+v.maeZ.toFixed(3)+'</strong> · Constant baseline <strong>'+v.baselineMaeZ.toFixed(3)+'</strong> · Pearson r <strong>'+v.pearsonR.toFixed(3)+'</strong></p>'+
      '<label>Inspect residue <select data-row>'+r.profile.map((p,i)=>'<option value="'+i+'">'+p.label+'</option>').join('')+'</select></label><output data-detail aria-live="polite"></output>'+
      '<p class="hint">'+r.limitations+' <a href="https://www.rcsb.org/structure/'+v.heldOutPdb+'" target="_blank" rel="noopener">Experimental '+v.heldOutPdb+' ↗</a></p>'+
      '<div class="model-actions"><button type="button" class="secondary" data-save>Save to notebook</button><button type="button" class="secondary" data-export>Export profile</button></div>';
    const selector=report.querySelector('[data-row]');
    const show=()=>{const p=r.profile[Number(selector.value)];report.querySelector('[data-detail]').textContent=' Estimate '+p.predictedZ.toFixed(2)+' · Observed '+(p.observedZ===null?'unavailable':p.observedZ.toFixed(2));};
    selector.onchange=show;show();
    report.querySelector('[data-save]').onclick=()=>kit.record(r.name+' flexibility',input,r);
    report.querySelector('[data-export]').onclick=()=>kit.download(input.target+'-flexibility.json',r);
  };
  form.onchange=()=>report.replaceChildren();
}
