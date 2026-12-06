import {predictFold} from './fold.mjs';
import {dockLigand} from './dock-run.mjs';

// The installed MCP App uses the host's existing connection. The standalone Site
// runs the same functions in its Worker. An exported HTML runs offline.
const operations={
  fold:{tool:'predict_protein_fold',path:'/api/folds',local:predictFold},
  dock:{tool:'dock_candidate',path:'/api/docking',local:dockLigand}
};
const pending=new Map();
let hostOrigin,hostReady=false,hostSupportsTools=false;
function connectHost(origin,caps){
  hostOrigin=origin;hostReady=true;hostSupportsTools=!!caps?.serverTools;
}
window.addEventListener('message',event=>{
  if(!hostReady||event.source!==window.parent||event.origin!==hostOrigin||event.data?.jsonrpc!=='2.0')return;
  const listener=pending.get(event.data.id);if(listener)listener(event.data);
});
function throughHost(op,options){
  return new Promise((resolve,reject)=>{
    const id='research-'+crypto.randomUUID();
    const finish=(error,value)=>{pending.delete(id);clearTimeout(timeout);if(error)reject(error);else resolve(value);};
    const timeout=setTimeout(()=>finish(new Error('The plugin did not return a calculation in time. Run it again to retry.')),60000);
    pending.set(id,msg=>{
      if(msg.error||msg.result?.isError){finish(new Error(msg.error?.message||msg.result?.content?.[0]?.text||'Plugin calculation failed.'));return;}
      const result=msg.result?.structuredContent;
      if(!result){finish(new Error('The plugin returned an incomplete result.'));return;}
      finish(null,result);
    });
    window.parent.postMessage({jsonrpc:'2.0',method:'tools/call',id,params:{name:op.tool,arguments:{...options,detail:'coordinates'}}},hostOrigin==='null'?'*':hostOrigin);
  });
}
async function run(key,options){
  const op=operations[key];
  if(hostReady){
    if(!hostSupportsTools)throw new Error('This plugin host cannot call research tools. Open the standalone laboratory to run this calculation.');
    return throughHost(op,options);
  }
  if(location.protocol==='https:'||location.protocol==='http:'){
    if(!location.hostname?.endsWith('.chatgpt.site')&&!['localhost','127.0.0.1','[::1]'].includes(location.hostname))return op.local(options);
    const response=await fetch(op.path,{method:'POST',credentials:'same-origin',headers:{'content-type':'application/json'},body:JSON.stringify(options)});
    if(!response.headers.get('content-type')?.includes('application/json'))throw new Error('The server did not return a calculation. Open the standalone HTML to calculate offline.');
    const payload=await response.json();
    if(!response.ok)throw new Error(payload.error||'The calculation could not be completed.');
    return payload;
  }
  return op.local(options);
}
export const researchClient={connectHost,runFold:options=>run('fold',options),runDock:options=>run('dock',options)};
