// The host authenticates and proxies fixed release reads. No server URLs or
// executable content are accepted from tool-input notifications.
const manifest=HELIX_RELEASE,initId='helix-boot-init';
const status=document.getElementById('boot-status'),retry=document.getElementById('boot-retry'),site=document.getElementById('boot-site');
const parent=window.parent,pending=new Map();
let hostOrigin,capabilities,requestedView,seq=0,generation=0,finished=false,initAcknowledged=false,initTimer;
const post=(message,origin=hostOrigin)=>parent.postMessage({jsonrpc:'2.0',...message},origin&&origin!=='null'?origin:'*');
function fail(message){status.textContent=message;retry.hidden=false;site.hidden=false;}
function ask(index){
  return new Promise((resolve,reject)=>{
    const id='helix-chunk-'+(++seq);
    const timer=setTimeout(()=>{pending.delete(id);reject(Error('A bundle read timed out.'));},20000);
    pending.set(id,{settle(message){
      clearTimeout(timer);pending.delete(id);
      const r=message.result;
      if(message.error||r?.isError){reject(Error('The host could not read a laboratory component.'));return;}
      const b=r?.structuredContent;
      if(!b||b.release!==manifest.release||b.sha256!==manifest.sha256||b.encoding!=='gzip+base64'||
         b.total!==manifest.total||b.index!==index||typeof b.data!=='string'||b.data.length>32768||b.data.length%4) {
        reject(Error('The host returned a different or incomplete laboratory release.'));return;
      }
      try{resolve(Uint8Array.from(atob(b.data),ch=>ch.charCodeAt(0)));}
      catch{reject(Error('The host returned an unreadable laboratory component.'));}
    },cancel(){clearTimeout(timer);pending.delete(id);reject(Error('Loading stopped.'));}});
    post({id,method:'tools/call',params:{name:'read_laboratory_bundle',arguments:{release:manifest.release,index}}});
  });
}
function stopReads(){for(const request of [...pending.values()])request.cancel();}
function start(){
  if(finished)return;
  retry.hidden=true;site.hidden=true;
  if(!capabilities?.serverTools){fail('This host does not provide the tool connection needed to open the embedded laboratory.');return;}
  const token=++generation;
  let next=0,completed=0;
  const chunks=new Array(manifest.total),active=()=>token===generation&&!finished;
  status.textContent='Loading the research workspaces…';
  async function load(){
    while(active()&&next<chunks.length){
      const index=next++;
      try {chunks[index]=await ask(index);}
      catch(error){if(!active())return;chunks[index]=await ask(index);}
      if(!active())return;
      status.textContent='Loading the research workspaces ('+(++completed)+'/'+chunks.length+')…';
    }
  }
  async function hydrate(){
    await Promise.all(Array.from({length:Math.min(3,chunks.length)},load));
    if(!active())return;
    const zip=new Blob(chunks);
    if(zip.size!==manifest.compressedBytes)throw Error('The downloaded laboratory is incomplete.');
    const hash=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',await zip.arrayBuffer())),x=>x.toString(16).padStart(2,'0')).join('');
    if(hash!==manifest.sha256)throw Error('The laboratory package failed its integrity check.');
    const bytes=await new Response(zip.stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer();
    if(bytes.byteLength!==manifest.payloadBytes)throw Error('The laboratory package could not be decoded.');
    const html=new TextDecoder('utf-8',{fatal:true}).decode(bytes);
    const parsed=new DOMParser().parseFromString(html,'text/html');
    const original=parsed.querySelector('script[type="module"]');
    const script=document.createElement('script');
    script.textContent=original.textContent;
    original.remove();
    if(!active())return;
    window.helixHostSession={takeOver(){
      finished=true;window.removeEventListener('message',receive);delete window.helixHostSession;
      return {origin:hostOrigin,capabilities,view:requestedView};
    }};
    document.head.replaceChildren(...Array.from(parsed.head.childNodes,n=>document.importNode(n,true)));
    document.body.replaceChildren(...Array.from(parsed.body.childNodes,n=>document.importNode(n,true)));
    document.body.appendChild(script);
    if(!finished)throw Error('The laboratory script could not start in this host.');
  }
  hydrate().catch(error=>{
    if(!active())return;
    generation++;stopReads();delete window.helixHostSession;
    if(!status.isConnected)document.body.replaceChildren(status,retry,site);
    fail(error.message||'The embedded laboratory could not be loaded.');
  });
}
function receive(event){
  const msg=event.data;
  if(event.source!==parent||msg?.jsonrpc!=='2.0'||finished)return;
  if(hostOrigin!==undefined&&event.origin!==hostOrigin)return;
  if(msg.id===initId&&!initAcknowledged){
    clearTimeout(initTimer);
    if(msg.error){fail('The host could not initialize this workspace.');return;}
    if(!msg.result)return;
    hostOrigin=event.origin;capabilities=msg.result.hostCapabilities;initAcknowledged=true;
    post({method:'ui/notifications/initialized'});start();return;
  }
  if(msg.method==='ui/notifications/tool-result'){
    const requested=msg.params?.structuredContent?.view;
    if(typeof requested==='string')requestedView=requested;
    return;
  }
  if(msg.method==='ui/resource-teardown'){
    finished=true;generation++;clearTimeout(initTimer);stopReads();window.removeEventListener('message',receive);
    if(msg.id!==undefined)post({id:msg.id,result:{}},event.origin);return;
  }
  pending.get(msg.id)?.settle(msg);
}
function initialize(){
  retry.hidden=true;site.hidden=true;status.textContent='Connecting to the research laboratory…';
  clearTimeout(initTimer);
  initTimer=setTimeout(()=>fail('The host has not finished connecting to the laboratory.'),20000);
  post({id:initId,method:'ui/initialize',params:{protocolVersion:'2026-01-26',appInfo:{name:'Helix Atlas',version:'1.2.0'},appCapabilities:{availableDisplayModes:['fullscreen','inline']}}});
}
retry.onclick=()=>initAcknowledged?start():initialize();
window.addEventListener('message',receive);initialize();
