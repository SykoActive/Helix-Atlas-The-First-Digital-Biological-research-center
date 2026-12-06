const instances = new WeakMap();
const axes = ['x','y','z'];
const clamp = (n, a, b) => Math.max(a, Math.min(b, n));
function tint(hex, multiplier) {
  if (!/^#[a-f0-9]{6}$/i.test(hex)) return hex;
  const n = Number.parseInt(hex.slice(1),16);
  return 'rgb('+[n>>16,(n>>8)&255,n&255].map(c=>clamp(Math.round(c*multiplier),0,255)).join(',')+')';
}
function catmull(a,b,c,d,t) {
  return a.map((value,i)=> (2*b[i]+(-value+c[i])*t+(2*value-5*b[i]+4*c[i]-d[i])*t*t+(-value+3*b[i]-3*c[i]+d[i])*t*t*t)/2);
}
export function drawTrace(canvas, points, links, options={}) {
  instances.get(canvas)?.();
  if (!points?.length) return ()=>{};
  const context=canvas.getContext('2d');
  if (!context) return ()=>{};
  const coords=points.map(p=>axes.map((key,i)=>Number(p[key]??p[i])));
  const center=axes.map((_,i)=>coords.reduce((s,c)=>s+c[i],0)/coords.length);
  const positions=coords.map(p=>p.map((v,i)=>v-center[i]));
  const radius=Math.max(1,...positions.map(p=>Math.hypot(...p)));
  let yaw=options.yaw??-.43,pitch=options.pitch??.19,zoom=1,drag=null;
  const color=i=>options.colors?.[i]??'#a9dc8b';
  function render(){
    const rect=canvas.getBoundingClientRect(),w=rect.width,h=rect.height;
    if (!w||!h) return;
    const ratio=Math.min(devicePixelRatio||1,2);
    if(canvas.width!==Math.round(w*ratio)||canvas.height!==Math.round(h*ratio)){canvas.width=Math.round(w*ratio);canvas.height=Math.round(h*ratio);}
    context.setTransform(ratio,0,0,ratio,0,0);
    const bg=context.createRadialGradient(w*.53,h*.53,2,w*.5,h*.55,Math.max(h,w)*.68);
    bg.addColorStop(0,'#224438');bg.addColorStop(1,'#0d211e');context.fillStyle=bg;context.fillRect(0,0,w,h);
    context.fillStyle='#8cb79d25';for(let x=15;x<w;x+=25)for(let y=15;y<h;y+=25)context.fillRect(x,y,1.1,1.1);
    const scale=Math.min(w*.45,h*.43)*zoom/radius;
    const sy=Math.sin(yaw),cy=Math.cos(yaw),sx=Math.sin(pitch),cx=Math.cos(pitch);
    const project=([x,y,z])=>{const a=x*cy+z*sy,b=-x*sy+z*cy;return [w/2+a*scale,h/2+(y*cx-b*sx)*scale,y*sx+b*cx];};
    const projected=positions.map(project);
    const shapes=[];
    const ribbon=Boolean(options.ribbon);
    const edgeSet=new Set(links.map(([i,j])=>i+','+j));
    for(const [i,j] of links){
      if(!projected[i]||!projected[j]) continue;
      const count=ribbon&&j===i+1?7:1;
      let previous=projected[i];
      for(let s=1;s<=count;s++){
        const p=count===1?projected[j]:catmull(edgeSet.has((i-1)+','+i)?projected[i-1]:projected[i],projected[i],projected[j],edgeSet.has(j+','+(j+1))?projected[j+1]:projected[j],s/count);
        const segmentType=points[i].secondaryStructure??'backbone';
        const width=ribbon?(segmentType==='coil'?0.48:segmentType.includes('strand')?1.58:1.21)*scale:2;
        shapes.push({a:previous,b:p,z:(previous[2]+p[2])/2,color:color(i),width:clamp(width,1.2,18)});previous=p;
      }
    }
    if(!ribbon||!links.length)projected.forEach((p,i)=>shapes.push({a:p,z:p[2],color:color(i),ball:options.radii?.[i]??2.6}));
    shapes.sort((a,b)=>a.z-b.z);
    context.lineCap='round';
    for(const sh of shapes){
      const light=.78+.20*clamp(sh.z/radius+.55,0,1.5);
      if(sh.ball!==undefined){
        const rr=clamp(sh.ball*zoom,.7,12);const gl=context.createRadialGradient(sh.a[0]-rr*.35,sh.a[1]-rr*.4,0,sh.a[0],sh.a[1],rr);
        gl.addColorStop(0,tint(sh.color,1.14));gl.addColorStop(1,tint(sh.color,.63));context.fillStyle=gl;
        context.beginPath();context.arc(sh.a[0],sh.a[1],rr,0,Math.PI*2);context.fill();
      }else{
        const line=(width,col,dy)=>{context.beginPath();context.moveTo(sh.a[0],sh.a[1]+dy);context.lineTo(sh.b[0],sh.b[1]+dy);context.strokeStyle=col;context.lineWidth=width;context.stroke();};
        line(sh.width*1.17,tint(sh.color,light*.5),sh.width*.08);line(sh.width,tint(sh.color,light),0);
        if(ribbon&&sh.width>2.5)line(sh.width*.43,tint(sh.color,light*1.16),-sh.width*.18);
      }
    }
  }
  const input=new AbortController();const listen=(type,fn)=>canvas.addEventListener(type,fn,{signal:input.signal});
  listen('pointerdown',e=>{drag=[e.clientX,e.clientY];canvas.setPointerCapture(e.pointerId);});
  listen('pointermove',e=>{if(!drag)return;yaw+=(e.clientX-drag[0])*.012;pitch+=(e.clientY-drag[1])*.012;drag=[e.clientX,e.clientY];render();});
  listen('pointerup',()=>drag=null);listen('pointercancel',()=>drag=null);
  listen('keydown',e=>{if(['ArrowLeft','ArrowRight','ArrowUp','ArrowDown','+','-','Home'].includes(e.key)){e.preventDefault();
    if(e.key==='Home'){yaw=options.yaw??-.43;pitch=options.pitch??.19;zoom=1;}
    if(e.key==='ArrowLeft')yaw-=.15;if(e.key==='ArrowRight')yaw+=.15;if(e.key==='ArrowUp')pitch-=.15;if(e.key==='ArrowDown')pitch+=.15;
    if(e.key==='+')zoom=clamp(zoom*1.14,.55,2.8);if(e.key==='-')zoom=clamp(zoom/1.14,.55,2.8);render();}});
  if (!canvas.hasAttribute('tabindex'))canvas.tabIndex=0;
  const ro=new ResizeObserver(render);ro.observe(canvas);render();
  const dispose=()=>{input.abort();ro.disconnect();if(instances.get(canvas)===dispose)instances.delete(canvas);};
  instances.set(canvas,dispose);return dispose;
}
