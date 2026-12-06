// Deterministic global alignment using affine gaps. Coordinates map only
// when both aligned columns have an observed residue.
const groups=['STA','NEQK','NHQK','NDEQ','QHRK','MILV','MILF','HY','FYW'];
function substitution(a,b) {
  if(a===b) return 4;
  return groups.some(g=>g.includes(a)&&g.includes(b)) ? 1 : -2;
}

export function align(target,template) {
  const width=template.length+1, n=(target.length+1)*width;
  const score=Array.from({length:3},()=>new Int32Array(n).fill(-1000000));
  const prev=Array.from({length:3},()=>new Uint8Array(n));
  score[0][0]=0;
  for(let i=1;i<=target.length;i++){score[1][i*width]=-8-(i-1);prev[1][i*width]=i===1?0:1;}
  for(let j=1;j<=template.length;j++){score[2][j]=-8-(j-1);prev[2][j]=j===1?0:2;}
  const best=(a,b,c)=>a>=b&&a>=c?0:b>=c?1:2;
  for(let i=1;i<=target.length;i++) for(let j=1;j<width;j++){
    const k=i*width+j,diag=k-width-1,above=k-width,left=k-1;
    const from=best(score[0][diag],score[1][diag],score[2][diag]);
    prev[0][k]=from;
    score[0][k]=score[from][diag]+substitution(target[i-1],template[j-1]);
    const openVert=score[0][above]-8, continueVert=score[1][above]-1;
    prev[1][k]=openVert>=continueVert?0:1;
    score[1][k]=Math.max(openVert,continueVert);
    const openHoriz=score[0][left]-8,continueHoriz=score[2][left]-1;
    prev[2][k]=openHoriz>=continueHoriz?0:2;
    score[2][k]=Math.max(openHoriz,continueHoriz);
  }
  let i=target.length,j=template.length;
  const end=i*width+j;
  let state=best(score[0][end],score[1][end],score[2][end]);
  const total=score[state][end],a=[],b=[],map=new Array(i).fill(-1);
  while(i||j){
    const k=i*width+j, next=prev[state][k];
    if(state===0){a.push(target[--i]);b.push(template[--j]);map[i]=j;}
    else if(state===1){a.push(target[--i]);b.push('-');}
    else {a.push('-');b.push(template[--j]);}
    state=next;
  }
  return {score:total,target:a.reverse().join(''),template:b.reverse().join(''),map};
}

function mean(points) {
  const c=[0,0,0];
  for(const v of points) for(let k=0;k<3;k++) c[k]+=v[k]/points.length;
  return c;
}

// Jacobi diagonalization of Horn's symmetric 4x4 quaternion matrix.
function largestEigenvector(input) {
  const a=input.map(row=>[...row]);
  const vectors=a.map((row,i)=>row.map((_,j)=>Number(i===j)));
  for(let step=0;step<80;step++){
    let p=0,q=1;
    for(let i=0;i<4;i++) for(let j=i+1;j<4;j++) if(Math.abs(a[i][j])>Math.abs(a[p][q])){p=i;q=j;}
    if(Math.abs(a[p][q])<1e-10) break;
    const theta=0.5*Math.atan2(2*a[p][q],a[q][q]-a[p][p]);
    const c=Math.cos(theta),s=Math.sin(theta),pp=a[p][p],qq=a[q][q],pq=a[p][q];
    for(let k=0;k<4;k++){
      if(k!==p&&k!==q){
        const ap=a[k][p],aq=a[k][q];
        a[k][p]=a[p][k]=c*ap-s*aq;a[k][q]=a[q][k]=s*ap+c*aq;
      }
      const vp=vectors[k][p],vq=vectors[k][q];
      vectors[k][p]=c*vp-s*vq;vectors[k][q]=s*vp+c*vq;
    }
    a[p][p]=c*c*pp-2*s*c*pq+s*s*qq;a[q][q]=s*s*pp+2*s*c*pq+c*c*qq;
    a[p][q]=a[q][p]=0;
  }
  const best=a.reduce((index,row,i)=>row[i]>a[index][index]?i:index,0);
  return vectors.map(row=>row[best]);
}

export const distance=(a,b)=>Math.hypot(a[0]-b[0],a[1]-b[1],a[2]-b[2]);
export function superposition(moving,fixed) {
  if(moving.length!==fixed.length||moving.length<3) throw new RangeError('At least three paired coordinates are required.');
  const mc=mean(moving),fc=mean(fixed),m=Array.from({length:3},()=>[0,0,0]);
  for(let i=0;i<moving.length;i++) for(let j=0;j<3;j++) for(let k=0;k<3;k++) m[j][k]+=(moving[i][j]-mc[j])*(fixed[i][k]-fc[k]);
  const [[xx,xy,xz],[yx,yy,yz],[zx,zy,zz]]=m;
  const [w,x,y,z]=largestEigenvector([
    [xx+yy+zz,yz-zy,zx-xz,xy-yx],[yz-zy,xx-yy-zz,xy+yx,zx+xz],
    [zx-xz,xy+yx,-xx+yy-zz,yz+zy],[xy-yx,zx+xz,yz+zy,-xx-yy+zz],
  ]);
  const rot=[[1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)],
    [2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w)],
    [2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)]];
  return point=>rot.map((r,i)=>fc[i]+r.reduce((sum,coeff,k)=>sum+coeff*(point[k]-mc[k]),0));
}
