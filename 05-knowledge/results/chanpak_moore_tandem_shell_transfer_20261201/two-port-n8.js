
function board(n,mask){
 const a=Array.from({length:n},()=>Array(n).fill(0));
 let k=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
  if(j===i+1||!(mask>>k++&1))a[i][j]=1;else a[j][i]=1;
 return a;
}
function count(a){
 const n=a.length,M=1<<n; let d=new Float64Array(n*M);
 const outs=a.map(row=>row.reduce((b,x,j)=>b|(x<<j),0));
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let s=1;s<M;s++)for(let b=s;b;){let x=b&-b,i=31-Math.clz32(x);b-=x;
   const v=d[s*n+i]; if(v)for(let c=outs[i]&~s;c;){let y=c&-c;c-=y;d[(s|y)*n+31-Math.clz32(y)]+=v;}
 }
 return d.slice(-n).reduce((x,y)=>x+y,0);
}
function clone(a,v,m,w,k,flip=-1){
 const idx=a.map((_,i)=>i).concat(Array(m-1).fill(v),Array(k-1).fill(w));
 return idx.map((i,p)=>idx.map((j,q)=>i===j?+(p<q):a[i][j]));
}
function bound(a,v,w){
 const n=a.length,out=a[v].reduce((x,y)=>x+y,0);
 return (out===1&&!a[v][w])||(out===n-2&&a[v][w]);
}

const map=new Map();
const eligible={};
for(let n=4;n<=8;n++)for(let mask=0;mask<2**((n-1)*(n-2)/2);mask++){
 const a=board(n,mask);let h;
 const deg=a.map(row=>row.reduce((b,x)=>b+x,0));
 const points=deg.map((x,v)=>[x,v]).filter(([x])=>x===1||x===n-2);
 for(let i=0;i<points.length;i++)for(let j=i+1;j<points.length;j++){
  const [dv,v]=points[i],[dw,w]=points[j];
  if((dv===1?a[v][w]:!a[v][w])||(dw===1?a[w][v]:!a[w][v]))continue;
  if(h===undefined){h=count(a);eligible[n]=(eligible[n]||0)+1;}
  const b=(count(clone(a,v,2,w,1))-h)/2,c=(count(clone(a,v,1,w,2))-h)/2;
  if(!b||!c)continue;
  const d=(count(clone(a,v,2,w,2))-h-2*b-2*c)/4;
  const vec=[h,Math.min(b,c),Math.max(b,c),d];
  if(!map.has(vec.join()))map.set(vec.join(),vec);
 }
}
const pairs=[...map.values()].filter(v=>map.has(v.map(x=>7*x).join()));
if(map.size!==959||eligible[8]!==219981||pairs.length)throw Error("size eight census");
console.log({signatures:map.size,eligible,pairs});
