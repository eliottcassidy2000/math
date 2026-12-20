// Node.js; exact integer replayer, no dependencies.
"use strict";
const PANEL=[3,5,7,11,13,61,809,5897];

const N=8388608, END=148948157, LIMIT=END+4*N, S=(LIMIT+1)>>1;
const c=new Uint8Array(S);c[0]=1;
for(let p=3;p*p<=LIMIT;p+=2)if(!c[p>>1])for(let n=p*p;n<=LIMIT;n+=2*p)c[n>>1]=1;
const P=new Int32Array(N+1);let j=0;
for(let n=3;n<=END;n+=2)if(!c[n>>1]) P[j++]=n;
if(j!==N+1||P[N]!==END)throw Error(j);
let step=new Int8Array(N);
for(let i=0;i<N;i++){let g=(P[i+1]-P[i])/2;if(g>=3)step[i]=4*((g-3)%4>=2?-1:1);}
const results=[];
for(const p of PANEL){
  const powers=new Set();for(let n=p*p;n<=LIMIT;n*=p)powers.add(n);
  let curr=[0], next=[], start=0, L=[], found=false, groups=[], width=0, longest=0, count=0,maxOff=0,total=0,maxOpen=0;
  function add(x,i){const n=P[i]+x;if(n<3||n>LIMIT||x===next.at(-1))return;const power=powers.has(n);if(c[n>>1]&&!power)return;next.push(x);if(power){found=true;count++;}maxOff=Math.max(maxOff,Math.abs(x));}
  for(let i=1;i<=N;i++){
    const s=step[i-1], lo=Math.min(0,s),hi=Math.max(0,s);
    for(const x of curr){add(x+lo,i);if(s)add(x+hi,i);}
    if(next.length>1){width=Math.max(width,next.length);L.push(next.slice());maxOpen=Math.max(maxOpen,L.length);}else{
      if(next.length!==1||next[0]!==0)throw Error("lost true");
      if(found){let a=[start,L];groups.push(a);longest=Math.max(longest,L.length);total+=L.length}
      L=[];start=i;found=false;
    }
    [curr,next]=[next,curr];next.length=0;
  }
  if(L.length){groups.push([start,L,true]);total+=L.length;}
  results.push({p,groups,width,longest,count,maxOff,total,maxOpen});
}

const output=[];
for(const row of results){
  const {p,groups}=row;const blocks=[];
  for(const [a,L,open] of groups){
    const b=a+L.length+(open?0:1);
    const layers=[[0],...L];if(!open)layers.push([0]);
    const options=[],path=[];
    function go(k,x){
      if(options.length>100000)throw Error("option cap");
      if(k===b-a){options.push(path.slice());return}
      const s=step[a+k];
      if(layers[k+1].includes(x))go(k+1,x);
      if(s&&layers[k+1].includes(x+s)){path.push([a+k,s/2]);go(k+1,x+s);path.pop();}
    }
    go(0,0);
    if(options.length>1)blocks.push({a,b,open,options});
  }
  const clusters=[];
  for(const b of blocks){
    const last=clusters.at(-1);
    if(last&&b.a<=last.at(-1).b-1+174)last.push(b);else clusters.push([b]);
  }
  let checks=0,peak=0,nonconstant=0,first=null;
  for(const C of clusters){
    const a=Math.max(0,C[0].a-174),b=Math.min(N,C.at(-1).b+174);
    const base=Uint8Array.from({length:b-a},(_,i)=>(P[a+i+1]-P[a+i])/2),curr=base.slice();
    const reduce=x=>{x=x.slice();for(let d=1;d<=174;d++)for(let i=0;i<x.length-d;i++)x[i]=Math.abs(x[i]-x[i+1]);return x};
    const ans=reduce(base);let ct=0;
    function run(k){
      if(k===C.length){
        ++checks;++ct;const z=reduce(curr);
        for(let i=0;i<z.length-174;i++)if(z[i]!==ans[i]){++nonconstant;if(!first)first={index:a+i,actual:ans[i],alt:z[i],edits:Array.from(curr).flatMap((x,j)=>x===base[j]?[]:[[a+j,base[j],x]])}}
        if(a===0){const t=curr.slice(0,174);for(let d=0;d<174;d++){if(t[0]>1)throw Error("left wall");for(let i=0;i<t.length-d-1;i++)t[i]=Math.abs(t[i]-t[i+1])}}
        return;
      }
      for(const O of C[k].options){for(const [i,v] of O)curr[i-a]+=v;run(k+1);for(const [i,v] of O)curr[i-a]-=v;}
    }
    run(0);peak=Math.max(peak,ct);
  }
  {
    const t=Uint8Array.from({length:174},(_,i)=>(P[i+1]-P[i])/2);
    for(let d=0;d<174;d++){if(t[0]>1)throw Error("old left wall");for(let i=0;i<t.length-d-1;i++)t[i]=Math.abs(t[i]-t[i+1])}
  }
  const endpoint=blocks.filter(x=>x.open).flatMap(x=>x.options.map(O=>END+O.reduce((s,[_,v])=>s+2*v,0)));
  output.push({p,candidates:groups.length,blocks:blocks.length,clusters:clusters.length,checks,peak,nonconstant,first,endpoint});
}

console.log(JSON.stringify(output,null,2));
if (JSON.stringify(output.map(o=>[o.candidates,o.blocks,o.nonconstant,o.endpoint.length]))!==JSON.stringify([[1,0,0,0],[2,1,0,0],[2,1,0,0],[2,1,0,0],[0,0,0,0],[0,0,0,0],[0,0,0,0],[0,0,0,0]])) throw Error("unexpected result");
