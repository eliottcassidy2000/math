const anchor=191913031, lo=anchor-16000, hi=anchor+6000;
const v=new Uint8Array(hi-lo+1);
for(let p=2;p*p<=hi;p++){
 let isp=true;for(let k=2;k*k<=p;k++)if(p%k===0){isp=false;break;}if(!isp)continue;
 for(let k=Math.ceil(lo/p)*p;k<=hi;k+=p)v[k-lo]=1;
}
const p=[];for(let x=lo;x<=hi;x++)if(!v[x-lo])p.push(x);
const a=p.indexOf(anchor),min=-40,max=128;
let x=p.slice(a+min-172,a+max+1);
for(let t=0;t<172;t++)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));
const X=k=>x[k-min], B=x.slice(43-min,62-min), I=B.flatMap((v,i)=>v===0||v===4?[43+i]:[]);
if(B.join()!=="24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2,0,0")throw Error("actual seed");
const apex=t=>{for(let l=t.length-1;l>0;l--)for(let i=0;i<l;i++)t[i]=Math.abs(t[i+1]-t[i]);return t[0];};

const add=(E,x)=>{const Q=[x];for(const e of E)Q.push(Math.abs(Q.at(-1)-e));return Q;};

function edge(t){const q=[];while(t.length){q.push(t.at(-1));t=t.slice(1).map((v,i)=>Math.abs(v-t[i]));}return q;}
const P=Array.from({length:129},(_,i)=>X(i));
const res=[];
for(const start of [38,39,42,43,44]){
 const end=start+18,B=P.slice(start,end+1), I=B.flatMap((x,i)=>x===0||x===4?[i]:[]);
 const map=new Map();
 for(let m=0;m<1<<I.length;m++){
 const b=B.slice();I.forEach((k,i)=>{if(m>>i&1)b[k]=4-b[k]});const E=edge(b);map.set(E.join(),E);
 }
 const M=P.slice(end+1,73), J=M.flatMap((x,i)=>x===0||x===4?[i]:[]);
 const count=new Map();const oldsize=map.size;
 for(let m=0;m<1<<J.length;m++){
  let states=[...map.values()], sync=null, caps=[], first2=null;
  for(let i=0;i<M.length;i++){let h=M[i],j=J.indexOf(i);if(j>=0&&m>>j&1)h=4-h;states=states.map(e=>add(e,h));
   const n=new Set(states.map(e=>e.join())).size,vals=states.map(e=>e.at(-1));
   if(n===1&&sync===null)sync=end+1+i;
   if(n===2&&first2===null)first2=end+1+i;
   if(vals.some(v=>v>4))caps.push(end+1+i);
  }
  const key=[sync,first2,caps].join('|');count.set(key,(count.get(key)??0)+1);
 }
 res.push([start,end,oldsize,J.length,[...count]]);
}
const exp=[[38,56,4,7,[["72|62|58,64",128]]],[39,57,4,7,[["72|62|58,59,64,65",128]]],[42,60,6,5,[["68|62|62,64",32]]],[43,61,12,4,[["68|62|62,63,64,65",16]]],[44,62,1,4,[["63||",16]]]];
if(JSON.stringify(res)!==JSON.stringify(exp))throw Error('return seam');
if([X(96),X(97),X(98)].join()!=="6,6,4")throw Error('late mark');
for(let prefix=0;prefix<=8;prefix++)for(let m=0;m<1<<prefix;m++){
const E=Array.from({length:prefix},(_,i)=>4*(m>>i&1)).concat([2,4,6,2]);
const want=Array(prefix+1).fill(2).concat([0,4,2,0]);
if(add(E,2).join()!==want.join())throw Error('sentinel');
}
console.log({res,late:[p[a+96],p[a+97],p[a+98]]});