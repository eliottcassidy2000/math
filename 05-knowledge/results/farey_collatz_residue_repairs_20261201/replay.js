"use strict";
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a}
function *comps(p,q,prefix=[]){if(q===1){yield [...prefix,p];return;}for(let a=1;a<=p-q+1;a++)yield*comps(p-a,q-1,[...prefix,a]);}
function rots(a){return a.map((_,i)=>a.slice(i).concat(a.slice(0,i)));}
function canonical(a){let s=a.join(",");return rots(a).every(b=>b.join(",")>=s);}
function C(a){let s=0n,n=0n;for(let j=0;j<a.length;j++){n=3n*n+2n**s;s+=BigInt(a[j]);}return n;}
function row(p,q){const D=2n**BigInt(p)-3n**BigInt(q);let tally={},peak={},mins={},byResidue={};for(let a of comps(p,q))if(canonical(a)){
 let cs=rots(a).map(C),g=gcd(D,cs[0]),d=(D<0n?-D:D)/g;
 tally[d]=(tally[d]??0)+1;let max=cs.reduce((x,y)=>x>y?x:y)/g,min=cs.reduce((x,y)=>x<y?x:y)/g;
 if(!peak[d]||max<peak[d][0])peak[d]=[max,a,cs.map(v=>v/g)];
 if(!mins[d]||min>mins[d][0])mins[d]=[min,a];byResidue[g]=(byResidue[g]??0)+1;
 }
 return {p,q,D,tally,peak,mins,byResidue};
}function canonicalWord(a){return rots(a).map(b=>b.join(",")).sort()[0]}
function repair(p,q){
 const D=2n**BigInt(p)-3n**BigInt(q);
 const root=Array.from({length:q},(_,i)=>Math.floor((i+1)*p/q)-Math.floor(i*p/q));
 const seen=new Map([[canonicalWord(root),{prev:null,dist:0}]]), todo=[canonicalWord(root)], dist={};
 for(let t=0;t<todo.length;t++){
   const key=todo[t], a=key.split(",").map(Number), s=seen.get(key);
   const g=gcd(C(a),D);
   if(!dist[g]){
     const route=[];for(let at=key;at!==null;at=seen.get(at).prev)route.push(at);
     dist[g]=[s.dist,route.reverse()];
   }
   for(let i=0;i<q;i++)for(let d of [-1,1]){
     const j=(i+d+q)%q;if(a[i]<2)continue;
     let b=a.slice();b[i]--;b[j]++;
     const k=canonicalWord(b);if(!seen.has(k)){seen.set(k,{prev:key,dist:s.dist+1});todo.push(k);}
   }
 }
 return [todo.length,dist];
}function h(R) {
 const n=R.length, M=1<<n, d=new Uint32Array(M*n);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++)if(d[m*n+i])
 for(let s=R[i]&~m;s;s&=s-1){let b=s&-s,j=31-Math.clz32(b);d[(m|b)*n+j]+=d[m*n+i];}
 return d.slice((M-1)*n).reduce((a,b)=>a+b,0);
}

function recover(p,q,num) {
 const a=[];
 for(let j=q-1;j>0;j--){
   let r=num-3n**BigInt(j);
   if(r<=0n || (r&1n))return null;
   let k=0;
   while(!(r&1n)){r>>=1n;k++;}
   p-=k; if (p<j)return null; a.push(k);num=r;
 }
 return num===1n&&p>0?[...a,p]:null;
}
const exactCases=[
 [5,3,{"5":2}], [8,5,{"13":7}], [11,7,{"1":1,"139":29}],
 [19,12,{"23":8,"311":117,"7153":2527}]
];
function ensure(p,message="failed check"){if(!p)throw Error(message);}
const digest=x=>JSON.stringify(x,(_,v)=>typeof v==="bigint"?String(v):v);
function report(CASES){
 const receipts=[];
 for (const [p,q,tally] of CASES) {
  const r=row(p,q), D=r.D, [n,dist]=repair(p,q);
  ensure(digest(tally)===digest(r.tally),"cycle tally");
  ensure(n===Object.values(tally).reduce((a,b)=>a+b),"rotation-graph size");
  for (const a of comps(p,q)) {
   let c=C(a), b=rots(a)[1], cb=C(b);
   ensure(digest(recover(p,q,c))===digest(a),"numerator inverse");
   ensure(2n**BigInt(a[0])*cb===3n*c+D,"rotation equation");
   const d=D/gcd(c,D), x=d*c/D, nx=d*cb/D;
   ensure(x>0n&&Boolean(x&1n)&&((3n*x+d)>>BigInt(a[0]))===nx&&Boolean(nx&1n),"cycle");
   for(let i=0;i+1<q;i++){
    if(a[i+1]===1)continue;
    let v=a.slice();v[i]++;v[i+1]--;
    let e=v.slice(0,i+1).reduce((t,w)=>t+w)-1;
    ensure(C(v)-c===3n**BigInt(q-2-i)*2n**BigInt(e),"unit transfer");
   }
  }
  receipts.push({p,q,D,tally,repair:dist,bestPeaks:r.peak});
 }
 return receipts;
}
const out=report(exactCases);
ensure(out[2].repair[139][0]===3&&out[3].repair[23][0]===2&&out[3].repair[311][0]===1);
ensure(digest(out[2].bestPeaks[1][2])===digest([17n,25n,37n,55n,41n,61n,91n]));
ensure(2n**65n-3n**41n===420491770248316829n);
const fixtures=[
 [5,[2,4,9,3],[]],
 [13,[10,4,9,18,7],[[0,4,11],[2,4,15]]],
 [23,[10,4,9,18,39,15],[]],
 [139,[106,116,9,18,37,76,28],[[2,6,137],[2,4,141]]],
 [311,[122,152,211,52,32,134,58,89],[[2,7,309]]],
 [7153,[872,581,9,194,15,30,692,55,254,444],[]]
];
for (const [N,A,moves] of fixtures) {
 ensure(h(A)===N,"tournament residual");
 for (const [a,b,H] of moves) {const R=A.slice();R[a]^=1<<b;R[b]^=1<<a;ensure(h(R)===H,"single-arc neighbor");}
}
console.log(digest({cycleReceipts:out,tournamentReceipts:fixtures}));
