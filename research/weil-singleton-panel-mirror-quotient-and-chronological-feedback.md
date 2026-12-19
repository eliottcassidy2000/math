# Erasing reflections saves no singleton panel reads, and eight can be chronological

For the [public four-tick singleton panel](https://github.com/eliottcassidy2000/math/blob/8a9ea918a4cb7e8b2214fce2c67051317558054b/research/weil-elementary-singleton-four-tick-observer-panels.md), identifying diagrams only up to reflection reduces the outcome set from 143 to 89. Nonetheless:
* The minimum fixed panel is still **15**, with the **same 220 optimal banks**. In fact all 37 inclusion-minimal supports of pairwise differences are unchanged.
* The minimum with feedback is still **8**, even though the information-count lower bound is now only seven.
* Eight reads suffice **in nondecreasing tick order**, with arbitrary ordering of cells on the same tick. This holds for both the oriented diagrams and their reflection quotient.

This extends [the analogous audit of truth-table entries](https://github.com/eliottcassidy2000/math/blob/69ce28dcee43030dce9214776511d505511683e2/research/cauchy-elementary-singleton-optimal-truth-table-audit.md) to an observer of **diagram cells**, which are different queries. The candidate inputs are the already specified public singleton diagrams only.

## Exact certificates

The panel consists of positions ((t,x)) with (1\le t\le4) and (-t\le x\le t+1). The marked exterior bit at (x=t+1) is fixed when reflecting, and other positions change (x) to (-x). Give each panel the smaller of its two reflected binary masks as its target label.

For the fixed-bank comparison, compute pairwise difference supports first on all distinct panels, then only on panels with distinct target labels. The two collections have exactly the same inclusion-minimal supports, so they have the same hitting sets, not merely the same optimal size. In the first replay, the eight singleton supports are separated from the remaining 29; the final comparison uses all 37 together.

For adaptive readout the exact decision recursion stores the set (S) of physical panels consistent with the transcript. It is terminal when all panels in (S) have one target label, regardless of their orientations. If the label count exceeds (2^h), (h) remaining bits cannot suffice. Otherwise try every cell giving a nontrivial split and require both children to work. To impose chronology, include the last tick in the state and disallow any earlier cell. This certifies infeasibility with seven queries even without chronology, and feasibility with eight in tick order. Transcripts may acquire several cells within the same saved row; no result is claimed for a one-cell-per-row constraint.

~~~js
console.log((function(){
const V=[];
for(let R=0;R<256;R++){
 let row=Array(15).fill(0);row[7]=1;let f=0n,j=0;
 for(let t=1;t<=4;t++){
  const prev=row;row=Array.from({length:15},(_,i)=>{const n=4*(prev[i-1]??prev[0])+2*prev[i]+(prev[i+1]??prev[14]);return (R>>n)&1});
  for(let x=-t;x<=t+1;x++,j++)f|=BigInt(row[x+7])<<BigInt(j);
 }V.push(f);
}
const P=[...new Set(V)];let C=[];for(let t=1;t<=4;t++)for(let x=-t;x<=t+1;x++)C.push([t,x]);
const mir=C.map(([t,x])=>C.findIndex(([u,y])=>t===u&&y===(x===t+1?x:-x)));const reflect=p=>mir.reduce((z,i,j)=>z|(((p>>BigInt(i))&1n)<<BigInt(j)),0n);const orbit=P.map(p=>p<reflect(p)?p:reflect(p));let D2=new Set();for(let i=0;i<P.length;i++)for(let j=0;j<i;j++)D2.add(P[i]^P[j]);let D=new Set;for(let i=0;i<P.length;i++)for(let j=0;j<i;j++)if(orbit[i]!==orbit[j])D.add(P[i]^P[j]);
const single=[...D].filter(x=>!(x&(x-1n)));const forced=single.reduce((a,b)=>a|b,0n);
const B=[...D].filter(x=>!(x&forced));const U=B.filter(x=>!B.some(y=>x!==y&&(x&y)===y));
const bits=x=>C.flatMap((_,i)=>x>>BigInt(i)&1n?[i]:[]);
let best=C.length,sols=new Set();
function go(M,S){let l=bits(M).length;if(l>best)return;
 S=S.filter(x=>!(x&M));if(!S.length){if(l<best){sols.clear();best=l;}sols.add(M);return;}if(l===best)return;
 S.sort((a,b)=>bits(a).length-bits(b).length);
 for(const i of bits(S[0]))go(M|(1n<<BigInt(i)),S);
}
go(forced,U);

const Full=(1n<<BigInt(P.length))-1n, T=C.map((_,i)=>P.reduce((z,p,j)=>(p>>BigInt(i)&1n)?z|1n<<BigInt(j):z,0n));
function pc(x){let n=0;while(x){n++;x&=x-1n;}return n;}
let memo=new Map(),states=0;
function f(S,h){let o=new Set();for(let j=0;j<P.length;j++)if(S>>BigInt(j)&1n)o.add(orbit[j]);if(o.size===1)return true;if(h===0)return false;let n=o.size;if(n>2**h)return false;let k=S+':'+h;if(memo.has(k))return memo.get(k);states++;
let seen=new Set(),cand=[];
for(let m of T){let A=S&m,B=S^A;if(!A||!B)continue;if(A<B)[A,B]=[B,A];if(seen.has(A))continue;seen.add(A);let a=pc(A),b=n-a;if(true)cand.push([A,B,Math.max(a,b)]);}
cand.sort((a,b)=>a[2]-b[2]);for(let [A,B] of cand)if(f(A,h-1)&&f(B,h-1)){memo.set(k,true);return true;}memo.set(k,false);return false;}
const core=x=>[...x].filter(s=>![...x].some(t=>s!==t&&(s&t)===t)).sort((a,b)=>a<b?-1:a>b?1:0);const A=core(D2),Bq=core(D); const eq=A.length===Bq.length&&A.every((x,i)=>x===Bq[i]);if(new Set(orbit).size!==89||best!==15||sols.size!==220||f(Full,7)||!f(Full,8))throw Error('quotient');return {orbits:new Set(orbit).size,fixed:best,fixedBanks:sols.size,minimalSupports:A.length,sameMinimalSupports:eq,adaptive:8,states};
})());
console.log((function(){
const V=[];
for(let R=0;R<256;R++){
 let row=Array(15).fill(0);row[7]=1;let f=0n,j=0;
 for(let t=1;t<=4;t++){
  const prev=row;row=Array.from({length:15},(_,i)=>{const n=4*(prev[i-1]??prev[0])+2*prev[i]+(prev[i+1]??prev[14]);return (R>>n)&1});
  for(let x=-t;x<=t+1;x++,j++)f|=BigInt(row[x+7])<<BigInt(j);
 }V.push(f);
}
const P=[...new Set(V)];let C=[];for(let t=1;t<=4;t++)for(let x=-t;x<=t+1;x++)C.push([t,x]);

const mir=C.map(([t,x])=>C.findIndex(([u,y])=>t===u&&y===(x===t+1?x:-x)));const reflect=p=>mir.reduce((z,i,j)=>z|(((p>>BigInt(i))&1n)<<BigInt(j)),0n);
const Full=(1n<<BigInt(P.length))-1n,T=C.map((_,i)=>P.reduce((z,p,j)=>(p>>BigInt(i)&1n)?z|1n<<BigInt(j):z,0n));
let ans=[];
for(const folded of [false,true]){
 const id=P.map(p=>folded&&reflect(p)<p?reflect(p):p);
 let memo=new Map(), states=0;
 function f(S,h,t){let ids=new Set();for(let i=0;i<P.length;i++)if(S>>BigInt(i)&1n)ids.add(id[i]);let n=ids.size;
 if(n===1)return true;if(!h||n>2**h)return false;let key=S+':'+h+':'+t;if(memo.has(key))return memo.get(key);states++;
 const D=new Set();
 for(let j=0;j<T.length;j++){let tt=C[j][0];if(tt<t)continue;let A=S&T[j],B=S^A;if(!A||!B)continue;if(B>A)[A,B]=[B,A];let k=A+':'+tt;if(D.has(k))continue;D.add(k);if(f(A,h-1,tt)&&f(B,h-1,tt)){memo.set(key,true);return true;}}
 memo.set(key,false);return false;}
 let k=folded?7:8;while(!f(Full,k,1))k++;ans.push([folded,k,states]);
} 
return ans;

})());
~~~
