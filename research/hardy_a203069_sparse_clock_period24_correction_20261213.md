# The sparse A203069 obstruction clock has an exact period-24 correction

For the normalized set S={0,1,3,6,7,10,12,13,15,18,21}, let c(n) be the smallest number of translates covering a cyclic n-point clock. Then for every n≥89,
 
    c(n) = ceil(n/8) + [n mod 24 is 7, 14, or 15].

In particular, all sufficiently large primes in the class 7 mod 24 pay one extra start, while those in the class 23 mod 24 attain the raw ceiling despite both being 7 mod 8. This concerns modular obstruction covers, not observed clusters of double misses.

## Near-tight cycles, not only tight ones

Start with [Hadamard's 21-bit cover automaton and equality classification](https://github.com/eliottcassidy2000/math/commit/4388612922a6d5f78e27480bb5b5e3c2bcec4b7f). A bit x records a start. The nonnegative reduced cost of an allowed edge is 8x−1+d(old)−d(new); its sum around a closed walk with k starts is the deficit e=8k−n. The [three-gap proof](https://github.com/eliottcassidy2000/math/commit/108e77b9a16bfca01ec80ad52198bdaf07de4f2d) independently certifies c(n)≥ceil(n/8).

The replay reconstructs the integer potential, verifies all reduced costs, recovers the 80 tight cyclic states from the four equality words, and directly checks that the remaining tight graph is a DAG with longest walk of 43 edges. A closed walk avoiding the 80 states and having positive deficit e contains at most e positive-cost edges; cyclically they divide the walk into at most e tight runs. Its length is therefore at most 44e. In particular, a walk of length at least 89 with e=1 or 2 visits one of the tight components.

Each tight component has a named anchor. If a closed walk visits a state u of that component, take a tight route from the anchor to u and back, and repeat this detour 24 times, inserting the given walk exactly once while visiting u. This produces an anchored closed walk with the same deficit and length residue modulo 24. Conversely each anchor has a tight closed walk of length 24, so a single anchored witness can be extended indefinitely by length increments of 24 at no deficit cost.

Breadth-first search of (state, deficit, length mod 24) now suffices. The replay computes, over the three anchors, the exact lowest deficit for each residue up through deficit 10. Only residues 7,14,15 miss the raw ceiling; each has an explicit witness at the next ceiling. In those three classes the raw ceiling's deficit is 1 or 2, so the DAG bound excludes any unanchored counterexample for n≥89. The shortest anchored witnesses for all chosen deficits have lengths at most 60, so they pump to every n≥89 in their class.

## Replay

```js
const S=[0,1,3,6,7,10,12,13,15,18,21],N=1<<21,F=N-1,M=24;
const mask=S.slice(1).reduce((m,s)=>m|1<<(s-1),0);
const to=(m,x)=>((m<<1)&F)|x;
const d=new Int32Array(N),inQ=new Uint8Array(N).fill(1),q0=new Int32Array(N+1);
for(let m=0;m<N;m++)q0[m]=m;
let a=0,b=N;
while(a!==b){
 const m=q0[a];a=(a+1)%q0.length;inQ[m]=0;
 for(let x=(m&mask)?0:1;x<=1;x++){
  const v=to(m,x),z=d[m]+8*x-1;
  if(d[v]>z){if(z<-21)throw Error("potential");d[v]=z;
   if(!inQ[v]){inQ[v]=1;q0[b]=v;b=(b+1)%q0.length;}}
 }
}
const slack=(m,x)=>d[m]+8*x-1-d[to(m,x)];
for(let m=0;m<N;m++)for(let x=(m&mask)?0:1;x<=1;x++)if(slack(m,x)<0)throw Error("sign");

const seeds=["00100000","001000000000000000100010","010100000000000000000001","110000000000000000000001"];
const Z=new Set();
for(const w of seeds)for(let i=0;i<w.length;i++){
 let m=0;for(let k=21;k>=1;k--)m=to(m,Number(w[(i-k+3*w.length)%w.length]));
 let x=Number(w[i]);if((!x&&!(m&mask))||slack(m,x))throw Error("seed");
 Z.add(m);
}
const anchors=[0,34,8224], covered=new Set();
const tightV=m=>[0,1].filter(x=>(x||(m&mask))&&!slack(m,x)&&Z.has(to(m,x))).map(x=>to(m,x));
function reach(s){
 const f=[s],z=new Set(f);
 for(const m of f)for(const v of tightV(m))if(!z.has(v)){z.add(v);f.push(v);}
 return z;
}
for(const a of anchors){
 if(!Z.has(a))throw Error("anchor");
 for(const m of reach(a))if(reach(m).has(a))covered.add(m);
 let t=new Set([a]);for(let i=0;i<24;i++)t=new Set([...t].flatMap(tightV));
 if(!t.has(a))throw Error("pump");
}
if(Z.size!==80||covered.size!==Z.size)throw Error("components");

const deg=new Uint8Array(N),Q=new Int32Array(N),L=new Uint32Array(N);
for(let m=0;m<N;m++)if(!Z.has(m))for(let x=(m&mask)?0:1;x<=1;x++){
 const v=to(m,x);if(!Z.has(v)&&!slack(m,x))deg[v]++;
}
let T=0,H=0;for(let m=0;m<N;m++)if(!Z.has(m)&&!deg[m])Q[T++]=m;
for(let i=0;i<T;i++){const m=Q[i];for(let x=(m&mask)?0:1;x<=1;x++){
 const v=to(m,x);if(!Z.has(v)&&!slack(m,x)){L[v]=Math.max(L[v],L[m]+1);H=Math.max(H,L[v]);if(!--deg[v])Q[T++]=v;}
}}
if(T!==N-Z.size||H!==43)throw Error("tight DAG");

const best=Array.from({length:24},()=>[Infinity,Infinity]);
for(const a of anchors){
 const q=[a], D=new Map([[a,0]]);
 for(const k of q){
  const m=k&F,t=(k-m)/N,r=t%M,e=(t-r)/M;
  for(let x=(m&mask)?0:1;x<=1;x++){
   const e2=e+slack(m,x),r2=(r+1)%M,v=to(m,x);
   if(e2>10)continue;
   const j=v+N*(r2+M*e2);
   if(!D.has(j)){D.set(j,D.get(k)+1);q.push(j);}
  }
 }
 for(let r=0;r<24;r++)for(let e=(8-r%8)%8;e<=10;e+=8){
  const x=D.get(a+N*(r+M*e));if(x===undefined)continue;
  if(e<best[r][0]||(e===best[r][0]&&x<best[r][1]))best[r]=[e,x];
 }
}
const exceptional=best.map(([e],r)=>e!==(8-r%8)%8?r:-1).filter(r=>r>=0);
if(exceptional.join()!=="7,14,15"||best.some(([,x])=>x>60))throw Error("period");
console.log({longestAcyclicTightRun:H,exceptional,best});
```
