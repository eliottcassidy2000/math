# Two optimal return corridors in the span-49 triangular envelope

Start with [Weil's 16-address reflected triangular construction](https://github.com/eliottcassidy2000/math/blob/011a7c748cfba22b8b9e7de130bc0933b7778299/research/weil-gilbreath-triangular-reflection-admissible-return-corridors.md). The corridor idea comes from the atlas distinction between [averaging a reflected menu and retaining actual local exclusions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/gilbreath/class-averaged-reflection-positive-divisor-mixture.md). Here we retain actual excluded residue classes and close the possible extensions within the same span.

**Result.** Among all odd-prime-admissible subsets of [0,49] containing the triangular carrier, the largest return growth is **1.21797768415… per sign**, up from 1.2013612243… . There are exactly two optimal *active* address sets, reflected into each other by x↦49−x. One adds {19,24,31,33,36}; the other adds {13,16,18,25,30}. Either has 21 active addresses. The entropy optimum is among supersets of this seed in this span, not among all Gilbreath carriers. The two rooted counts are different even though their exponential rates agree.

## Why the search is exhaustive

At each odd prime p, a surviving extension must omit a residue also omitted by the seed. Whenever a board fills all residues, branch into the boards obtained by removing each eligible residue. If it already omits a residue, keep the whole board. This inductively covers every admissible extension by an admissible super-board after the last relevant p. At p=23 the largest board has 23 addresses, so all later primes are automatic. The branch counts after 3,5,7,11,13,17,19,23 are 1,1,2,6,18,40,40,40. Of the 40 boards, only five distinct active sets occur; the other addresses cannot appear on a return. The five active sets are the seed, two reflected 18-address extensions (add {33,36} or {13,16}), and the two stated 21-address extensions. Each smaller active set lies properly inside a winning one. Perron strictness for a proper subgraph of an irreducible return component gives strict inequality of rates. The same five active sets occur if the envelope is enlarged to [−10,59].

The 21-address graphs both have 56 returning states and 66 directed edges. With t marking four signs, both rational return series have denominator
```
1−4t+4t²−t⁴+2t⁵−t⁶+t⁷+t¹⁰.
```
The numerators (root (0,0) in both cases) are respectively
```
1−3t+2t²−t⁴+t⁵
1−3t+2t²−t⁶+t⁷.
```
The first difference is at 16 signs: the first board has 8 returns while its reflection, rooted on the same side rather than at the reflected root, has 9. The smallest positive pole gives the rate above. Both graphs admit the ordinary signed-velocity and alternating-debt potentials, so the source paper's lift has positive constant next row and resets both debts. The offsets imply prime-tuple admissibility for any fixed return word: choose Q divisible by the odd primes up to the number of candidate sites and apply the residue test to the projected address, then choose an odd shift. This does not prove realization by consecutive primes.

## Exact JavaScript replay

```js
const S=[0,1,3,4,6,10,15,21,28,34,39,43,45,46,48,49];
const expect=(x)=>{if(!x)throw Error("certificate")};
const mod=(a,p)=>(a%p+p)%p;
function boards(lo,hi){
 let L=[Array.from({length:hi-lo+1},(_,i)=>lo+i)], count=[];
 for(const p of [3,5,7,11,13,17,19,23,29]){
   const Z=[], missing=Array.from({length:p},(_,i)=>i).filter(r=>!S.some(x=>mod(x,p)===r));
   for(const T of L){
     if(new Set(T.map(x=>mod(x,p))).size<p){Z.push(T);continue;}
     for(const r of missing)Z.push(T.filter(x=>mod(x,p)!==r));
   }
   L=[...new Map(Z.map(T=>[T.join(),T])).values()];count.push(L.length);
 }
 expect(L.every(T=>T.length<=29));
 if(lo===0)expect(count.join()==="1,1,2,6,18,40,40,40,40");
 return L;
}
function graph(T){
 const n=T.length,I=new Map(T.map((x,i)=>[x,i])),s=I.get(0)*(n+1);
 const E=Array.from({length:n*n},()=>[]),B=E.map(()=>[]);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(const z of [-1,1]){
   const k=I.get(2*T[j]-T[i]+z);
   if(k!==undefined){E[n*i+j].push([n*j+k,z]);B[n*j+k].push([n*i+j,0]);}
 }
 const reach=F=>{const q=[s],V=new Set(q);for(const i of q)for(const[j]of F[i])if(!V.has(j)){V.add(j);q.push(j);}return V;};
 const back=reach(B),W=[...reach(E)].filter(i=>back.has(i)),U=new Set(W),J=new Map(W.map((x,i)=>[x,i]));
 const F=E.map(row=>row.filter(([j])=>U.has(j)));
 const A=W.map(i=>F[i].map(([j])=>J.get(j)));
 const D=new Map([[s,0]]),P=new Map([[s,0]]),q=[s];
 for(const i of q)for(const[j,z]of F[i]){
   const h=D.get(i)+P.get(i)*z,p=1-P.get(i);
   if(!D.has(j)){D.set(j,h);P.set(j,p);q.push(j);}
   else expect(D.get(j)===h&&P.get(j)===p);
 }
 const active=[...new Set(W.flatMap(i=>[T[Math.floor(i/n)],T[i%n]]))].sort((a,b)=>a-b);
 return [active,A,Math.min(...D.values()),Math.max(...D.values()),Math.max(...W.map(i=>Math.abs(T[Math.floor(i/n)]-T[i%n])))];
}
const plus=(A,B)=>[...new Set([...A,...B])].sort((a,b)=>a-b);
const win=plus(S,[19,24,31,33,36]),ref=win.map(x=>49-x).reverse();
const set=[S,plus(S,[33,36]),plus(S,[13,16]),win,ref].map(x=>x.join()).sort().join("|");
for(const [a,b] of [[0,49],[-10,59]])expect([...new Set(boards(a,b).map(T=>graph(T)[0].join()))].sort().join("|")===set);
const den=[1,-4,4,0,-1,2,-1,1,0,0,1].map(BigInt);
for(const [j,T] of [win,ref].entries()){
 const [_,A,lo,hi,vmax]=graph(T);
 expect(A.length===56&&A.reduce((s,x)=>s+x.length,0)===66&&lo===-4&&hi===3&&vmax===7);
 const num=(j?[1,-3,2,0,0,0,-1,1]:[1,-3,2,0,-1,1]).map(BigInt);
 const mult=v=>A.map(row=>row.reduce((s,i)=>s+v[i],0n));
 let v=A.map((_,i)=>i===0?1n:0n), C=[];
 for(let n=0;n<=320;n++){if(n%4===0)C.push(v[0]);else expect(v[0]===0n);v=mult(v);}
 for(let n=0;n<C.length;n++)
   expect(den.reduce((s,d,j)=>s+d*(C[n-j]??0n),0n)===(num[n]??0n));
 // Cayley–Hamilton on the 56-dimensional four-step transfer completes the recurrence.
 v=A.map(()=>1n);for(let n=0;n<1200;n++){const w=mult(v);v=v.map((x,i)=>x+w[i]);}
 const w=mult(v);
 expect(w.every((x,i)=>121797768n*v[i]<100000000n*x&&100000000n*x<121797769n*v[i]));
}
```
