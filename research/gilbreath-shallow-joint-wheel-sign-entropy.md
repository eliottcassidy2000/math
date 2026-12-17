# Joint prime wheels thin the shallow Gilbreath sign language

For consecutive odd primes P_i, let G_i=(P_(i+1)−P_i)/2 and B_i=|G_(i+1)−G_i|. Suppose all primes in the block exceed the prime factors of an odd squarefree M and the B_i have a common *unit* residue r mod M. Which length-L sign tapes can pass the wheel? The exponential growth rates, with arbitrary start, are:

| wheel | per-sign growth |
|---|---:|
| 3 | (1+√5)/2 |
| 15 | 1.408263585… |
| 105 | between 1.27298 and 1.27301 |

These are sharp for modularly legal sign tapes, not for actual consecutive primes. In particular adding mod 5 and mod 7 leaves exponential growth but reduces the exponent strictly. The lower bound from the [four-address return language](https://github.com/eliottcassidy2000/math/blob/c1e90dbadd35d93a768c875db17ceaa3f130728f/research/gilbreath-four-site-wheel-exact-return-language.md) survives every odd wheel at rate 2^(1/4); the mod-105 upper bound does not contradict it.

## Exact product with a shared sign

Extend [the mod-3 sign clock](https://github.com/eliottcassidy2000/math/blob/cbb9a656b069640e0ae029fae0953e7de883ea83/research/weil-gilbreath-mod3-depth-two-first-hit-automaton.md). Set a=P_i/(2r), b=P_(i+1)/(2r) in Z/M. Both a,b must be units, and next normalized prime c=2b−a+σ, where σ is the actual sign of G_(i+1)−G_i. Draw an arrow (a,b)→(b,c) only if c is a unit. The sign, not merely the edge count, is synchronized across the mod-3, mod-5 and mod-7 projections. Consequently one must multiply the sign-labeled transition matrices in the CRT tensor product and then sum over the *same* sign choice; multiplying separate total counts does not give the language.

A fixed start and sign tape determine the path uniquely. Conversely each accepted tape counts at least one and at most φ(M)^2 times among paths, so path and tape exponential rates coincide. Every modular path lifts to a finite strictly increasing integer list passing the named wheel: choose a sufficiently large positive half-gap in the initial residue and take signed increments with alternating magnitudes r and r+M, with r represented between 1 and M−1. Choose the starting integer odd with the specified residue. The B row then alternates and its next row is a constant **positive M**. This lift is not asserted to pass additional prime tests or to realize consecutive primes.

## Exact spectral certificates

The growth rate is the largest Perron root among the strongly connected components, by nonnegative matrix theory. At M=15 the only nontrivial components have sizes 50 and 4; the latter is a directed cycle. Refining the 50 states by their outgoing class multisets stabilizes at 20 classes. The quotient is equitable, so its Perron vector lifts; the quotient's characteristic polynomial has descending coefficients

    1,−1,−1,1,−2,2,0,0,1,−1,0,−2,2,−1,1,0,−1,2,0,0,0.

The growth rate is its largest positive root. At M=105 the large component has 1314 states; the remaining cyclic components are directed cycles of length 2 or 4. Apply the positive-vector bounds min_i(Av)_i/v_i ≤ ρ(A) ≤ max_i(Av)_i/v_i to v=(I+A)^3200·1 on the large component. The displayed interval follows by exact integer inequalities. This is a modular obstruction on entropy, not on arbitrarily long lengths, and has no leading-wall or Cramér conclusion.

```js
function wheel(M){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const U=Array.from({length:M},(_,i)=>i).filter(i=>gcd(i,M)===1);
 const V=U.flatMap(a=>U.map(b=>[a,b])),id=new Map(V.map(([a,b],j)=>[a*M+b,j]));
 const E=V.map(([a,b])=>[-1,1].map(s=>id.get(b*M+(2*b-a+s+2*M)%M)).filter(x=>x!==undefined));
 const idx=V.map(()=>-1),lo=idx.slice(),on=new Set(),st=[],cs=[];let k=0;
 function go(v){
   idx[v]=lo[v]=k++;st.push(v);on.add(v);
   for(const w of E[v])if(idx[w]<0){go(w);lo[v]=Math.min(lo[v],lo[w]);}
   else if(on.has(w))lo[v]=Math.min(lo[v],idx[w]);
   if(lo[v]===idx[v]){const S=[];let w;do{w=st.pop();on.delete(w);S.push(w);}while(w!==v);cs.push(S);}
 }
 for(let i=0;i<V.length;i++)if(idx[i]<0)go(i);
 cs.sort((a,b)=>b.length-a.length);
 return {E,cs};
}
const w=wheel(15),z=wheel(105);
for(const [{E,cs},n] of [[w,50],[z,1314]]){
 if(cs[0].length!==n)throw Error("main size");
 for(const C of cs.slice(1)){
   const S=new Set(C);
   if(C.some(i=>E[i].filter(j=>S.has(j)).length>1))throw Error("non-cycle");
 }
}
const V=w.cs[0],S=new Set(V),Q0=V.map(i=>w.E[i].filter(j=>S.has(j)));
let cl=w.E.map(()=>0),last=1;
for(;;){
 const m=new Map(),p=cl.slice();
 V.forEach((i,k)=>{const s=[cl[i],Q0[k].map(j=>cl[j]).sort()].join("|");if(!m.has(s))m.set(s,m.size);p[i]=m.get(s);});
 cl=p;if(m.size===last)break;last=m.size;
}
const Q=Array.from({length:last},(_,i)=>Q0[V.findIndex(j=>cl[j]===i)].map(j=>cl[j]));
let B=Q.map((_,i)=>Q.map((_,j)=>BigInt(i===j))),p=[1n];
for(let k=1;k<=Q.length;k++){
 B=Q.map(e=>Q.map((_,j)=>e.reduce((a,i)=>a+B[i][j],0n)));
 const t=B.reduce((a,r,i)=>a+r[i],0n);
 if(t%BigInt(k))throw Error("trace");
 const c=-t/BigInt(k);p.push(c);B.forEach((r,i)=>r[i]+=c);
}
if(p.join()!= "1,-1,-1,1,-2,2,0,0,1,-1,0,-2,2,-1,1,0,-1,2,0,0,0")throw Error("polynomial");
const W=z.cs[0],J=new Map(W.map((j,i)=>[j,i]));
const F=W.map(j=>z.E[j].filter(k=>J.has(k)).map(k=>J.get(k)));
const A=a=>F.map(e=>e.reduce((b,i)=>b+a[i],0n));
let a=F.map(()=>1n);
for(let k=0;k<3200;k++)a=A(a).map((x,j)=>x+a[j]);
const b=A(a);
if(a.some((v,i)=>b[i]*100000n<=127298n*v||b[i]*100000n>=127301n*v))throw Error("interval");
```
