# The exact Smith delay after local overlaps have been divided out

The [Smith-delay bound](https://github.com/eliottcassidy2000/abstract-structures/blob/aab32dadd2e65e0a014c9586c060a869fa58faaf/research/marked-overlap-persistence-smith-delay.md) uses the largest Smith valuation of the whole marked matrix. After quotienting by the local exchanges that valuation can overestimate the delay by an arbitrarily large amount. Here is the exact quotient and its transition map.

Let O be a DVR, π a uniformizer, E=O^r, and V:O^n→E a marked matrix. A collection of named supports `𝒥` (e.g. all coordinate pairs) specifies which exchanges count as local. Write I=im V, I_J=im(V restricted to J), and L=ker V. At precision N let K_N be the kernel of V mod π^N divided by the span of the kernels supported in the named J. Define its transient quotient G_N=K_N/im(L). For a submodule A⊆E use A:π^N={y∈E:π^N y∈A}; this colon is in the original target lattice, not in the fraction field.

**Exact at every precision:**

    G_N ≅ (I:π^N) / [ I + Σ_{J∈𝒥}(I_J:π^N) ].

Under this isomorphism reduction from depth M≥N is **multiplication by π^(M−N)**, with numerator and denominator evaluated at their respective levels. In particular, a group size at each level is not a specification of the transition.

### Proof

For a kernel representative x with Vx∈π^N E, send x to Vx/π^N modulo I. It is onto I:π^N modulo I: for a specified y in the colon, lift π^N y through V. Its kernel modulo π^N consists exactly of reductions of L, since Vx/π^N=Vz implies x−π^N z∈L. A representative supported in J maps onto I_J:π^N modulo I, by lifting through V restricted to that support. Quotienting gives the formula. If x is a representative at depth M, computing the same formula on its reduction at N changes the division from π^M to π^N. This gives the indicated transition, including on all images of the local exchanges.

### Actual delay and a sharp separation

Write A^sat=E∩(A⊗Frac(O)). For N beyond all the Smith shifts of V and the finitely many V restricted to J, all colons stabilize and the fixed finite torsion module is

    G = I^sat / [ I + Σ_J I_J^sat ].

Within that depth range, the number of extra digits needed to eliminate every nonintegral relation **after local exchanges** is exactly the least δ≥0 with π^δ G=0: it is the largest Smith valuation of the *relative* target quotient, with zero for the zero module. The reason is that the transient transition is π^t on G, so for t<δ a largest cyclic factor still has a nonzero image. When the supports cover all coordinates, I is already contained in the sum and can be omitted from the denominator. Larger allowed supports monotonically reduce this late exponent.

For s>t≥1 take the five primitive columns, with disjoint coordinate blocks,

    e1, e1+π^s e2    |    e3, e4, e3+e4+π^t e5.

With all pairs allowed, the first pair saturates the first two-dimensional block and removes its entire π^s channel. Every other pair is already saturated: within the triple it has a unit minor; across the blocks the two primitive directions are independent in disjoint coordinates. Globally the Smith torsion has orders π^s and π^t, but the residual ghost module is only O/π^t and the exact delay is t. Without the local quotient the delay would be s. Adding the named triple to the allowed supports removes the last channel as well. This is a local relation-lift rule; it supplies neither the real coefficient height nor the arithmetic comparison between distinct primes.

### Exact replay

The following brute-force small full-rank examples compare the image of reduction of kernel relations modulo pair exchanges with the image of multiplication on the predicted target quotient. In these checks the ambient rank and column count are both three and the determinant valuation is at most two, so the colon lattices and their pair restrictions are stabilized at N=2 (the primitive-pair minor valuations cannot exceed the full determinant valuation in the square full-rank case).

```js
let checks=0,examples=0,seed=4409;
const rnd=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>16)%7-3;
const det=A=>A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]);
const mod=(x,m)=>(x%m+m)%m;
const loop=(q,fn)=>{for(let x=0;x<q;x++)for(let y=0;y<q;y++)for(let z=0;z<q;z++)fn([x,y,z]);};
const mul=(A,x)=>A.map(r=>r.reduce((s,b,i)=>s+b*x[i],0));
const pack=(x,m)=>x.reduce((a,b,i)=>a+mod(b,m)*m**i,0);
function closure(gens,q){
 let a=new Set([0]);
 for(const z of gens){
   const copy=[...a];
   for(const x of copy)for(let u=1;u<q;u++){
    const v=Array.from({length:3},(_,i)=>(Math.floor(x/q**i)%q)+u*(Math.floor(z/q**i)%q));
    a.add(pack(v,q));
   }
 }
 return a;
}
while(examples<54){
 const A=Array.from({length:3},()=>Array.from({length:3},rnd));
 const de=det(A);if(!de||de%8===0||[0,1,2].some(j=>A.every(r=>r[j]%2===0)))continue;
 const s=de%2?0:de%4?1:2, Q=1<<s;
 const level=(n)=>{
  const q=1<<n,K=[],pairs=new Set();
  loop(q,x=>{const y=mul(A,x);if(y.some(v=>v%q))return;K.push(x);if(x.includes(0))pairs.add(pack(x,q));});
  return [K,closure(pairs,q)];
 };
 const n=2,[K,P]=level(n),q=1<<n;
 const generators=[...A[0].keys()].map(j=>pack(A.map(r=>r[j]),Q));
 loop(q,x=>{if(!x.includes(0))return;const v=mul(A,x);if(v.every(y=>y%q===0))generators.push(pack(v.map(y=>y/q),Q));});
 const S=closure(new Set(generators),Q);
 for(let b=0;b<=s;b++){
  const [deep]=level(n+b);
  const seen=new Set();
  for(const z of deep)for(const e of P)seen.add(pack(z.map((v,i)=>v+(Math.floor(e/q**i)%q)),q));
  const pred=closure(new Set([...S,...K.map(x=>pack(mul(A,x).map(y=>y/q*2**b),Q))]),Q);
  if(seen.size/P.size!==pred.size/S.size)throw Error(JSON.stringify([A,n,b,seen.size,P.size,pred.size,S.size]));
  checks++;
 }
 examples++;
}
if(checks!==91)throw Error(checks); console.log(checks);
```
