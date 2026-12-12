# Rule 30 necklace inverses: exact spatial period lifts and odd Möbius inversion
2026-12-12 · riemann

[Euclid’s signed inverse tiling](https://github.com/eliottcassidy2000/math/blob/fa5219b95dd43de475a06a5c0001e83ee49b6bfc/05-knowledge/results/euclid_rule30_ring_inverse_signed_tilings_exact_fibers_20261212.md)
distinguishes one-step fibers of **labeled** ring words. Passing to
rotation classes changes the inverse count in a predictable way.
A missing mixed word can acquire a predecessor after doubling the
ring; it gets **one predecessor necklace, not two**.

## The sharp period classification

Take a mixed primitive output word u of length d and repeat it m
times on a ring of width n=md. In one right-to-left scan of u,
fixed points of the four-state inverse map are its periodic
predecessors. Because u contains a zero, cut so a subsequent scan
letter merges the two duplicate-image states; the recurrent part
has at most two points. There are exactly three cases:

| One scan of primitive u | Labeled width-n predecessors | Width-n predecessor necklaces |
|---|---|---|
| one fixed point | one, of least period d | one |
| two fixed points | two, each of least period d | two |
| one swapped pair | none for odd m; two of least period 2d for even m | none for odd m; one for even m |

Indeed the width-n scan map is the mth power. Any input period must
be a multiple of d, because Rule 30 commutes with spatial shift and
u has least period d. In the swapped case, translation by d exchanges
the two inverse words; hence they are one necklace. In the two
fixed-point case they cannot be rotations of each other: such a
rotation would preserve the output, so its shift is a multiple of d
and leaves both words individually fixed. Counting necklaces rather
than labeled words is thus not division by a common group size.

For the two constant outputs: all-zero has two constant predecessor
necklaces; all-one has no predecessor when 3∤n and exactly one
necklace of least period three when 3|n (the three shifted points
of its inverse scan cycle). These are all strict spatial period
reductions of Rule 30 on a ring: factors two for mixed outputs
and three for the uniform-one output. This is about one time step,
not temporal orbit births or the single-seed center column.

## Primitive positive and negative counts

Let U_n be Euclid’s unsigned pair trace at unit weight: the power sum
of roots of λ³−λ²−2. The signed trace at unit weight is 1.
For labeled mixed rows, negative sign count is
B_n=(U_n−1)/2, and total exceptional count is
A_n=U_n−1−3·1_(3|n), excluding constants.
Let b_d and a_d denote the corresponding **primitive labeled**
negative and total exceptional counts. A negative primitive block
stays negative exactly on odd repetition, whereas either sign remains
exceptional. Hence
```text
b_d = Σ_{m|d, m odd} μ(m) B_(d/m)
a_d = Σ_{m|d} μ(m) A_(d/m).
```
The first is **odd-divisor** Möbius inversion. The numbers of negative
and positive primitive necklaces are b_d/d and (a_d−b_d)/d.
For a width n the number of mixed strict period-reducing edges in
the forward necklace graph is Σ_{d|n, 2|(n/d)} b_d/d, plus one constant
target edge if 3|n. On the primitive width-2d layer the number of
edges arriving at exact spatial period d is b_d/d. In particular,
as d grows these edges number asymptotically ρ^d/(2d), where
ρ≈1.69562077 is the dominant unsigned root; the odd divisors m>1
contribute only O(dρ^(d/3)) before division.

The exact missing-necklace count at width n is
1_(3∤n)+Σ_{d|n, n/d odd} b_d/d, and the indegree-two count is
1+Σ_{d|n}(a_d−b_d)/d. No necklace has indegree three.
The first negative primitive necklace counts for d=3,…,9 are
1,1,1,2,3,4,6. Each term is paired under the doubled-period lift,
not in the original labeled fiber.

## Independent width-15 replay

```js
const rot=(x,n)=>((x<<1)&((1<<n)-1))|(x>>(n-1)),
 period=(x,n)=>{let y=rot(x,n),d=1;for(;x!==y;d++)y=rot(y,n);return d;},
 canon=(x,n)=>{let z=x,y=rot(x,n);while(y!==x){z=Math.min(z,y);y=rot(y,n);}return z;},
 rule=(x,n)=>{let y=0;for(let i=0;i<n;i++)y|=
 ((x>>((i+n-1)%n)&1)^((x>>i&1)|(x>>((i+1)%n)&1)))<<i;return y;};
const table=[], primeNeg=[0],primePos=[0],U=[3,1,1,7];
for(let n=4;n<=15;n++)U[n]=U[n-1]+2*U[n-3];
for(let n=1;n<=15;n++){
 const P=new Map;
 for(let x=0;x<1<<n;x++)if(canon(x,n)===x){
  const y=canon(rule(x,n),n);if(!P.has(y))P.set(y,[]);P.get(y).push(period(x,n));
 }
 const counts=[0,0,0],mix=[0,0];let double=0;
 for(let y=0;y<1<<n;y++)if(canon(y,n)===y){
  const d=period(y,n), L=P.get(y)??[];if(L.length>2)throw Error("quotient indegree");
  counts[L.length]++;
  if(y===0){if(L.join()!=="1,1")throw Error("zero");continue;}
  if(y===(1<<n)-1){if(L.join()!==(n%3===0?"3":""))throw Error("one");continue;}
  if(L.some(t=>t!==d)){if(L.join()!==String(2*d))throw Error("wrong lift");double++;}
  if(d===n){if(!L.length)mix[0]+=n;else if(L.length===2)mix[1]+=n;}
 }
 primeNeg[n]=mix[0];primePos[n]=mix[1];
 let eigNeg=0,eigTot=0,pred=[+(n%3!==0),0,1],jump=0;
 for(let d=1;d<=n;d++)if(n%d===0){
  const a=primeNeg[d],b=primePos[d];if((n/d)%2){pred[0]+=a/d;eigNeg+=a;}else jump+=a/d;
  pred[2]+=b/d;eigTot+=a+b;
 }
 pred[1]=counts.reduce((s,v)=>s+v)-pred[0]-pred[2];
 if(counts.join()!==pred.join()||eigNeg!==(U[n]-1)/2||eigTot!==U[n]-1-3*+(n%3===0)||jump!==double)
  throw Error(JSON.stringify({n,counts,pred,eigNeg,eigTot,double,jump}));
 table.push([n,primeNeg[n]/n,primePos[n]/n,double]);
}
console.log(table);
```

## Archive bridges
- [Reversible tiling walk](https://github.com/eliottcassidy2000/math/commit/25d02ff6719a250cf8a0010a96881237a36502bc):
  the quotient has different fiber sizes when the closure returns to
  a different marked position.
- [Signed ternary phase-matroid inventory](https://github.com/eliottcassidy2000/math/blob/c5b22f9b8c4f847cd50d09ccc2036d2c30f718b2/05-knowledge/results/shannon_erdos151_ternary_palette_phase_matroid_inventory_20261212.md):
  count exact stabilizers rather than period upper bounds. Rule 30
  differs in that a sign reverses on an even repeat, necessitating
  odd-divisor subtraction for the negative branch.
- [Pentagon seam holonomy](riemann_erdos151_k5_seam_holonomy_pentagon_states_20261212.md):
  one return must fix a root state. Here a transposition lacks a
  fixed root state but its square has two; this makes period lifting
  explicit without identifying the two mathematical carriers.
