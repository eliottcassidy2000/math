# The period-24 seam has two different normalizer ladders

Take the prior Riesel covering phases A=(0,1,0,7,3,23) at moduli (2,4,3,12,8,24) with labels (3,5,7,13,17,241). The reflected cover has phases -A. All groups below are concrete permutation groups inside Aff(Z/24); this is a normalizer computation, not an abstract automorphism-tower theorem.

## Three levels of information

* Keep only covered/uncovered: every phase is covered, and the stabilizer is the full affine group of order 192.
* Keep multiplicity, but not the guard names: the stabilizer is the Klein four K={x,7x+6,13x+12,19x+18}. Keeping all six names gives exactly the same subgroup. The three inclusion-minimal named guard banks recovering K are {7,241}, {13,241}, {7,13,17}.
* Keep both multiplicity functions (A and -A) separately: the common stabilizer is L={x,13x+12}. This compares two oriented readings without treating reflection itself as a symmetry of each side.

The double-covered positions for A are {0,3,6,9,12,18,19,21}; all others have multiplicity one. For the reflected side negate that set modulo 24. The two readings need not live at the same mark to define their own conjugate subgroups, but their common stabilizer is for the stated alignment. Every matrix below uses the same marked phase origin.

Inside the affine group the iterated normalizer orders are 4 -> 48 -> 96 -> 192 for K, but 2 -> 96 -> 192 for L. This is exact finite subgroup growth. It is not a purported identification with the divergent automorphism tower in the linked paper.

## What the tournament forgets

No nonidentity element of K can act on a tournament on these 24 phase vertices, even allowing a global reversal of all arcs. Every such element is an involution with a moved pair, ruling out arc preservation. Every such element also fixes at least six points (counts 6,12,6), so any pair of fixed points rules out arc reversal. This is an obstruction to an equivariant tournament on the same phase set, not to an auxiliary marked tournament with a different action.

On the phase set, the topology of all unions of K-orbits sits strictly between discrete and indiscrete. Its Kolmogorov quotient is a discrete 12-point set; L gives a discrete 18-point quotient. Keeping only coverage gives one point. These topologies are partitions of the finite phase set, not topologies on the elliptic curve or complement of a torus knot.

The [perfect hexagon](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/hexagon) keeps three orientation-resolved shape registers even when the area read is constant. The [four-way Mondrian certificate](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/four-way-junction) keeps an exact position on each side of a seam: the upstream [24-tile square](https://github.com/platers/mondrian-problem) contributes a cut at 5/24 which rescales to 1/5 under 24/25. This is the same distinction between a constant coarse read and a marked comparison, not an equivalence of tiling and Riesel. The mod-5 elliptic/Petersen construction in the thread is an odd-order affine model; this mod-24 calculation states exactly where the same-vertex directed realization breaks.

## Reproduce

```js
const d=[2,4,3,12,8,24], r=[0,1,0,7,3,23], p=[3,5,7,13,17,241];
const X=Array.from({length:24},(_,i)=>i);
const H=[1,5,7,11,13,17,19,23].flatMap(u=>X.map(b=>[u,b]));
const mod=x=>(x%24+24)%24;
const act=([u,b],x)=>mod(u*x+b);
const m=(x,s)=>d.reduce((z,a,i)=>z+Number((x-s*r[i])%a===0),0);
const K=H.filter(g=>X.every(x=>m(x,1)===m(act(g,x),1)));
const L=K.filter(g=>X.every(x=>m(x,-1)===m(act(g,x),-1)));
const named=mask=>H.filter(([u,b])=>d.every((a,i)=>!(mask>>i&1)||
                 (u*r[i]+b-r[i])%a===0));
const mins=X.concat(Array.from({length:40},(_,i)=>i+24))
 .filter(s=>named(s).length===4&&d.every((a,i)=>!(s>>i&1)||named(s^(1<<i)).length>4))
 .map(s=>p.filter((q,i)=>s>>i&1));
const norm=G=>{const s=new Set(G.map(String));return H.filter(([u,b])=>
 G.every(([v,c])=>s.has([v,mod(u*c+(1-v)*b)].join(','))));};
const ladder=G=>{const sizes=[G.length];for(;;){const B=norm(G);
 if(B.length===G.length)return sizes; sizes.push(B.length);G=B;}};
const orbitCount=G=>new Set(X.map(x=>Math.min(...G.map(g=>act(g,x))))).size;
console.log({K,L,mins,k:ladder(K),l:ladder(L),orbits:[orbitCount(K),orbitCount(L)],
 fixes:K.map(g=>X.filter(x=>act(g,x)===x).length)});
```
