# Fixed Frobenius parities for low-rank dyadic Tate ambiguities

The [rank-one parity bank](https://github.com/eliottcassidy2000/abstract-structures/blob/69a9e30697f2659c09f88eefc13a13fbaf7d3fb1/abstract-concepts/tate-dyadic-rank-one-universal-parity-bank.md) uses the first Frobenius coefficient of a decomposable alternating form. There is a direct extension to any promised rank r of the reduced target: **rg fixed binary parity reads suffice** in rank g whenever r<g/2. The arbitrary-rank fallback is all binom(g,2) alternating coordinates. For example, in rank six, **12 fixed parity bits** suffice for all rank-at-most-two targets, instead of 15 edge bits. We also get sharp universal rank-one erasure and near-complete one-lie prices below. These are reads of the period-matrix bits in the linked frame; they are not point labels, arbitrary linked perturbations, or claims about unlinked towers.

## Rank-metric repair by consecutive coefficients

After the identity and irreducible anchors, a top-digit difference is W=XT+TX, where T is the known reduced symmetric target of rank at most r and X is multiplication by an anchor-field element. Thus W is alternating and rank(W)≤2r. Put V=F_(2^g) and identify alternating bivectors with their trace-linearized maps. In detail the term v∧w corresponds to the map
```
x ↦ v Tr(w x) + w Tr(v x).
```
The trace pairing is nonsingular, so this identification preserves rank. Such maps have unique representation W(x)=Σ_{j=0}^{g−1} c_j x^(2^j), with c₀=0 and c_(g−j)=c_j^(2^(g−j)). These identities follow directly by expanding the trace on v∧w, then linearly for every bivector.

Read c₁,…,c_r in a fixed binary basis. They are rg predetermined parities. If they all vanish, so do the reflected coefficients and c₀. The only possible support is r+1,…,g−r−1. Substitute an inverse Frobenius on the argument to move this interval to start at degree zero in the Frobenius index. A nonzero map then has polynomial degree at most 2^(g−2r−2), hence kernel dimension at most g−2r−2 and rank at least 2r+2, a contradiction. If the interval is empty, the map was zero immediately. This proves that the bank separates every allowed fiber. It also supplies an exact decoder: solve the binary equations for X modulo the known target's commuting subfield, then apply its commutator. No claim of optimality for r>1 is made. This is the alternating rank-code principle of [Delsarte–Goethals](https://dblp.uni-trier.de/db/journals/jct/jcta19.html), stated here in the actual Tate comparison coordinates. When r reaches g/2, the middle self-paired coefficient, if present, needs only g/2 bits; the whole list then has binom(g,2) bits.

## Noise: one erasure exact, and one lie in almost every odd rank

For rank-one targets and g≥3 the minimum universal clean bank is g as in the cited rank-one proof. One announced erasure thus requires at least g+1 fixed readings (delete any one) and exactly g+1 suffice by appending overall parity to the clean g-bit bank. More generally a linear binary [m,g,2s+e+1] code applied to the coefficient output gives a universal fixed bank against s lies and e erasures. Composing with the coefficient map keeps all readouts fixed linear parities on the original matrix.

For one lie, let m_U be the optimal fixed parity budget. The standard binary Hamming construction gives
```
m_U ≤ min{m : 2^(m−g)≥m+1}.
```
Indeed choose an (m−g)-row check matrix with distinct nonzero columns containing its basis columns; its nullspace has dimension g and minimum distance at least three.

If g is **odd**, every read functional defines an alternating form on odd-dimensional V, hence it vanishes on a radical vector w≠0. On the target w w^T the corresponding bit is constant across the fiber: the ambiguity is w∧V. Puncturing that constant bit gives an (m−1)-bit code of dimension g−1 and minimum distance at least three. Disjoint radius-one Hamming balls therefore give
```
m_U ≥ min{m : 2^(m−g)≥m}.
```
The bounds coincide except possibly when g=2^k−k for odd k≥3 (equality in the latter test), where at most one bit is unsettled. In particular g=7 has exact budget 11; g=5 is bounded between 8 and 9 by this general argument. The [concurrent rank-five analysis](https://github.com/eliottcassidy2000/math/commit/d865003da009a00709cc63d5d77ee891b10308ca) proves 9 by excluding the two remaining quotient types. Without the odd-rank radical argument, any known rank-one fiber still gives 2^(m−g+1)≥m+1, and deleting any two bits gives the clean lower bound g+2. The one-erasure result is uniform in all ranks g≥3.

The [older blue tiling code](https://github.com/eliottcassidy2000/math/blob/fc13beb056250016c9307348a367fbf45060d47f/01-canon/theorems/THM-477-the-blue-code.md) also identifies missing marks as an explicit linear quotient, but there the hypotenuse is a coordinate defect. Here a whole alternating low-rank tensor can hide, so Frobenius parity, not a single coordinate list, prices the repair. The [rank-conditioned stabilizer census](https://github.com/eliottcassidy2000/math/commit/12bd0223b3b46109b9fbc50af621aed600aded16) determines known-target ambiguity dimensions, a different question from a universal binary bank.

**Exact replay.** 73,866 alternating forms (exhaustive through g=6, sampled at g=7,8), with 878 rank-two checks and all nine exhaustively accessible coefficient-bank image sizes. No arithmetic prime-gap inference follows from the code calculation.

```js
const polys=[0,0,7,11,19,37,67,131,283];
const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
let forms=0,survived=0,rankOne=0;
for(let g=2;g<=8;g++){
 const n=1<<g,mask=n-1,G=polys[g],edges=[];
 const mul=(a,b)=>{let z=0;for(;b;b>>=1){if(b&1)z^=a;a<<=1;if(a&n)a^=G;}return z&mask;};
 function pow(a,e){let z=1;while(e){if(e&1)z=mul(z,a);a=mul(a,a);e>>=1;}return z;}
 for(let v=1;v<n;v++)if(pow(v,n-1)!==1)throw Error('field');
 for(let i=0;i<g;i++)for(let j=i+1;j<g;j++)edges.push([i,j]);
 let cb=edges.map(([i,j])=>Array.from({length:g},(_,k)=>
   mul(1<<i,pow(1<<j,1<<k))^mul(1<<j,pow(1<<i,1<<k))));
 const spectra=Array.from({length:Math.floor(g/2)+1},()=>new Set());
 const E=edges.length,limit=g<=6?(1<<E):20000;let seed=g;
 for(let cnt=0;cnt<limit;cnt++){
  let bits=cnt;if(g>6){seed=(Math.imul(seed,1664525)+1013904223)>>>0;bits=seed&((1<<E)-1);}
  let R=Array(g).fill(0),c=Array(g).fill(0);
  for(let e=0;e<E;e++)if((bits>>e)&1){
   const [i,j]=edges[e];R[i]^=1<<j;R[j]^=1<<i;cb[e].forEach((x,k)=>c[k]^=x);
  }
  let rank=0;
  for(let i=0;i<g;i++){
   const j=R.findIndex((x,k)=>k>=rank&&(x>>i&1));if(j<0)continue;
   [R[j],R[rank]]=[R[rank],R[j]];
   for(let k=rank+1;k<g;k++)if(R[k]>>i&1)R[k]^=R[rank];rank++;
  }
  if(rank%2||c[0])throw Error('alternating');
  for(let r=1;r<=Math.floor(g/2);r++){
   if(rank&&rank<=2*r&&!c.slice(1,r+1).some(Boolean))throw Error('distance');
   if(g<=6) spectra[r].add(c.slice(1,r+1).join(','));
  }
  if(rank===2){rankOne++;if(!c[1]||pc(c[1])+(pc(c[1])%2)<2)throw Error('erasure');}
  forms++;
 }
 if(g<=6)for(let r=1;r<=Math.floor(g/2);r++){
  const bits=r*g-(2*r===g?g/2:0);
  if(spectra[r].size!==2**bits)throw Error('image dimension');
  survived++;
 }
}
console.log({forms,rankOne,survived});
```
