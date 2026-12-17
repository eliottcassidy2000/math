# Twenty-one physical 64-grid reads correct one wrong count over every modulus

Use odd phase representatives 1,3,…,31 on N=64. Each actual continuation probe indexed by odd parts L reads the sum of the unknown phase coordinates on phases clearing all guards (4u for u in L). The unknown phase vector is arbitrary; errors alter one entire count by an arbitrary amount in the coefficient ring. The probe bank is fixed in advance and no probe is repeated.

**Theorem.** Twenty-one physical probes suffice, all of degree at most three, to recover the whole sixteen-coordinate state over Z and over every Z/MZ despite one wrong count. No smaller fixed bank can have this universal property, or even the corresponding property over F_2. The same bank corrects any two flagged erasures. This is a stronger observation model than the noiseless [16-read unimodular bank](https://github.com/eliottcassidy2000/math/blob/75495e7c0723055a0068388a4e5cfe840b8884af/research/lonely-runner-64-grid-unimodular-degree-three-continuation-bank.md), and concerns a different tensor than the [noisy four-coset seam](https://github.com/eliottcassidy2000/abstract-structures/blob/d2308e0d6927922b6d6027c9955a79864bcde753/research/lonely-runner-four-coset-noisy-physical-probes.md).

## The bank and integer robustness

Start with the sixteen unimodular reads. Append the following actual guard tuples:

    (3,15,19), (3,13), (3,11,25), (21,23), (3,15,23).

In the coordinates given by the first sixteen counts, the whole bank is [I;E] with the integral 5 by 16 matrix E in the replay. To tolerate *any* two missing equations over *every* ring Z/MZ, check the following:

* If both deleted rows come from E, all identity rows survive.
* If one identity row and one extra row are deleted, the four remaining entries in the missing column have gcd 1, so their integer combinations recover the unknown.
* If two identity rows are deleted, the 2×2 minors of the corresponding pair of columns of E have gcd 1, so those columns have an integer left inverse. This is stronger than exhibiting rank over Q, or even showing that the two columns are distinct binary syndromes.

The replay checks all 80 single-column gcds and all 120 pairs of column minors. Thus all 210 two-erasure subbanks generate the full integer read lattice. If two different phase states could explain a sequence with one wrong reply each, their correct count sequences could differ in at most two rows. Delete those rows and use the verified left inverse: the states must coincide. A decoder can try the finitely many locations of one altered count and keep the unique consistent state, without rereading a cell.

## Optimality over the binary field

There are 2^16 possible states over F_2. For an m-read bank the m+1 words within one bit error of each valid answer word must be disjoint. Hence 2^16(m+1)≤2^m, impossible for m≤20. The 21-read bank attains this lower bound without lifting an abstract binary code into unphysical probes: each row is an actual safe-phase intersection, and the integer minor checks handle every odd prime as well.

## Replay

```js
const B=[[],[1,3,5],[5],[1,5],[25],[1,25],[61],[1,61],[3,5],[1,49],[53],[1,53],[9],[1,9],[45],[1,45]];
const L=[[3,15,19],[3,13],[3,11,25],[21,23],[3,15,23]];
const E=[[-2,-25,5,9,4,-20,2,26,-9,2,3,-15,-1,5,-2,12],[1,17,-1,-7,-1,10,0,-15,2,-1,-1,8,0,-2,0,-6],[1,9,-4,-3,-3,11,-1,-12,7,-1,-2,8,1,-3,2,-7],[2,17,-3,-6,-2,12,-1,-17,5,-1,-2,9,0,-3,1,-7],[-2,-24,7,7,5,-21,2,27,-11,2,4,-16,-2,6,-3,13]];
const row=G=>Array.from({length:16},(_,i)=>Number(G.every(u=>{
  const x=u*(2*i+1)%64;return x>16&&x<48;
})));
const M=B.map(row);
function det(A){
  A=A.map(r=>r.map(BigInt));let d=1n,s=1n;
  for(let k=0;k+1<A.length;k++){
    let i=k;while(i<A.length&&!A[i][k])i++;if(i===A.length)return 0n;
    if(i!==k){[A[i],A[k]]=[A[k],A[i]];s=-s;}
    const p=A[k][k];
    for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++)
      A[i][j]=(p*A[i][j]-A[i][k]*A[k][j])/d;
    for(let i=k+1;i<A.length;i++)A[i][k]=0n;
    d=p;
  }return s*A.at(-1).at(-1);
}
if(det(M)!==-1n)throw Error("basis");
for(let k=0;k<5;k++)for(let j=0;j<16;j++)
 if(E[k].reduce((s,x,i)=>s+x*M[i][j],0)!==row(L[k])[j])throw Error("physical row");
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
for(let i=0;i<16;i++){
 for(let k=0;k<5;k++)
  if(E.filter((_,j)=>j!==k).map(r=>r[i]).reduce(gcd,0)!==1)throw Error("one column");
 for(let j=i+1;j<16;j++){
  let g=0;
  for(let k=0;k<5;k++)for(let l=k+1;l<5;l++)
   g=gcd(g,E[k][i]*E[l][j]-E[k][j]*E[l][i]);
  if(g!==1)throw Error("two columns");
 }
}
```

The finite decoder stops because each candidate erasure location is checked once. Robust recovery here is for one fixed arithmetic grid and does not assert that covers can or cannot persist on larger denominators.
