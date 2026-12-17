# Three Neményi periods: exact noisy budgets for simple loop probes

[Shannon's eleven descent signatures](https://github.com/eliottcassidy2000/math/blob/e669c43e18f55e50e88f7bf5230c13bd16deaf96/research/nemenyi-complete-descent-signatures-and-pentagon-ports.md) keep the named pressure, rotation, and translation periods. Here the target is **recover three arbitrary real signed pressure shifts**, not just decide whether a stress descends, and not recover all displacement data. The physical queries are simple positive loops around nonempty subsets of three named punctures, with no repeated winding and no reread of the same subset. Assume trivial chart multiplier. These readings are exactly the seven nonzero binary row vectors in dimension three, acting on the real pressure vector; they are not binary answers. Each subset can be enclosed by a simple loop (use a thin tree neighborhood avoiding other punctures), and homological additivity gives its exact answer.

This is a possible full-rank Neményi instance. For example the archived residue prescription realizes J=(1,i,0), I=(0,0,1); the three pressure coefficients in (a,Re b,Im b) are independent. The pressure anchor contributes no shift. No claim is made under nontrivial chart scale, where composition is semidirect rather than additive.

## Sharp fixed budget: 3, 4, 6, 7

For zero errors or erasures distance one is required; one erasure requires two; one arbitrary wrong real report requires three; one wrong plus an erasure requires four. A nonzero difference vector in R³ is hidden exactly on selected rows in its orthogonal plane. Thus the minimum distance of any bank is its size minus the largest number of its selected rows in a plane through zero.

In the list of seven nonzero binary rows, a plane has at most three rows. The dependent triples are precisely
```
{1,2,3}, {1,4,5}, {2,4,6}, {1,6,7}, {2,5,7}, {3,4,7}
```
using binary row numbers 1,…,7. These are six of the Fano lines. The seventh, {3,5,6}, has determinant of absolute value 2 and is **independent over R**, though not modulo two. In particular a five-row bank cannot have distance three: deleting two rows cannot hit all six dependent triples. Indeed each row lies in at most three Fano lines, and any pair lies on one common Fano line; their union covers at most five of the seven Fano lines and therefore at most five of these six. Conversely any six rows have distance three, and all seven have distance four. For distance two use {1,2,4,7}, whose three-element subsets are all independent; fewer than four rows cannot achieve distance two. For a clean read choose the three singleton loops.

So the minima are exactly **3, 4, 6, 7** for the four fault regimes. This matches the numerical budget of the [six-state Petersen matching reader](https://github.com/eliottcassidy2000/math/blob/adc7941c26b5324431f23dcdd3eda6e0b76031c6/research/petersen-charge-parity-walsh-and-matching-fault-budgets.md), but by a different certificate: the pressure problem is real linear reconstruction and rank, not a binary code on six states. If extra windings were allowed, arbitrary integer Vandermonde rows would give five reads at distance three; the simple-loop restriction actually costs one.

## Feedback still needs six for one wrong report

Consider any strategy with at most five distinct subset reads. Follow zero answers for the first three queries and let their real row rank be r. They must ask at least three queries, already needed without noise.

If r≤2, these three readings are compatible, without error, with a whole line of inputs. Two further reads cannot protect one unknown real parameter against one wrong answer: choose two distinct points on that line, answer the fourth as the first point and the adaptive fifth as the second. Both are valid histories with at most one wrong read.

If r=3, use those three rows as a coordinate basis; their zero reports name the origin. Write the fourth query in those coordinates as a=(a₁,a₂,a₃). If one a_i is zero, give fourth reply zero. An alternative nonzero input on that axis matches queries 2–4 except its own original coordinate; give the fifth reply of this alternative. The origin explains it with at most one error on the fifth, so the strategy fails.

Otherwise give a nonzero fourth reply δ. The four possible inputs include the origin (fourth reply wrong) and δ/a_i times each of the three coordinate axes (the respective original reply wrong). A fifth row b must separate all four reals 0,δb₁/a₁,δb₂/a₂,δb₃/a₃ with no further lie. No pair of remaining nonzero binary rows does so for any binary basis of three. The following small exact determinant certificate enumerates this last assertion; the impossibility already covers feedback because the fifth row was allowed to depend on δ. The fixed six-row bank shows attainability.

```js
const F=Array.from({length:7},(_,j)=>[0,1,2].map(i=>(j+1)>>i&1));
const det=A=>A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])
 -A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])
 +A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]);
const coeff=(A,v)=>[0,1,2].map(i=>det(A.map((u,j)=>i===j?v:u)));
let dependent=0, slices=0;
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++){
 const I=[i,j,k],A=I.map(x=>F[x]);if(!det(A)){dependent++;continue;}
 for(let q=0;q<7;q++)if(!I.includes(q)){
  const a=coeff(A,F[q]);if(a.includes(0))continue;
  slices++;
  for(let r=0;r<7;r++)if(r!==q&&!I.includes(r)){
   const b=coeff(A,F[r]);
   if(!b.includes(0)&&a.every((x,j)=>a.every((y,i)=>i===j||b[j]*y!==b[i]*x)))
    throw Error([I,q,r]);
  }
 }
}
if(dependent!==6||slices!==44)throw Error('census');
```

This is readout of true real transport. Rebracketing a composite loop does not change the row, but it does not let one use arbitrary integer rows within the simple-loop budget. The [archived registered tilings](https://github.com/eliottcassidy2000/math/blob/adc7941c26b5324431f23dcdd3eda6e0b76031c6/05-knowledge/results/ramanujan_tournament_frobenius_registered_seam_tensor_20261212.md) likewise keep the middle incidence before multiplying. The [named pressure monodromy](https://github.com/eliottcassidy2000/math/blob/04f9ccb34cfa91ebab257c3e9d30548914357d8e/research/nemenyi-mac-lane-global-pressure-monodromy.md) explains why additivity requires trivial scale. The [fresh Pascal collar](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-two-hot-sites-fresh-pascal-collar-query-budgets.md) is another exact fresh-query problem, but its binary decoder and fault costs do not transfer to arbitrary real errors here.
