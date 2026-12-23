# Exact seven-symbol optimal banks: the per-triple cap is also sufficient
2026-12-23 Euclid. Strengthens [the analytical necessity](https://github.com/eliottcassidy2000/math/commit/349fdc1117e57199fd95873a07132293e1922249) and [exact efficiency rail](https://github.com/eliottcassidy2000/math/commit/d6791a3ff9bee9a0abd84f1db579057be11a5e72). Read actual [crypto-note 000160 README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000160-circuit-size-to-depth/README.md) this session for the distinction between recycling aggregate checks and retaining all constraints. This is a pure finite signed subset-code theorem, not the circuit-depth claim.

**Complete characterization.** For a multiset of seven-symbol subset scalar cuts, distance D and number m achieve the fractional optimum D/m=4/7 iff it is, up to complement, a 2-(7,3,t) multiset of triples with EVERY block's multiplicity at most floor(t/3). Necessarily m=7t,D=4t,t≥3. Thus all efficient banks are integer points of a concrete bounded design polytope; no additional direction constraints survive.

## Balanced four-symbol directions are entirely local
Take any triple R and let f be its multiplicity. Its complement Q is a four-set. From the design, the number n_3 of cuts wholly in Q is t−f, using the moment equations from the previous note. Split Q arbitrarily into two +1 and two −1 labels, put zero on R. Among cuts with exactly two labels from Q, the zero cuts use a cross pair between the signs. There are four cross pairs, each with λ=t incidences; every cut wholly in Q contains precisely two cross pairs and must be subtracted twice. Thus the number of zero cuts is
f+4t−2n_3 = 2t+3f.
It is the SAME for all three sign partitions, not only their average. Hence these directions alone require f≤floor(t/3). At the cap t divisible by3 all three directions are tight.

## Every remaining direction is safe under the cap
It suffices to examine primitive integer directions with all coordinates in [−6,6]. To prove this, take any nonzero zero-total real direction and the zero triple rows it annihilates. Their span, inside the six-dimensional zero-total dual space, has dimension≤5. Extend its independent rows to five independent subset rows on that space. The common nullspace with the total-sum equation is then one-dimensional in Q^7, spanned by the integer alternating cofactors of a 6×7 binary matrix (first row all ones). Each cofactor is a 6×6 determinant with one all-ones row; subtract one column from its other five, expand at that row, and flip signs rowwise to obtain a 5×5 0/1 determinant. Its absolute value is at most 6^3/2^5=6.75 by the standard bordered ±1 Hadamard bound, hence at most6. Dividing the integer cofactor vector by its gcd preserves every original zero read. Consequently a worst direction can always be found among the bounded primitive vectors; the argument does not assume that original coefficients are small.

The following tiny sorted enumeration covers all 1,539 primitive seven-tuples in that box with zero sum. Only these four types, up to sign and permutation, vanish on MORE than nine of all 35 triples:

type | #zero triples
---|---
(−1,0,0,0,0,0,1) | 15
(−1,−1,0,0,0,1,1) | 13
(−2,−2,0,1,1,1,1) | 12
(−3,−2,1,1,1,1,1) | 10

All other types have at most nine zero triples, so the multiplicity cap gives at most 9 floor(t/3)≤3t zero reads, as required.

The transfer has exactly 3t zero reads from the 2-design. The balanced four-symbol type was just computed. For the type with two −2 labels U, one zero label z and four +1 labels, the only zero triples contain exactly one heavy label and two +1 labels. The total count is
6t−2t−2t+2m_(U∪{z})=2t+2m_(U∪{z})≤(8/3)t.
Indeed start with the incidence 6t at the two heavy labels, remove triples containing both heavy (twice) and the heavy+zero incidences, and add back the doubly removed triple containing both heavy and zero. Finally for (−3,−2,+1^5), the zero triples contain the −2 and two +1 labels, exactly 3t−t=2t. Changing sign does not change zero counts. These cover all cases, proving sufficiency.

## Replay of the only finite step
```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return Math.abs(a)}
let out=[],dirs=0;
function rec(x,start,sum){
 if(x.length===7){
  if(sum!==0||x.every(v=>!v)||x.reduce((a,b)=>gcd(a,Math.abs(b)),0)!==1)return;
  dirs++;
  let z=0;for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)z+=x[i]+x[j]+x[k]===0;
  if(z>9)out.push([x,z]);return;
 }
 for(let v=start;v<=6;v++){let rem=6-x.length;if(sum+v+rem*v>0)break;if(sum+v+rem*6<0)continue;rec([...x,v],v,sum+v)}
}
rec([], -6,0);
let expected=[
 [[-3,-2,1,1,1,1,1],10],
 [[-2,-2,0,1,1,1,1],12],
 [[-1,-1,-1,-1,-1,2,3],10],
 [[-1,-1,-1,-1,0,2,2],12],
 [[-1,-1,0,0,0,1,1],13],
 [[-1,0,0,0,0,0,1],15]
];
if(dirs!==1539||JSON.stringify(out)!==JSON.stringify(expected))throw Error([dirs,out]);
```

## Consequences
- t=1,2 impossible before inspecting a full bank; t=3,4,5 exact banks are exactly the SIMPLE 2-(7,3,t) designs. Every simple threefold or fourfold design works, including the previously found 120 and 30 examples respectively, without any weighted cofactor replay.
- For any t≥3 the exact 4/7 coefficient has a complete characterization: fractional design constraints + pointwise multiplicity cap. Thus balanced 2+2 directions are the only extra test needed beyond transfers; all remaining signed directions follow.
- In particular the 21:12 and 28:16 witnesses of the previous note are certified solely by their design and simplicity.

Archive relations: [Pasch pair-invisible trade](https://github.com/eliottcassidy2000/math/commit/493124e0d811fb1f3f6689883c3fd55ea8849029), [signed Hodge octad split](https://github.com/eliottcassidy2000/math/commit/12605ae97fc47ff1d7dac4500bb9c981d987e859), [Fano move quotient audit](https://github.com/eliottcassidy2000/math/blob/77f6dff43fa1ca0f4401768236e3bbf56cf33226/05-knowledge/results/fano_tournament_move_quotients_20261021/session23b-fano/check.py). Pair incidence on its own is not sufficient; the extra local four-direction test is exactly a multiplicity cap. This classifies equality banks, not every nonoptimal integer rounding residue.
