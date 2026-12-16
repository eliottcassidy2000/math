# Exact guards for switching between marked Collatz templates

The [single-word seam coordinate](https://github.com/eliottcassidy2000/math/blob/f9091a44d83505bd3d821951c1844a04602b3194/research/collatz-marked-macro-edge-147-109-mirror.md) extends to arbitrary specified template switches without choosing new lifts. There is also a useful height-bounded cycle-elimination rule that does not require finding a potential for all integers.

Let template i have (M_i,d_i,b_i) with M_i=2^k, d_i=3^s and signed affine map (d_i n+εb_i)/M_i. For itinerary w, compose in order to get (M,d,b), multiplying M and d and updating b←d_i b+M_old b_i. The itinerary is legal for the original marked integer iff M divides d n+εb, by the unique parity cylinder at that length. Its drop is determined by the sign of Q=(M−d)n−εb. Intermediate outputs are bounded if each prefix map lies in the announced height interval; since each prefix is increasing in n, every such restriction is a single interval on the same n. Thus the exact chart for a bounded itinerary is *one dyadic residue intersected with one real interval*, plus the chosen strict drop side. A next template never allows rebasing the seed.

## A height-bounded SCC certificate

Fix a positive cap X and specify a deterministic macro partition (for example a prefix-free finite template bank), leaving unassigned entries as exits. For a proposed closed macro itinerary its only possible marked seed is
```
n = εb/(M−d).
```
There is no ambiguity in the rational candidate: M≠d for any nonempty word since powers of two and three cannot coincide here. Test positivity, integrality, the cap and all prefix height constraints. If the candidate is a positive integer, integrality of the final numerator already verifies the entire parity itinerary, including each switch. This can eliminate proposed cycles without enumerating all seeds of the height cap. To turn it into a proof for an SCC one still needs an exhaustive finite set of cycle itineraries, or a separate argument that every surviving trajectory must be periodic within that bounded model.

An easy local application: if the itinerary has exactly four odd occurrences and starts odd, no positive cycle other than the standard 1↔2 shortcut cycle is possible. Here d=81. The exponent k is at least 7 for a positive fixed point (b>0). The product of four odd-to-odd ratios gives 2^k=(3+1/x₁)···(3+1/x₄)≤4⁴. Thus k≤8, outright. Enumerate k=7,8 and i₂,i₃,i₄ (strictly increasing). The only integral candidate is x=1 with k=8 and positions 0,2,4,6. This is a marked cycle obstruction, not a proof of descent for an unbounded orbit or for cycles with more odd occurrences.

```js
let out=[];
for(let k=7;k<=8;k++)for(let i=1;i<k;i++)for(let j=i+1;j<k;j++)for(let l=j+1;l<k;l++){
 const b=27+9*2**i+3*2**j+2**l,d=2**k-81;
 if(b%d===0)out.push([k,i,j,l,b/d]);
}
if(JSON.stringify(out)!=="[[8,2,4,6,1]]")throw Error(JSON.stringify(out));
```
