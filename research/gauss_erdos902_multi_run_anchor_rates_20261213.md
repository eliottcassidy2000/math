# Erdős #902: the exact rare-event cost of separated runs

This extends [the prime circulant threshold](https://github.com/eliottcassidy2000/math/commit/c05ccff2837d570ab564efd4a8cc0f7d336c4dc6) and [Euler's single-progression case](https://github.com/eliottcassidy2000/math/commit/bbf4222ed403446d5ab0c6970189597836567c9a). Orient each antipodal difference pair in Z/p independently, as in the threshold note.

**Anchoring lemma.** Let A have k elements and exactly r runs along some nonzero cyclic step d, where p is prime. Set J=ceil(6 log₂ k). Suppose each run has length at least J, and every nonzero shift t *not* among ±d, ..., ±Jd has overlap |A ∩ (A+t)| ≤ k−J. In the regime p = Θ(k²2ᵏ), uniformly over such sets,
```
P(A has no common dominator) = exp[-(1−2^(−r)) p/2^k + o(1)].
```
For each fixed r these hypotheses are nonvacuous at every sufficiently large k. In particular one, two and three well-separated runs have respective coefficients 1/2, 3/4 and 7/8, even though all three families contain nearly periodic templates.

## Proof

Let E_x be the event that x beats A and F_x = E_x ∩ not E_(x−d). The absence of an F_x is exactly the absence of an E_x: cyclically, a nonempty set of successful positions has an onset unless every position succeeds, which is impossible because x in A can never succeed. Thus no approximation is made by passing to onsets.

For all but O(k²) choices of x, the signs on the differences from x to the enlarged set A ∪ (A+d) correspond to distinct antipodal indices and none is zero. Indeed each zero or antipodal coincidence fixes x or twice x. At such positions P(F_x)=2^(−k)(1−2^(−r)), since the predecessor observes the same k signs plus r new ones after conditioning on E_x. The exceptional positions have probability at most 2^(−k), or zero if E_x is impossible. Write u=2^(−k) and μ=p u. The mean sum of the anchors is (1−2^(−r))μ+o(1).

The full shared-index graph of anchor events has degree at most 2(k+r)². For a forbidden short separation jd, 1≤j≤J, the simultaneous occurrence of E_x and E_(x+jd) forces E_(x+(j−1)d): in index coordinates A−(j−1)d lies in A ∪ (A−jd), since each step interval in A has length at least j. This contradicts the latter anchor. For any other nonzero shift t, joint anchor probability is bounded above by joint E probability, at most u²2^|A∩(A+t)|. For t with no direct overlap this is at most u², including dependency edges created by the additional predecessor signs. Thus Delta sums to O(p k² u 2^(−J))=o(1), and the sum of neighboring marginals is O(k²u)=o(1). Suen gives the upper absence probability exp(−sum P(F_x)+o(1)).

For the lower bound use the asymmetric local lemma, with D=2(k+r)² and event parameters z_x=P(F_x)(1+4Du), deleting zero marginal events. The product condition follows from 1−sum z_y≥1−2Du over neighbors. The product lower bound is exp(−sum P(F_x)+o(1)), since p D u²=o(1). This completes the proof.

## Examples for each r

Fix r and take disjoint ordinary intervals along d=1, with lengths floor(k/r) or ceil(k/r) and starts 3k·3^i, 0≤i<r. For p>12k·3^r there is no interfering wrap. All ordered nonzero differences of starts are distinct (factor their difference by the largest possible power of 3), and distinct differences and zero are spaced by ≥3k modulo p. A shift can align at most one pair of *different* intervals or it can align only original intervals with themselves. In the first case the overlap is at most ceil(k/r)≤k−J for fixed r≥2 and large k. In the second, any shift of cyclic distance >J loses at least J points, because each interval has length ≥J. This verifies the lemma (and r=1 needs only the second case).

The lemma classifies one regime of exceptional sets, not all sets with small translation defect. It does not improve the unrestricted Erdős #902 bound. The replay checks 3,328 tapes and all onset identities on them; it provides finite checks of the proof mechanism, not an asymptotic proof.

```js
function assert(ok, label){if(!ok)throw Error(label)}
const mod=(x,p)=>((x%p)+p)%p;
let masks=0, charts=0, nested=0;
for(const [p,A,d,J,r] of [[17,[0,1,2,7,8,9],1,2,2],[19,[0,1,2,9,10,11],1,2,2],[19,[0,1,2,3],1,3,1],[23,[0,1,2,7,8,9,14,15,16],1,2,3]]){
  const pairs=(p-1)/2, M=1<<pairs, freq=Array(p).fill(0);
  const pos=A.map(a=>mod(a+d,p)), U=new Set(A.concat(pos));
  assert(U.size===A.length+r,"one predecessor adds r");
  for(let j=1;j<=J;j++){
    const V=new Set(A.concat(A.map(a=>mod(a-j*d,p))));
    assert(A.every(a=>V.has(mod(a-(j-1)*d,p))),"nested shifted mask");nested++
  }
  const ordinary=Array.from({length:p},(_,x)=>x).filter(x=>{
    const b=[...U].map(a=>mod(x-a,p));return b.every(t=>t!==0&&!b.includes(p-t))
  });
  for(let t=0;t<M;t++){
    const bit=d=>d<=pairs?!!(t>>>(d-1)&1):!(t>>>(p-d-1)&1);
    const E=Array.from({length:p},(_,x)=>A.every(a=>x!==a&&bit(mod(x-a,p))));
    const F=E.map((y,x)=>y&&!E[mod(x-d,p)]);
    assert(F.some(Boolean)===E.some(Boolean),"absence equivalence");
    for(let x=0;x<p;x++)if(F[x]){
      freq[x]++;
      for(let j=1;j<=J;j++)assert(!F[mod(x+j*d,p)],"near anchors incompatible");
    }
    masks++;
  }
  for(const x of ordinary){
    assert(freq[x]===(M/(1<<A.length))*(1-1/(1<<r)),"exact nondegenerate anchor probability");charts++;
  }
}
console.log({masks,charts,nested});
```
