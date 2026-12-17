# Near the 5/4 opening-gate span, almost every pair follows one cycle

The [mod-3 tax](https://github.com/eliottcassidy2000/math/blob/284a7c303778ea0b1db7eef89de74feb7ffd3f81/research/gilbreath-prime-opening-gate-mod-three-span-premium.md) gives sharp leading constant 5/4 for the alternating opening gate. The [all-wheel construction](https://github.com/eliottcassidy2000/math/blob/82557bb45f6c483fb0c631f821e0e75718240496/research/gilbreath-dyadic-opening-gate-fully-admissible-sharp-span.md) shows larger primes cannot improve that coefficient. But equality at leading order still forces a rigid shape. The same eight-state certificate gives a stability estimate for every near-optimal tape.

Let N gaps of an increasing block of primes above 3, or N gaps of a tape of odd integers avoiding 3, have strictly alternating changes of strictly increasing magnitude. Pair the first 2q gaps where q=floor(N/2). In each pair write low and high **half-gaps** L_j,H_j. The low track strictly decreases, the high track strictly increases, and all lows are below all highs. Put a_j=L_j−L_(j+1)−1, b_j=H_(j+1)−H_j−1, and w_j=q−1−j (0≤j≤q−2). For the inherited orientation-specific potential φ on the mod-3 states, define
```
δ_j=a_j+b_j−1−(φ_(j+1)−φ_j) ≥0.
```
Both a_j and δ_j are integers. A physical increment exceeding its least residue by a multiple of 3 is still charged in δ_j.

**Asymmetric slack identity.** Every missing half-gap in a low-track step j comes before q high gaps and j+1 larger low gaps. Every missing half-gap in a high-track step j comes before w_j high gaps. These missing integers are distinct across steps and tracks. An unpaired final gap is an extreme, so cannot remove any counted skip. Consequently the full span S satisfies
```
S ≥ N(N+1) + 2Σ_j [(q+j+1)a_j+w_j b_j]
  ≥ N(N+1) + (q−1)(q−2)
      + 2Σ_j [2(j+1)a_j+w_j δ_j].
```
For the second inequality use q+j+1=w_j+2(j+1), insert the potential, and telescope the weighted differences. The potential contribution is −(q−1)φ_0+Σ_(j=1)^(q−1)φ_j, at least −(q−1) since φ∈{−1,0}.

**Stability.** If S≤(5/4)N²+C N for fixed C, then at most O_C(sqrt(N)) transitions can have a_j>0 or δ_j>0: inside the strip j+1,w_j≥D, each defect costs ≥D, and at most 2D transitions are outside. Taking D of order sqrt(N) gives the claim. In any fixed middle fraction of the tape the defect count is O_C(1) (constant also depending on the fraction).

**Cycle, not just mean cost.** Keep edges with a=δ=0, in each orientation. The low-first graph has exactly one directed cycle, the three states (1,2,0)→(2,1,2)→(2,0,1)→(1,2,0); the high-first graph likewise has (1,0,2)→(2,2,1)→(2,1,0)→(1,0,2). Each cycle edge has b=1. All other edges are transient, and any path can use only a bounded number of transient edges between successive defects. Hence at all but O_C(sqrt(N)) pair transitions the residue path follows its three-cycle, and the physical increments are exactly L_j−L_(j+1)=1 and H_(j+1)−H_j=2. In the bulk there are only O_C(1) exceptions. On each uninterrupted run, both pair-boundary and midpoint sites therefore lie on their respective quadratic progressions, up to choices of origins. In particular a hypothetical actual consecutive-prime tape within linear excess cannot realize a completely different bulk pattern, even though the wheel cannot rule out the known quadratic profiles.

Three atlas moves: [fold-pattern potentials](https://github.com/eliottcassidy2000/math/blob/dcf205b741623e4522b7c52196efda53bcca162b/research/gauss-gilbreath-half-guard-sharp-pattern-count-envelope.md) turn a telescoping allowance into paid local defects; [rigid progressions from phase potentials](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/constant-phase-potential-for-branching-prime-tapes.md) call for inspecting the recurrent graph, not assuming fixed mean forces a fixed cycle; [Erdős omitted-one stability](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-odd-omission-matching-stability.md) motivates keeping the nonnegative excess instead of dropping it after the lower bound. This is an opening-gate rigidity theorem, not a prime-tuple existence result or a leading-wall proof.

## Exact state replay

```js
const M=x=>(x%3+3)%3;
for(const high of [false,true]){
 const S=[];
 for(let p=1;p<3;p++)for(let l=0;l<3;l++)for(let h=0;h<3;h++)
  if(M(p+2*(high?h:l))&&M(p+2*(l+h)))S.push([p,l,h]);
 const P=high?[-1,-1,0,0,0,0,-1,-1]:[0,-1,0,-1,-1,0,-1,0],E=[];
 for(let i=0;i<8;i++)for(let j=0;j<8;j++){
   const [p,l,h]=S[i],[q,L,H]=S[j];if(q!==M(p+2*(l+h)))continue;
   const a=M(l-1-L),b=M(H-h-1),z=a+b-1-P[j]+P[i];
   if(z<0)throw "bad potential";
   if(a===0&&z===0)E.push([i,j,b]);
 }
 const expected=high?[[0,3,2],[1,7,1],[2,0,0],[4,7,0],[5,3,1],[6,1,1],[7,6,1]]
                    :[[0,3,0],[2,7,1],[5,2,1],[6,0,2],[6,1,1],[7,4,0],[7,5,1]];
 if(JSON.stringify(E)!==JSON.stringify(expected))throw "bad critical graph";
}
```
