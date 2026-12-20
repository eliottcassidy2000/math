# The phase clock strengthens literal prime-gap mismatch bounds

The [block-endpoint obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/2f2af7cb645d9fd4b4efc81b55fcc70a7c9df511/abstract-concepts/mixed-triangle-prism-second-weight-and-prime-gap-blocks.md) tests repeated runs of a fixed literal gap word. The [internal-mark wheel refinement](https://github.com/eliottcassidy2000/math/blob/df59a6d2442d770785dd8433c52c7cfec0dfe33f/research/euclid-gilbreath-literal-repeat-wheel-runs.md) improves each run bound. One more piece of information matters if we price *individual* mismatches: a correction advances the phase of the repeated template. One generally cannot paste the longest admissible matching run to another copy of itself using a single correction.

## The finite phase reduction

Let the template have period g, with positive even entries, and choose an even squarefree wheel M. For each template phase j let R_j be the largest length of a matching run allowed on wheel units, starting at any unit residue. Assume all R_j are finite. In the comparison use a directed phase graph: for every 0≤ℓ≤R_j put an edge of length ℓ+1 from j to j+ℓ+1 mod g. An edge is a string of matched gaps followed by one mismatched gap. A final string may match without a mismatch and has length at most R at its starting phase.

For actual consecutive primes above all wheel primes this yields a necessary bound on the number of mismatches. It is also an *exact* model on wheel units with unrestricted positive even mismatch gaps. Any length ℓ≤R_j can be played from a unit residue realizing the longest string. At a mismatch the jump can land at any prescribed next unit residue: choose its positive even representative and, if this equals the intended gap, add M. Thus the next phase block may use its own optimal start. There is no implication that these wheel paths occur on consecutive primes. In particular, arbitrary jumps are used only to prove wheel-model sharpness, not in the necessary bound on actual gaps.

The maximum mean edge length of a phase cycle is the reciprocal of the asymptotic minimum mismatch rate in the model. For the upper length bound remove cycles from a phase walk to leave at most g−1 edges and the final matched string. Conversely repeat a maximizing cycle, realizing each edge by the preceding construction. This is a finite phase calculation separate from counting marked prime candidates.

## A sharp proof for the template 2,6,10

Take M=30030 and phases 0,1,2. The maximal runs are (6,6,7). The crude longest-run argument gives asymptotic mismatch rate only 1/8. Phase potentials v=(0,−1,−2) satisfy
```
2(ℓ+1) ≤ 15 + v(j+ℓ+1) − v(j)     for 0≤ℓ≤R_j.
```
This is a three-row finite check. The inequalities telescope; the remaining matching suffix contributes at most max_j(2R_j+v(j))=12. Thus for any N consecutive gaps among primes above 13, and any alignment, the number of individual mismatches is at least
```
max(0, ceil((2N−14)/15)).
```
The sharper aligned numerator is 2N−12+v(start). The rate 2/15, strictly larger than 1/8, is exactly sharp on this wheel. Phase 1 runs six matches then one mismatch to reach phase 2, and phase 2 runs seven matches then one mismatch to return to phase 1. The two durations are 7 and 8, both tight in the potential inequality. Two actual clean six-gap examples start at 385571 in phase 0 and 183283 in phase 1. No assertion is made that a cycle with only two mismatches per fifteen gaps is actually attainable.

The mechanism lifts the [integer marked decoder](https://github.com/eliottcassidy2000/math/blob/967f692c0aabfaab5e1620825c74d2c4869bf0ba/research/weil-gilbreath-cap-seven-14-mark-synchronized-gap-decoder.md)'s phase distinction into an error bound, uses the [Zeckendorf carry readout](https://github.com/eliottcassidy2000/math/commit/35f75aaf04890b51c85fe5006577b9fea3b184db) principle of retaining the next mark after a transition, and parallels the [named-pair prism](https://github.com/eliottcassidy2000/abstract-structures/blob/2f2af7cb645d9fd4b4efc81b55fcc70a7c9df511/abstract-concepts/mixed-triangle-prism-second-weight-and-prime-gap-blocks.md) distinction between a marginal count and its alignment. This is a genuine bound on a fixed integer-template comparison for actual primes, not on half-gap parity, all odd-prime divisibility runs, or the Gilbreath wall.

## Replay

```js
const primes=[2,3,5,7,11,13], M=30030, G=[2,6,10], v=[0,-1,-2];
const ok=x=>primes.every(p=>x%p!==0);
const chk=(z,s)=>{if(!z)throw Error(s)};
const R=G.map((_,j)=>{
 let best=0;
 for(let a=1;a<M;a++)if(ok(a)){
  let x=a,l=0;
  while(l<=7 && ok(x+G[(j+l)%3])){x+=G[(j+l)%3];l++;}
  best=Math.max(best,l);
 }
 return best;
});
chk(R.join()==="6,6,7","wheel capacity");
for(let j=0;j<3;j++)for(let l=0;l<=R[j];l++)
 chk(2*(l+1)<=15+v[(j+l+1)%3]-v[j],"phase potential");
chk(14===15+v[2]-v[1]&&16===15+v[1]-v[2],"tight cycle");
const prime=n=>{if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;};
for(const [a,j] of [[385571,0],[183283,1]]){
 let x=a;chk(prime(x),"start");
 for(let k=0;k<6;k++){
  const g=G[(j+k)%3];
  for(let h=1;h<g;h++)chk(!prime(x+h),"adjacency");
  x+=g;chk(prime(x),"prime mark");
 }
}
```
