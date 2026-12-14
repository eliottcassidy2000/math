# Bias the adjacent sign ratios: a 3/8 physical square tester at every odd prime power

**Theorem.** At every depth r≥2 and odd prime power p^a, two independent genuine chamber probes from the sampler below reject a nonuniversal squared apex with probability at least **3/8**, never reject a universal square, and require no dependence on input residues. The bound is sharp **for this sampler** at r≥3. It improves the [fair two-layer bound 15/128](https://github.com/eliottcassidy2000/abstract-structures/blob/f3097d6b342c76f614e48ce0b72beb62336cf0ba/abstract-concepts/gilbreath-two-sign-layer-random-test-all-odd-primes.md). It is not an optimum over all probe laws; even at low depth they may do better. It concerns symbolic probe choices, not a probability law for actual prime chambers.

## The only bias is in the adjacent ratios

Use the same deterministic unsigned prefix of the backwards coefficient walk: before advancing any row leading into length r−1, choose its signs in order so each neighboring pair differs modulo p. Since p is odd, at least one choice of the next sign works, and the new endpoints are always units. This gives a pre-sign row b of length r−1 with all coordinates units. Choosing its sign ratios independently determines the first randomized layer, up to an irrelevant common sign. For each adjacent ratio designate one sign choice which makes its difference a unit, and select that choice with probability **3/4**, the other with probability 1/4. If both choices give units, either can be designated. At the length-r row choose all final coordinate signs independently and fairly. The comparison signs produce genuine chambers by the [backwards physical synthesis](https://github.com/eliottcassidy2000/math/blob/9545ec3ca89cc53037f5ad999dc30e658003a234/research/gilbreath_mod_three_exact_physical_chamber_read_budget_20261214.md), not by assuming that a real prime input can change its order.

Every inner coefficient is a unit with probability either 3/4 or 1, independently across the inner positions; endpoints are always units. For a particular inner coefficient, its square takes two different residue values with probabilities 3/4 and 1/4, since (b+c)^2−(b−c)^2=4bc for its two neighboring units b,c. The absolute unsigned coefficients may depend on the prime through the deterministic prefix; the ratio bias does not.

## A small square-concentration lemma

For every translated target pair of residues in F_p, a sum of k independent fair signed nonzero coefficients hits that pair with probability at most 3/4 when k≥2, and at most **11/16** when k≥4. Conditioning the extra coefficients reduces to k=2 or k=4. If two of the retained coefficients differ up to sign, their four signed sums are distinct and the bound is at most 1/2 even after conditioning the others. Otherwise all retained coefficients are equal up to sign. For two coefficients the masses are 1/4,1/2,1/4. For four coefficients, the five binomial masses have numerators 1,4,6,4,1; for p≥5 the five sites are distinct, and p=3 gives masses 5,6,5 out of 16 after merging. The lemma allows a shift in the target and so applies after fixing other final signs. When exactly two nonzero terms are present and there is *no* shift, the square mass is at most 1/2, because (b+c)^2 and (b−c)^2 differ.

## All bad inputs have square atoms of mass at most 3/4

Remove the common p-adic valuation of the input and decrease a by twice that valuation. If no precision is left, every square is zero. At effective precision, a primitive input on a single endpoint is universal; the cases below show any other primitive input is nonuniversal.

* **Exactly one input unit, interior.** Modulo p the other terms vanish, and the single-coefficient two-square distribution gives atom bound 3/4.
* **Exactly one input unit, endpoint.** Normalize the endpoint coefficient to 1 after sampling, which leaves the squared read unchanged. If an off-endpoint digit is nonzero, at its first surviving p-adic level the square correction is a nonzero scalar times a linear read of the off-endpoint digits modulo p. Pick one marked unit of this digit vector. Its coefficient is a unit with probability at least 3/4, and flipping its independent final sign gives two distinct values on that event. The resulting atom bound is 5/8. If no off-endpoint digits survive the precision, the input really is on one endpoint.
* **Exactly two input units.** With probability at least (3/4)^2 both coefficients are units. There are then exactly two active terms modulo p and the no-shift bound is 1/2. The unconditional bound is 23/32.
* **Exactly three input units.** For 0,1,2,3 active terms modulo p use atom bounds 1,1,1/2,3/4. If 3,2,1,0 of the three coefficients are always units, respectively, the resulting bounds are 3/4, 11/16, 43/64, 175/256. This explicitly handles the nonmonotone step from two to three.
* **At least four input units.** Mark four such sites. Condition on all final signs outside them, but first count their active coefficients using the independent ratios. On at least two active sites use the translated target-pair bound 3/4; on four use 11/16. The two events are increasing in the independent success probabilities, so the resulting atom bound is no greater than
```
  1 − (1/4) P(Bin(4,3/4)≥2) − (1/16) P(Bin(4,3/4)=4)
     = 3043/4096 < 3/4.
```
Here the argument conditions on the penultimate layer before using the final signs, so conditioning on the number of active coefficients does not bias the remaining signs.

A probability vector with largest atom at most 3/4 has collision probability at most (3/4)^2+(1/4)^2=5/8. Two independent reads therefore reject with probability at least 3/8. For a primitive input supported only on one interior increment the two square values are distinct and have exactly the two ratio weights, even at higher precision since they are already distinct modulo p. Thus the worst case is attained for this sampler at every depth r≥3. A replay over 37,094 primitive vectors at selected odd prime powers checked the atom-to-collision guarantee and found the exact worst case 3/8 in each panel.

As with the [physical one-seam mod-three law](https://github.com/eliottcassidy2000/math/blob/cdfb56a626d18b7a386ab88f3ea0a72192f4e528/research/gilbreath_depth_three_local_physical_square_probe_walk_20261214.md), the randomization is over deliberately selected probe reads. A residue-preserving lift need not be prime; two primes can also require incompatible signs at different moduli. No prime-gap cap, uniform run estimate, or integer wall bound follows.

### Exact replay

```js
function replay(){
const mod=(x,p)=>(x%p+p)%p;
const dif=a=>[a[0],...a.slice(1).map((x,i)=>x-a[i]),-a.at(-1)];
function bank(p,r){
 let b=[1];while(b.length<r-1){const a=[b[0]];for(let i=1;i<b.length;i++)a.push(mod(b[i]-a[i-1],p)?b[i]:-b[i]);b=dif(a);}
 let out=[],den=0;
 for(let mask=0;mask<(1<<(r-2));mask++){
  let signs=[1],w=1;for(let i=0;i<r-2;i++){const good=mod(b[i+1]-b[i],p)?1:-1, choice=(mask>>i)&1;signs.push(signs[i]*good*(choice?-1:1));w*=choice?1:3;}
  const a=dif(b.map((x,i)=>x*signs[i]));for(let m=0;m<(1<<r);m++){out.push([a.map((x,i)=>x*((m>>i)&1?-1:1)),w]);den+=w;}
 }return {out,den};
}
const pairs=[[3,6],[5,5],[7,4],[11,4],[9,3],[25,3]], results=[];
for(const [m,r] of pairs){
 const p=[3,5,7,11].find(x=>m%x===0),{out,den}=bank(p,r);let min=1, tested=0;
 for(let i=0;i<m**r;i++){
  const a=Array.from({length:r},(_,j)=>Math.floor(i/m**j)%m);
  if(a.every(x=>x%p===0))continue;
  let h=Array(m).fill(0);for(const [b,w] of out)h[mod(b.reduce((x,t,j)=>x+t*a[j],0)**2,m)]+=w;
  const yes=a.filter(x=>x!==0).length===1&&(a[0]!==0||a[r-1]!==0);
  const bad=h.every(x=>x===0||x===den)===false;
  if(bad===yes)throw Error("wrong classification");
  if(bad){const q=1-h.reduce((acc,v)=>acc+v*v,0)/den**2;min=Math.min(q,min);if(q<.375)throw Error("under floor");}tested++;
 }
 results.push({m,r,tested,min});
}
return results;

}
if (replay().some(x=>x.min!==3/8)) throw Error("wrong collision floor");
```
