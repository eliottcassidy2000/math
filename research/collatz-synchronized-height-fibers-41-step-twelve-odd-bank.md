# Synchronized Collatz fibers contain at least 5,603 branches per 41 steps

The [six-step binary merge](https://github.com/eliottcassidy2000/math/blob/58a56cad690bccbe873ea451a502a0043ba078ee/research/collatz-six-step-binary-merge-forces-normalized-height-fibers.md) gives two preimages with a common time and odd count. A larger exact residue bank gives **at least 5,603** per block, uniformly over targets prime to 3 and large enough, on either signed rail. Consequently each such target has at least 5,603^ℓ distinct marked ancestors at the same time 41ℓ and odd count 12ℓ. Their integer heights are at most C_y (2^41/3^12)^ℓ, giving a lower power exponent **0.5665026777…** for these synchronized fibers. There is no claim that this exponent is optimal. Unlike an unrestricted inverse tree count, this fixes both clocks exactly.

## The common coefficient bank

Let w be a chronological parity word of length m containing h odd steps. On its cylinder,
    2^m T_\epsilon^m(x)=3^h x+\epsilon C(w), \quad \epsilon=\pm1.

The offset starts at zero and at step j an odd branch replaces it by 3C+2^j; an even step leaves it unchanged. This is the same signed reconstruction as the [grounded suffix-join chart](https://github.com/eliottcassidy2000/math/blob/3db6e90ac4a3f326306c5349f7b0cf2535cea2c4/research/heraclitus_collatz_grounded_suffix_joins_both_signed_rails.md).

Keep C modulo 3^(h+1). Put D=3^h and u=ε 2^m y modulo 3D. The formal predecessor x=(2^m y−εC)/D is integral and prime to 3 precisely when C is u+D or u+2D modulo 3D. These are two slots, not an independent integrality test followed by a guessed unit frequency. Counting the slots for m=41 and h=12 gives minimum **5,603** and maximum **27,113** across all unit u modulo 3^13. Because multiplication by ε 2^m permutes unit residues, the min and max are identical on both signed rails, although the counts at an individual y can differ.

The replay below updates the count arrays by step and odd count and checks exact arithmetic. As a check it recovers the two six-step slots for every target. At y=512 it gives **22,459** predecessors on the plus rail and **13,553** on the minus rail.

## Positivity, iteration, and the marked point 8

The affine inverse has x=R(y−ε C/2^m), R=2^m/3^h. Always 0≤C/2^m≤(3/2)^h−1, by putting all h odd steps at the latest positions in the geometric sum for C. For this bank R>2 and (3/2)^12−1<129, so at y≥512 every inverse candidate is positive and larger than y, on either rail. The congruence modulo 2^m selects exactly the original parity cylinder: its offset and odd count are those of a word realized on one residue, and solving 3^h x+εC≡0 mod 2^m forces that residue. Both signed maps preserve positivity, so the reconstructed path is actual at every step.

Repeat the bank at every new source. Distinct concatenated words give distinct initial integers, because the full word labels one dyadic residue and every integer has one word. Along ℓ layers the upper recurrence x≤R(y+129) bounds the largest source by C_y R^ℓ. All have exactly 12ℓ odd steps in 41ℓ shortcuts into y, hence the same normalized height at that time. If y belongs to an escaping component, the [summable carry limit](https://github.com/eliottcassidy2000/math/blob/51524f8ea0270abe5efa5d4dc8b1f3825692c347/research/collatz-signed-rails-summable-carry-and-crossing-asymmetry.md) assigns them all the identical eventual normalized height as well: the common limit from y is multiplied by R^ℓ. This shows a quantitative loss of branch information in a scalar height coordinate.

At the point 8 marked by the actual {31,32} histories, prepend the bank at y=512 and then take six halvings. None of the resulting ancestors can hit 8 earlier, since after a first hit at 8 neither positive signed orbit ever reaches 512 again. All are certified convergent and all reach 8 for the first time at exactly 41ℓ+6 shortcuts with exactly 12ℓ odd inputs. These are new lifts into the same marked point, not a modification of the original trajectories of 31 and 32, or of the separate (32,32) square-join pair. The growing fibers do not prove descent for arbitrary integers.

## Exact replay

```js
function bank(m,h){
 const D=3**h,Q=3*D,A=Array.from({length:h+1},()=>new Uint32Array(Q)); A[0][0]=1;let p=1;
 for(let step=0;step<m;step++){
  for(let j=Math.min(h,step+1);j>0;j--){
   let a=A[j],b=A[j-1];for(let x=0;x<Q;x++)if(b[x]){
    const y=(3*x+p)%Q,v=a[y]+b[x];if(v>4294967295)throw Error('overflow');a[y]=v;
   }
  } p=2*p%Q;
 }
 const F=A[h];let mn=Infinity,mx=0,arg=-1;
 for(let u=0;u<Q;u++)if(u%3){let c=F[(u+D)%Q]+F[(u+2*D)%Q];if(c<mn){mn=c;arg=u;}mx=Math.max(mx,c);}
 const val=(y,sign)=>{let u=(sign*p*y%Q+Q)%Q;return F[(u+D)%Q]+F[(u+2*D)%Q];};
 return {mn,mx,arg,p,plus512:val(512,1),minus512:val(512,-1)};
}
const small=bank(6,1);if(small.mn!==2||small.mx!==2)throw Error('binary bank');
const big=bank(41,12);
if(big.mn!==5603||big.mx!==27113||big.arg!==577574)throw Error(JSON.stringify(big));
if(5603n**100n*3n**(12n*56n)<=2n**(41n*56n))throw Error('growth exponent < 0.56');

if(big.plus512!==22459||big.minus512!==13553)throw Error(JSON.stringify(big));
```
