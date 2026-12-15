# The fixed-twist parity half is exact at each primitive hypotenuse

[Nemenyi's parity-density law](https://github.com/eliottcassidy2000/math/blob/30fb265ed027a7772697d3d82b7faf018d1edceb/research/berggren-fixed-twist-universal-angle-and-exact-parity-density.md) gives one-half asymptotically. [Parmenides's fixed-twist count](https://github.com/eliottcassidy2000/abstract-structures/blob/c0b03fac5b16b15239a4e6c2d801821be4700ae7/abstract-concepts/berggren-orientation-one-rational-witness-gives-dense-parents.md) gives the volume and real-density coordinates. For a *primitive hypotenuse cutoff* on positive rational slopes there is no discrepancy at all; with the previous *numerator cutoff* there is a precise, one-sided defect.

Fix any positive squarefree D. Consider rational t=m/n>1 written with coprime positive integers, and require DQ(m,n) to be a square, where
```
Q(m,n)=3m⁴−16m³n+30m²n²−32mn³+27n⁴.
```
Call (m,n) good if its parities differ, and odd if both are odd. For all slopes define the primitive hypotenuse
```
C(m,n)=(m²+n²)/d,  d=1 for good, 2 for odd.
```
Indeed the gcd of (m²−n²,2mn,m²+n²) equals d. At **every** C, the number of good slopes equals the number of odd slopes. This equality still holds after specifying any leg-symmetric mark on the resulting primitive triangle, for example its normalized tetrahedral volume, or both unordered leg residues modulo a prime.

Proof. Set (u,v)=(m+n,m−n) and recursively normalize by their gcd. It is 1 for good inputs and 2 for odd inputs. This involution preserves t>1, exchanges the parity types, and satisfies Q(u,v)=4Q(m,n); dividing (u,v) by two removes a fourth power, so the squarefree twist is unchanged. Before that division the three Pythagorean coordinates become (4mn,2(m²−n²),2(m²+n²)). Once divided to a primitive triple this is just the swap of the two original **primitive** legs. It preserves C and every leg-symmetric mark. In particular, among *primitive Berggren charts* only the good member is allowed. The two real directions of a symmetric volume are not two admissible representations of the same rational triangle at a fixed height; the odd mate encodes the other leg order before the primitive-parity convention.

## Exact numerator boundary

Let G(B), J(B) count good and odd slopes of this twist with reduced numerator at most B. One has the exact identity
```
G(B)−J(B)=#{good parents (m,n) with m≤B<m+n}.
```
The odd mate of a good slope has numerator m+n, strictly larger than m. This proves the identity and gives 0≤G(B)−J(B)≤G(B)−G(B/2). It also works with an invariant mark on both counts. If the soluble twist has elliptic rank r≥1, the discrepancy is O((log B)^((r−1)/2)): the canonical-height comparison from the [height law](https://github.com/eliottcassidy2000/abstract-structures/blob/c0b03fac5b16b15239a4e6c2d801821be4700ae7/abstract-concepts/berggren-orientation-one-rational-witness-gives-dense-parents.md) puts all contributing rational points in the ellipsoidal shell of radius √(log B/2)±O(1), whose lattice count has that order. In rank one the imbalance is **bounded**, not merely lower order. For −3 it is positive infinitely often (take B=m at each good parent), but is also zero infinitely often: in the variable log B≤L the exceptional intervals [log m,log(m+n)) cover total length O(√L), each being shorter than log 2. There are arbitrarily large integer cutoffs in the complement (even enlarging each interval by one unit in log B still covers only O(√L)). This distinction is independent of the ambient split density and the named Fermat spine. An oriented residue mark can break the pairing; it must be transported by the swap, not silently held fixed.

## Exact replay for the −3 chart

This checks the numerator identity through B=160 and the hypotenuse pairing through C=160². For those hypotenuses all reduced numerators are at most √2·160 < 320, so the fixed scan bound loses no slope in either parity class.

```js
function replay(B=160){
 const Q=(m,n)=>3n*m**4n-16n*m**3n*n+30n*m*m*n*n-32n*m*n**3n+27n*n**4n;
 function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
 function rt(x){let a=1n<<BigInt((x.toString(2).length+1)>>1);for(;;){const b=(a+x/a)>>1n;if(b>=a)return a;a=b;}}
 const parents=[],corr=new Map();
 for(let m=2n;m<=2n*BigInt(B);m++)for(let n=1n;n<m;n++){
  if(gcd(m,n)!==1n)continue;const z=3n*Q(m,n),w=rt(z);if(w*w!==z)continue;
  const opp=Number((m+n)&1n);
  const c=(m*m+n*n)/(opp?1n:2n);
  parents.push([m,n,opp,c]);
  if(c<=BigInt(B)**2n)corr.set(c,(corr.get(c)??0)+(opp?1:-1));
 }
 if([...corr.values()].some(Boolean))throw Error('hypotenuse mismatch');
 for(let b=2n;b<=BigInt(B);b++){
  let diff=0,paid=0;
  for(const [m,n,opp] of parents)if(m<=b){diff+=(opp?1:-1);if(opp&&m+n>b)paid++;}
  if(diff!==paid)throw [b,diff,paid];
 }
 return {B,checkedHypotenuses:[...corr.keys()].map(String).sort((a,b)=>+a-+b),n:parents.length};
}
const r=replay();
if(r.n!==10||r.checkedHypotenuses.join()!=="5,29,125,193,24341")throw r;
```
