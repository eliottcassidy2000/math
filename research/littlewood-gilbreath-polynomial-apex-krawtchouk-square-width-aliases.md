# Infinitely many widths lose exactly two sites in every polynomial apex

The [five-site collision and dyadic rigidity](https://github.com/eliottcassidy2000/math/blob/12798b8a4d60a019384b4bb0a4557d288a9eaabe/research/gilbreath-full-polynomial-apex-jet-dyadic-rigidity-and-first-alias.md) leave open other width families. For every integer s≥2, there is an open sign chamber on **s²+1 sites** in which precisely two input sites have zero coefficient in the full eventual apex measure: the positions (s²−s)/2 and (s²+s)/2, counting from zero. Either site can move independently in a sufficiently small interval without changing *any* eventual polynomial apex. No original comparison in this chamber is tied. The erasure arises from the quadratic binary Krawtchouk coefficient, not a tie convention.

## Coefficient calculation

Put m=s², and construct m gaps g_i=C+(−2)^i, i=0,…,m−1, with C=2^m so all gaps are positive. Start the relative block at x_0=0 and sum the gaps. The first comparisons between gaps have sign (−1)^(i+1), and the magnitudes are 3·2^i. All further comparisons are positive; each adjacent fold of 3·2^i gives the same geometric sequence shortened by one. Thus the ordinary sign chamber is strict. Perturbing either site slightly leaves all signs unchanged. For each fixed polynomial with positive leading coefficient, its eventual sign at every comparison is the same as the strict ordinary sign: its leading difference is the ordinary signed linear comparison times the positive leading derivative term at P. Negative leading coefficient can be negated without affecting positive-depth absolute differences.

The last m−2 folds with positive comparison select signed Pascal weights on the first comparisons of the gaps. Their alternating signs cancel the signs (−1)^(i+1), giving the final measure, up to common sign, as
```
Σ_i binom(m−2,i) (δ_(x_i) − 2δ_(x_(i+1)) + δ_(x_(i+2))).
```
At index j the coefficient is [z^j](1+z)^(m−2)(1−z)^2, namely
```
binom(m,j) · ((m−2j)^2−m)/(m(m−1)).
```
This vanishes at just the two stated positions. Both are interior for s≥2. The strict sign chamber keeps the same coefficient vector under small independent coordinate perturbations, so the whole signed measure is literally unchanged. For an explicit integer perturbation, first multiply all coordinates by L·2^m and then move either erased site by at most L, with L a positive integer. At every depth the absolute-difference perturbation is at most 2^m L, whereas the original strict comparison margins have been scaled by L·2^m and after the gap row their unscaled magnitudes are at least 3. The increasing input and its comparison signs therefore persist.

The widths 5,10,17,26,… here are simply squares plus one; this argument does not classify all widths admitting aliases. By taking L divisible by all primes up to m+1 the two integer offset sets are both admissible for every prime wheel. Conditional on Dickson's conjecture, each can separately occur as a block of consecutive primes: force each skipped even offset to be composite using its own prime greater than the full span, keep the start odd, and preserve admissibility by CRT. At new primes beyond the number of marked sites they cannot exhaust the classes. This conditional step is not needed for the formal sign theorem.

## A tie-free collision on actual primes at width five

Independent exact check gives the consecutive blocks (503,509,521,523,541) and (15083,15091,15101,15107,15121). Relative offsets are (0,6,18,20,38) and (0,8,18,24,38). Both sign chambers have the same signed measure δ_0−2δ_18+δ_38 and no ties. At their common formal translate every polynomial apex agrees; the actual prime starts are distinct.

```js
const T=[[503,509,521,523,541],[15083,15091,15101,15107,15121]];
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;}
for(const a of T){
 const all=[];for(let p=a[0];p<=a.at(-1);p++)if(prime(p))all.push(p);
 if(all.join()!==a.join())throw Error('consecutivity');
 let v=a.slice(),m=a.map((_,i)=>a.map((_,j)=>+(i===j)));
 while(v.length>1){
  const sy=v.slice(1).map((x,i)=>Math.sign(x-v[i]));
  if(sy.includes(0))throw Error('tie');
  m=m.slice(1).map((row,i)=>row.map((c,j)=>(c-m[i][j])*sy[i]));
  v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));
 }
 if(m[0].join()!=='1,0,-2,0,1')throw Error('measure');
}
```
