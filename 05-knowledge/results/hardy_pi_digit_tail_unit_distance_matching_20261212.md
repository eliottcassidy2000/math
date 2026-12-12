# A two-digit decimal tail forces a unit-distance matching

The question is whether the fractional digits of π are eventually all in {6,7}. I do not have a proof that another digit occurs infinitely often. The point of this note is an exact geometric obstruction and two controls on tempting shortcuts. It builds on the [staircase archive's separation of unit-distance realization from abstract planarity](https://github.com/eliottcassidy2000/math/blob/972ce8577bbe6211e3cc44a23cd7c2d3607c67af/05-knowledge/results/hardy_staircase_boundary_parity_and_power_balance_20261212.md).

Let K be the compact base-ten digit set using only 6 and 7. For x,y,z in K, write x+z−2y as a signed digit sum with coefficients in {−2,−1,0,1,2}. If the first nonzero coefficient is at place k, the remainder has absolute value at most (2/9)10^(−k). In particular |x+z−2y| ≥ (7/9)10^(−k). If x+z=2y, all coefficients are zero, which for two digits forces x=y=z coordinatewise. Thus K contains no nontrivial three-term arithmetic progression. This also applies to known finite prefixes: a violation of the displayed bound forces the first k coordinate identities.

**Planar dictionary.** Take a nonempty compact K' inside [2/3,7/9]. For any 0<d<1, put identical horizontal copies of K' on the lines of heights 0 and sqrt(1−d²). There are no within-row unit edges. Across rows, a unit edge is exactly a horizontal displacement +d or −d. A vertex has degree two precisely when its x-coordinate and both neighbors occur as a three-term progression of spacing d. Hence *every one of these two-row unit-distance graphs is a matching plus isolated vertices* if and only if K' contains no nontrivial three-term progression. This is an actual Euclidean unit-distance transfer, not a plane chromatic-number bound. For K, taking d=10^(−k), the matching is exactly the possible flip of the kth digit: an earlier changed digit gives a strictly larger difference and later digits cannot change without changing the difference.

**A specific test for π.** If the decimal tail is all 6s and 7s after some index, its decimal orbit limit set Ω = intersection over M of closure({fractional part of 10^n π : n>=M}) lies in K. To refute that assumption, it would suffice to prove that Ω contains a nontrivial three-term progression. A literal exact progression among three distinct finite orbit points is not a feasible substitute: it would give (10^a+10^c−2·10^b)π integral, with a nonzero integer coefficient. One can instead seek arbitrarily late approximate progressions whose spacings stay bounded away from zero; compactness then gives a nontrivial progression in Ω (working inside the real interval [0,1], not taking midpoint identities modulo one). No such assertion is proved here. A bounded computation cannot resolve it.

Two controls:
1. Transcendence and even irrationality exponent 2 do not preclude a 6/7 tail. If t_n is the binary Thue–Morse sequence starting at n=0, the number 2/3+Σ t_n 10^(−n−1) has precisely such digits. Bugeaud's [base-b Thue–Morse theorem](https://www.numdam.org/articles/10.5802/aif.2666/) gives exponent 2, unchanged by rational affine transformations. The [Mahler-number result](https://doi.org/10.1093/imrn/rnv185) includes its transcendence. Thus this digit restriction needs arithmetic specific to π.
2. [Furstenberg's topological theorem](https://math.ucsd.edu/~asalehig/F_Disjointness.pdf) gives density for the independent-clock orbit {2^a5^b π mod 1}. It does not imply density or an arithmetic progression on the diagonal a=b. For any fixed width W, an eventual 6/7 tail would confine the late part of the strip |a−b|≤W to the finite union of K and its images under multiplication by 2^j or 5^j, 1≤j≤W. Each image is compact of measure zero by the 2^k cylinders of width O(10^(−k)). A finite union plus the finite early part cannot be dense. Hence the independent-clock theorem can be true entirely through points with unbounded distance from the decimal diagonal.

Finite exact replay (43,435 distinct endpoint comparisons):
```js
let checks=0;
for(let k=1;k<=8;k++){
 let a=[0];for(let i=0;i<k;i++)a=a.flatMap(x=>[10*x+6,10*x+7]);
 const s=new Set(a.map(x=>2*x));
 for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){
   if(s.has(a[i]+a[j]))throw Error('nontrivial arithmetic progression');
   checks++;
 }
}
console.log(checks);
```
