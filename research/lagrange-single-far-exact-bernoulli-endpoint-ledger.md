# One far point: exact endpoint formula despite linear component growth

For a fixed finite set B of integer speeds containing zero, put points {bt} on the circle at t in [0,1]. Fix 0<h<1/2. Say a phase needs repair when it has exactly one gap of length in (h,2h) and all other gaps are at most h. Other phases either already pass maxgap <= h or cannot pass after adding one point (ignore isolated ties; a gap of exactly 2h also has at most a singleton repair). This uses the literal geometric carrier of [Gauss transfer 2475](https://github.com/eliottcassidy2000/each-problem/commit/d1c2b1085199ebc895c4f8aa27d0aa6d6e8846ee), not a bound on its component count.

On a chamber [a,b] the repair interval lifts to [L(t),R(t)] with affine endpoints L(t)=lt+c, R(t)=rt+d, and width w(t). Let f exceed all base speeds (and any affine endpoint slopes), write P(x)=({x}²−{x})/2, and set
`D(v,e)=[P((f-v)b-e)-P((f-v)a-e)]/(f-v)`.
The exact repair mass is the integral of w plus D(r,d)−D(l,c). Indeed the interval indicator equals floor(ft−L)−floor(ft−R)=w+{ft−R}−{ft−L}, apart from endpoints of measure zero; P is continuous periodic and has derivative {x}−1/2 almost everywhere. No oscillatory interval needs individual enumeration. The error is bounded by (1/(f-r)+1/(f-l))/8 per active chamber. On rational chambers and integral f it is a finite sum of residue-periodic numerators over linear denominators, so it gives a residue-wise asymptotic of every order. For identically coincident speeds one first removes duplicates.

## Consecutive seven-point reference

For B={0,...,6}, h=1/7, the only active chambers, up to reflection t↔1−t, have these endpoints:
- (5/42,1/7): L=6/7, R=6t+1/7.
- (13/35,8/21): L=2t−1/7, R=4t−6/7.

These are the first two active intervals of Gauss's denominator-420 grid; sorting the seven midpoint positions gives gap endpoints (6t,1) and (4t−1,2t) respectively. At equality the base alone passes only on a finite phase set (equal gaps). The exact total *pass* mass is 13/3150 plus twice the sum of the two endpoint corrections. The limiting mass is twice (1/588+4/11025). For the complementary strict event maxgap>h, subtract from 1.

The coefficient of 1/f has period 105 and vanishes precisely at f≡3 mod 105. Its extremes are ±44/225 at f≡7 and 104 mod 105, respectively. Exact integer replay: set g(x)=j(j−210) with j the least nonnegative residue of x mod 210. The numerator for the coefficient over 44100 is
```
g(30*(f-6)-30)-g(25*(f-6)-30)
-g(30*f-180)+g(25*f-180)
+g(80*(f-4)+180)-g(78*(f-4)+180)
-g(80*(f-2)+30)+g(78*(f-2)+30).
```
Evaluate f=0,...,209; the maxima are 8624 at 7,112, minima −8624 at 104,209, and zeros at 3,108. The same 210-case replay checks period 105 of the numerator. Independent geometric clipping for f=7,...,700 agreed with the endpoint formula to absolute error <9e−16 (floating point; not the proof). Clip each j to [max(a,(j+c)/(f-l)), min(b,(j+d)/(f-r))] and sum positive lengths.

Archive context: [moderate-band dilation check](https://github.com/eliottcassidy2000/math/commit/2b3748c1f183f3598ea0ee0de5fd83b0c46c175e) warns that the fixed-core bound is not uniform under dilation; [dual habitation](https://github.com/eliottcassidy2000/math/commit/35709e9cd15868e49d970a727877aaacc6fe516a) suggests retaining literal geometry and a compressed read without confusing them; [finite degree cancellation](https://github.com/eliottcassidy2000/math/commit/c5307d7b8b54869caf34a73bc7d4f207d97169e4) suggests checking whether the leading signed read actually disappears on named classes. These are analogies, not imported lemmas. No unrestricted runner claim.