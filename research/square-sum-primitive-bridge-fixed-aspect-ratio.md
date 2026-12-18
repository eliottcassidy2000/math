# The primitive bridge count at a fixed aspect ratio

The [split-ideal average](https://github.com/eliottcassidy2000/math/blob/8305e60930952c16566f75d26e8a62befbd40de4/research/square-sum-primitive-bridge-ray-euler-product-average.md) treated G/H tending to infinity. There is a direct rational parametrization that treats **every fixed ratio** T=G/H>0, without assuming equidistribution of individual Pell phases.

Let N(H,T) count positive primitive (h,g) for the named 5→18 interface, with h≤H and g≤TH, so gcd(h,g)=1 and y²=23g²+12gh+h². Then
```
N(H,T) = [26 H/(21 ζ(2))] ∫_{√23}^6 min{1/(t²−23), T/[2(6−t)]} dt
         + O_T(√H log(2H)).
```

## The two height forms and their common divisor

The slope t=(y−h)/g lies strictly between √23 and 6 for h,g>0, by bounding y between h+√23 g and h+6g. Write it a/b in lowest terms with b>0. Substitution gives
```
g = 2b(6b−a)/D,      h = (a²−23b²)/D,
D = gcd(2b(6b−a), a²−23b²).
```
Conversely every such slope gives one primitive pair. The resulting y=h+ag/b is rational and its square is integral, so y is integral. Thus there is no extra unscreened denominator.

The exact divisor D is a product of two factors: 2 occurs just when a,b are both odd, and 13 occurs just when a≡6b mod 13. Indeed b is coprime to the second height form, and reducing it modulo 6b−a gives 13b². If 13² divides 6b−a then the second form has exact 13-valuation 1, ruling out a second 13 factor in the gcd. If the 2-condition holds, 6b−a is odd; otherwise the second form is odd. This proves the claimed primitive compiler.

## Count the slopes before collecting their heights

For a fixed divisor D the positive planar region in coordinates (a,b) has area
```
(DH/2) ∫_{√23}^6 min{1/(t²−23), T/[2(6−t)]} dt.
```
Use a=tb, with Jacobian b. For fixed T it is a bounded region of diameter O_T(√H), and its finitely many piecewise smooth boundary arcs have total length O_T(√H). Count primitive points in each residue class mod 26 by Möbius inversion: classes that are primitive at 2 and 13 only use squarefree Möbius indices coprime to 26. Counting the resulting rescaled lattice by area plus a boundary error gives a total error O_T(√H log(2H)); the tail of the area series is O_T(√H). In particular each allowed residue pair is equally weighted before its scale factor D is applied.

Among the three primitive residue pairs mod 2, one contributes D-factor 2 and two contribute one, giving mean 4/3. Among the 168 primitive residue pairs mod 13, twelve contribute 13 and 156 contribute one, giving mean 13/7. CRT multiplies them to 52/21. The unrestricted primitive density is 1/ζ(2), and the area has the factor 1/2, yielding the formula.

The integrand switches at the unique t satisfying T(t²−23)=2(6−t). In particular its integral is (log T)/(2√23)+O(1) as T grows: the switching point lies Θ(1/T) above √23, and the singularity of 1/(t²−23) there has coefficient 1/(2√23). This recovers the leading constant from the Pell/Euler count. For fixed aspect ratio it retains the entire transition, not only that leading logarithm. The key 13 here is the exact height-form gcd from 18−5, not a decorative match.
