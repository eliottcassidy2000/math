# Two-digit Armstrong numbers as a marked Gaussian seam

Starting point: [Dik Winter’s Armstrong-number table](https://mail.deimel.org/rec_math/dik2.htm) and the archive's [radix-carry and tournament dictionary](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/05-knowledge/results/radix_carry_moments_and_tournament_orbit_dictionary_20261205/README.md). The full Armstrong count in radix b is *not* the two-digit count. The two-digit sector has an exact prime test and a factor-recovery witness.

## Complete two-digit law and factor read

Write the digits as (a,c), with 1≤a<b and 0≤c<b. Then ab+c=a²+c² iff
    a(b−a)=c(c−1)
    (2a−b)²+(2c−1)²=b²+1.
The Gaussian reflection x→−x is precisely Winter's involution a→b−a. It has no fixed point on the permitted solutions: if x=0, b²+1 would be square. Put Q=(b²+1) when b is even and Q=(b²+1)/2 when b is odd. Every prime of Q is 1 mod 4; for odd b we removed exactly one factor of 2. Thus r₂(b²+1)=4τ(Q) by the sum-of-two-squares formula.

For even b, take x even and y=2c−1 positive odd. Coordinate-swap and y reflection leave one quarter of the signed ordered representations. The two y=1 representations give banned a=0,b, and everything else gives legal digits. The number is τ(Q)−2. For odd b both coordinates are odd; y>0 keeps half, and y=1 again removes two. The number is 2τ(Q)−2. The mandatory odd-base pair has x=±1,y=b and yields (b²+1)/2 and (b+1)²/2 as its represented integers. *After deleting that pair* the count is 2(τ(Q)−2). Hence absence of an optional two-digit point is equivalent to primality of Q in **both** parities.

Moreover an optional solution gives an explicit proper factor of Q. If gcd(y,Q)>1 it is already proper. Otherwise x/y modulo Q is a square root of −1. At each odd prime power of Q it equals one of the two roots ±b. The two gcds gcd(Q,x−by) and gcd(Q,x+by) give the corresponding coprime factors. Neither is Q: for an optional solution |x±by|<b²+1 and x±by≠0. For odd b these expressions are even and Q is odd, so a multiple of Q would already be a multiple of b²+1. In this unit case both factors are therefore nontrivial. This is a physical marked witness, not inference from a divisor count.

At b=8 the point (a,c)=(2,4) gives (x,y)=(-4,7) and splits 65 into 5 and 13. At b=65,536 the point (1636,10225) gives (-62264,20449), and the gcds are 641 and 6700417. Its mirror has leading digit 63900. These are exactly two points since 4294967297 is the product of those two primes. At b=2^m the absence test is exactly whether 2^(2m)+1 is prime; if m is not a power of two, the odd-exponent factorization rules it out. The Fermat question therefore remains a literal question about the disappearance of this second digit orientation. This reformulation does not imply there are only five Fermat primes. In particular the Fermat prime 3 is the F₀ case outside this square-radix family.

For even b, infinitely many absences are equivalent to infinitely many prime values of n²+1 (Landau's problem); large odd n cannot give a prime n²+1. This relates the digit study to a separate open prime problem without claiming it implies the twin-prime conjecture.

## A proved first moment despite the open prime problem

Let T(b) denote the total number of two-digit solutions, not the full Armstrong census. Since squares bracketing b²+1 are consecutive, τ(b²+1)=2∑_{d≤b}1_{b²≡−1 mod d}, and T(b)=τ(b²+1)−2 for either parity. Let ρ(d) count those congruence roots. CRT gives two roots at powers of odd primes 1 mod 4, none for primes 3 mod 4, one mod 2 and none mod 4. Equivalently
    Σ ρ(d)d^(−s)=ζ(s)L(s,χ₋₄)/ζ(2s).
For a direct estimate, the coefficients of ζ L have summatory (π/4)Y+O(√Y) by the Dirichlet hyperbola decomposition and bounded partial sums of χ₋₄. Convolving with μ supported on squares therefore gives
    Σ_{d≤Y}ρ(d)=(3/(2π))Y+O(√Y log(2Y)).
Partial summation gives Σ_{d≤Y}ρ(d)/d=(3/(2π))log Y+O(1). Interchanging b,d in the divisor formula and counting each residue in [d,Y], with individual rounding error O(1), yields
    Σ_{2≤b≤Y}T(b)=(3/π)Y log Y+O(Y).
The same argument with only even b restricts to odd d, whose root sum has residue (3/(2π))/(1+1/2)=1/π; the parity restriction adds a factor 1/2 in counting residues. Thus even bases contribute (1/π)Y log Y+O(Y) and odd bases (2/π)Y log Y+O(Y). This provides a clean analogue of the Hardy–Littlewood bottleneck: an averaged divisor observable has a full main term, yet the zero-defect prime subfamily is not controlled.

## What actually transfers to the twin rectangle

For prime candidates b²+1 the local blocked set at split p is R={r,−r}, r²=−1; at inert odd p it is empty. Compare two base sites with displacement h. At split p the overlap R∩(R−h) has size 2 at h=0, size 1 at h²=−4, and size 0 otherwise. The analogous twin–twin local row has overlap 2 at h=0 and size 1 at h=±2 for p>3. Both marked overlap lists have the exact shift-mean identity E_h[1−|R∪(R−h)|/p]=(1−|R|/p)², by double counting pairs of blocked roots. This recovers the local mechanism in the [far-edge singular-series calculation](https://github.com/eliottcassidy2000/math/blob/d80edf3f9fc4cb2ceba66c6c2b497d7d2cded49a/research/littlewood-hardy-littlewood-far-edge-polylogarithmic-series-error.md). Split/inert support is different, and the computed local mean provides neither global prime count.

There is a second exact connection to [998001 and the carry register](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/05-knowledge/results/decimal_998001_radix9_gray_tournament_clock_20261209.md). In any k-digit histogram, a residue mod b^(k−1) determines the missing leading digit, hence the entire word. At precision b^(k−2), even when combined with the usual mod-(b−1) digit test, swapping the first two unequal nonzero digits is invisible: the difference is (a−c)(b−1)b^(k−2). For example 153 and 513 have identical histogram and agree mod 90, but only the first is the cube fixed point. The missing information is a named lift, not another average. The [actual four-prime rectangle](https://github.com/eliottcassidy2000/math/blob/ff292b69be505e33ceadee7d8a51aa6da878976a/research/hardy-littlewood-far-edge-reciprocal-envelope-logarithmic-band.md) plays the role of a marked comparison, not of a finite replay. For primes there is no proved finite cutoff or factorization shortcut that supplies its asymptotic.

## Simple replay

```js
function two(b) {
 const out=[];
 for(let a=1;a<b;a++){
  const D=1+4*a*(b-a), y=Math.floor(Math.sqrt(D));
  if(y*y===D&&(y&1)&&1+y<2*b)out.push([a,(1+y)/2]);
 }
 return out;
}
function gcd(a,b){a=Math.abs(a);while(b)[a,b]=[b,a%b];return a;}
const M=65536, q=M*M+1, pairs=two(M);
if(JSON.stringify(pairs)!=='[[1636,10225],[63900,10225]]')throw Error('digits');
const [a,c]=pairs[0], x=2*a-M,y=2*c-1;
if(gcd(q,x-M*y)!==641||gcd(q,x+M*y)!==6700417)throw Error('factors');
```
