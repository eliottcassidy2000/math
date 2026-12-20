# The marked gap has an exact 2-adic holding clock

In [Shannon's fair inverse binary array](https://github.com/eliottcassidy2000/math/blob/eb4c17ef628996ee696aa5177b5875e9455eb072/research/shannon-gilbreath-random-binary-marked-path-coalescence.md), two 1-marks follow the unique high parent. Their gap is a symmetric walk at jump times, but need not move on a given tick. The entire conditional holding distribution has a closed form.

Suppose the current gap is d>0. Let A encode the d consecutive row bits from the left mark inclusive to the right mark exclusive, with current fixed-coordinate positions as exponents of a polynomial over F₂. Write s=2^v₂(d) and ν=v_(1+X)(A), where A is nonzero because its initial bit is 1. Let T count the unchanged ticks before the next change of gap. Then
```
P(T≥k | current row and marks) =
   2^(min(k,s)−k)   if ν≥min(k,s),
   0               otherwise.
```
Equivalently T=ν deterministically if ν<s; if ν≥s, T is s plus the number of fair tosses before the first head. In particular if d is a power of two, the gap must change by tick d, and the maximum possible hold d−1 is attained by the all-ones interval. At an odd gap, an even-parity interval waits one guaranteed tick, then has a geometric holding clock; an odd-parity interval jumps immediately.

## Why a moving marked interval becomes a ring

During a hold the two marks pick the same direction and remain d apart. Their two endpoint values agree (both 1). A parent segment that continues the hold also agrees at the two marked parents. The local equations on this segment are therefore exactly the inverse adjacent-XOR equations on a virtual ring of d sites. More explicitly: periodically extend the current marked interval, pick the parent bit at the left mark with the same fair coin as on the line, and propagate the parent row. The inverse on the line over the d+1 candidate parent sites is the same propagation from that parent bit. The right and left marks take the same turn iff the propagated ring is consistent. If they do, the next interval just selects a possibly shifted lift of the same d ring coordinates. Bits outside the tracked interval are not used.

Keep the ring coordinate system fixed, so there is no extra factor from moving the left mark. A consistent virtual k-tick history is uniquely specified by its last ring word B and the equation D^k B=A, with D adjacent XOR. The high-parent rule determines the marked positions from that history. Each such history has probability 2^(−k), since at each step exactly one fair choice realizes its prescribed preimage. Thus the desired tail equals the number of ring preimages divided by 2^k.

On F₂[X]/(X^d−1), D is multiplication by 1+X up to an invertible monomial (depending on the encoding orientation). In characteristic two, X^d−1=(X^(d/s)−1)^s, and X+1 occurs with multiplicity s since d/s is odd. The image of D^k is precisely the multiples of (1+X)^min(k,s), so its kernel has 2^min(k,s) elements. This proves the formula. For dyadic d the all-ones word is (1+X)^(d−1).

## Physical-time consequence

At each positive gap j, the conditional mean time to the next jump is at most 2^v₂(j)+2. Before absorption at {0,H}, the embedded simple walk from d visits each j an expected 2 min(d,j)(H−max(d,j))/H times. This Green function solves the second-difference equation with a unit source at j and zero endpoints. The mean clock time to hit {0,H} is therefore O(d H log H): the visits are bounded by 2d per state and the sum of 2^v₂(j) over j<H is O(H log H), by grouping j by exact valuation. Using the exact escape chance d/H then gives, for fixed d and sufficiently large t, a coalescence tail O(d sqrt(log t/t)), by taking H of order sqrt(t/log t). This is an upper bound, not an asymptotic or an independence claim.

## Ring replay

```js
function verify(d){
const N=1<<d,mask=N-1; const rot=x=>(x>>>1)|((x&1)<<(d-1));
let count=new Int32Array(N);count.fill(1);
const s=d&-d;
for(let k=0;k<=d+5;k++){
 const expected=new Int32Array(N);
 let x;
 for(let j=0;j<N;j++){
 x=j;for(let i=0;i<k;i++)x^=rot(x);
 expected[x]++;
 }
 for(let j=1;j<N;j++)if(count[j]!==expected[j]||(count[j]!==0&&count[j]!==2**Math.min(k,s)))throw Error([d,k,j,count[j],expected[j]]);
 const next=new Int32Array(N);
 for(let j=0;j<N;j++)next[j^rot(j)]+=count[j];
 count=next;
}
}
for(let d=1;d<=14;d++) verify(d);
```

Compare the [prime-color four-lane code](https://github.com/eliottcassidy2000/math/blob/0ee24a9f561b4b657227ab3b04483162358c2f43/research/cauchy-gilbreath-depth51-four-lane-prime-parity-certificate.md), where wraparound also has to be justified before using a cyclic polynomial, and [Rule 172's ring fibers](https://github.com/eliottcassidy2000/math/blob/101b54ecc8606715ec1459143c717b00ae80cb94/research/fermat-rule172-ring-attractor-gap-fibers.md), where two distinct target conditions give different inverse fiber sizes. The holding clock here is synthetic and does not impose an actual-prime law.

## Sampling the initial interior

Keep the marks fixed at both ends. With a fair product interior, the first hold is exactly geometric with tail 2^(−k), except at dyadic d where it is truncated at d−1. For m≤s and m<d the divisibility subspace has codimension m, and the left coordinate takes both signs there (the polynomial (1+X)^m has constant term one). Conditioning the left coordinate to be one therefore still gives divisibility probability 2^(−m). Multiply by the conditional hold factor. At dyadic d the exceptional subspace for m=d is zero. The direction of the eventual split is fair even conditional on the holding time, since the final coin remains fair once the pre-split row and tick are known.

For independent Bernoulli(p) **initial** interior and still fair **inverse** coins, there is a closed product at every power-of-two tick m≤s. Write L=d/m and q=1−2p. Then
```
P(T≥m) = (1−q^(L−1))/2 · ((1+q^L)/2)^(m−1).
```
In characteristic two, (1+X)^m=1+X^m. Divisibility means even parity in each of the m residue classes, of size L; the class of the left mark instead needs odd parity among its remaining L−1 free bits. At m=s the same product, multiplied by 2^(s−k), gives the tail for every k≥s. This does not assume the bias is stationary or that later holding clocks remain geometric under the fair initial law.

The same disjoint classes give a fixed-weight count. For exactly w ones in the d−1 free positions, the number of eligible initial interiors at m is the coefficient of z^w in
```
((1+z)^(L−1)−(1−z)^(L−1))/2
 · [((1+z)^L+(1−z)^L)/2]^(m−1).
```
Divide by binom(d−1,w) for the fixed-weight probability. This is the analog of keeping the initial weight explicitly in [Rule 172's weighted chamber census](https://github.com/eliottcassidy2000/math/blob/ff86005e013f60109f709895e40b7d6effdcabba/research/heraclitus-rule172-exact-finite-weight-tie-generating-function.md), but with independent parity classes rather than physical chambers. Replay: every marked mask through d=14, checking the product at bias 1/3 with exact weights.
```js
for(let d=1;d<=14;d++) {
const s=d&-d;
for(let m=1;m<=s;m*=2){
 const count=Array(d).fill(0);
 for(let x=1;x<1<<d;x+=2){
 let y=0,w=0;for(let i=0;i<d;i++)if((x>>i)&1){y^=1<<(i%m);w++}
 if(!y)count[w-1]++;
 }
 // Use Bernoulli(1/3), scaling all probabilities by 3^(d-1).
 const observed=count.reduce((a,x,w)=>a+x*2**(d-1-w),0),L=d/m;
 const expected=((3**(L-1)-1)/2)*((3**L+1)/2)**(m-1);
 if(observed!==expected)throw Error([d,m,observed,expected]);
}
}
```
