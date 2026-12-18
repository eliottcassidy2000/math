# The near-rotation of log heights lowers the Collatz cycle budget to 0.72134754

Combining this estimate with the [image-coordinate itinerary count](https://github.com/eliottcassidy2000/math/blob/4cd551697e9062e52d57f0c5f9a11565c9eb2825/research/collatz-itinerary-population-count-in-image-coordinates.md)
gives at least **120,877,887,575,653 odd sites at or above twice the
minimum**, for every candidate among [Banthia's 447 periods](https://github.com/anotb/collatz-density/blob/7c2ce7463fe6704c93c3d4f45f4f603062c4c1d4/cycles/lengths.csv).
The replay uses the stated trajectory inputs (in particular m>=2^64),
not a rerun of the trajectories. This is a shape restriction, not
an exclusion of the periods or a proof of convergence.

## The phase rather than the local itinerary does the averaging

Let m be the minimum of the cycle. For an odd site x write
`log_2(x/m)=j+t` where j is the dyadic band and 0<=t<1.
Under one accelerated odd step the new t is congruent modulo 1 to
`t+λ+log_2(1+1/(3x))`, where λ=log_2(3). This is exact: the
halving exponent is integral. In any window of q consecutive odd sites
the circular distance to the corresponding rigid rational-rotation phase
is at most
```
|qλ-p| + q/(3m log 2).
```
Take coprime p=85137581, q=53715833. The displayed error is less
than epsilon=1/190000000 for m>=2^64, by the rational log check
below. Every window of q reference phases is exactly a shifted q-grid.
For an arc I, its enlargement by epsilon on each side has length at
most |I|+2epsilon, and contains at most q(|I|+2epsilon)+1 grid points.
Thus every window has interval excess at most 2epsilon+1/q.
Averaging the overlapping windows around the cycle preserves this
bound and introduces no remainder or assumption of independence.

Now f(t)=2^(-t) has superlevel sets which are arcs and ranges between
1/2 and 1. Layer cake bounds its empirical mean by
```
integral_0^1 f(t) dt + epsilon + 1/(2q)
  = 1/(2 log 2) + epsilon + 1/(2q) < 0.72134754 = C.
```
For sites outside the lowest dyadic band, W(x)=m/x loses at least
1/4 compared to f(t), because W<=f/2. For each exit from the
lowest band the next site satisfies 2m<=y<3m: the only exiting
branch has one halving, and the odd source is at most 2m-1.
These e distinct outside sites lose at least 1/3 each instead of
1/4, because their fractional part has f(t)=2m/y>2/3.
This gives a single non-overlapping budget
```
sum_x m/x < C k - s/4 - e/12,
3 m (h log 2 - k log 3) < C k - s/4 - e/12 .
```
Here s counts outside sites, and the second inequality is the cycle
product with the strict log(1+u)<u bound. This strengthens the
[110 block comparison](https://github.com/eliottcassidy2000/math/blob/6e810eacae2687cb22a9f8630183e685fc9b0bd3/research/heraclitus-collatz-110-return-runs-reciprocal-gap-budget.md)
using the same return phase globally rather than charging one named
block at a time. In particular the phase distribution bound applies
before choosing which dyadic band to inspect.

## Combining the same exit variable with the image survivor count

The image-coordinate inequality is
`k-s < (e+1)r+1 + m/(2·3^r)`. Write Δ=h log 2-k log 3.
After multiplying gives
```
6·3^r Δ (k-s-r-1-r e) < Ck-s/4-e/12.
```
Replace Δ by a proven lower bound (if the left factor is negative,
the relaxed inequality holds trivially). For the tested r we check
`6·3^r Δ_lower r >= 1/12`. Then increasing e only relaxes
the inequality, so substituting e=s is valid on both sides
at once. This gives the simpler strict rational inequality
```
6·3^r Δ_lower (k-r-1-(r+1)s) < Ck-s/3 .
```
Rearrange using a positive denominator, floor, and add one as in this
exact replay. The first four quotas are 120877887575653,
133725817914745, 145580403275332, and 156184169600193.
The input is the pinned CSV text as csv.

```js
const S=10n**65n,J=1n<<64n;
function logs(q){let x=0n;for(let j=0n;j<70n;j++)x+=2n*S/((2n*j+1n)*q**(2n*j+1n));const d=141n*q**139n*(q*q-1n);return [x,x+70n+(2n*S+d-1n)/d]}
const [lo2,hi2]=logs(3n),[lo3,hi3]=logs(2n),D0=300000000n;
const q=53715833n,p=85137581n,W=190000000n;
if(q*lo3<=p*hi2 || (q*hi3-p*lo2)*W*3n*J+q*W*S>=3n*J*lo2)throw Error("phase approximation");
const num=72134754n,den=100000000n;
if(num*2n*lo2*W*2n*q<=den*(S*W*2n*q+2n*lo2*2n*q+2n*lo2*W))throw Error("mean constant");
const U=(k,s)=>216404262n*k-100000000n*s;

const rows=csv.trim().split(/\r?\n/).slice(1).map(a=>a.split(",").slice(0,3).map(BigInt));
let best=null;
for(const [N,k,h] of rows){
 const D=h*lo2-k*hi3;
 if(D<=0n)throw Error("log interval");
 let L=0n;
 for(let r=1n;r<90n;r++){
   const A=2n*D0*D*3n**(r+1n);
   const den=A*(r+1n)-100000000n*S;
   const num=A*(k-r-1n)-216404262n*k*S;
   if(12n*r*A<D0*S||den<=0n||num<0n)continue;
   const l=num/den+1n;if(l>L)L=l;
 }
 if(best===null||L<best)best=L;
}
if(rows.length!==447||best!==120877887575653n)throw Error("replay");
```

## Longer rows

Beyond 200 quadrillion ordinary steps k>7.6·10^16 on Banthia's
ratio bound. Use the same independent tail input as
[the suffix-width proof](https://github.com/eliottcassidy2000/math/blob/430495ad8ca436658b8875565a913f5556ce807f/research/hardy-collatz-dyadic-gap-suffix-halving-budget.md):
Rhin's two-logarithm estimate, as quoted in Simons–de Weger Lemma 12,
gives m<k exp(13.3 log k+6.65)/3. Choose r to be the ceiling of
(13.3 log k+6.65)/log 3, plus 2. Then m/(2·3^r)<k/54 and
r+1 <= (13.3 log k+6.65)/1.09+4. That last quantity divided by
k decreases on this range, and its numerator is below 487 at
k0=7.6·10^16. The right side of
`k < (s+1)(r+1)+m/(2·3^r)` divided by k is therefore below
1 whenever s<120877887575653. Thus the same quota covers unlisted longer
periods on the stated inputs and this separate logarithmic estimate.
