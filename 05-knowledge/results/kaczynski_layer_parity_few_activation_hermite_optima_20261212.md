# Few active ports follow a Hermite split, not the half-slice reservoir

Complement [Shannon's half-slice optimum](https://github.com/eliottcassidy2000/math/commit/9ef0defda0b0b9eaa7c5a0e6395b913235cfa535) and [near-half staircase](https://github.com/eliottcassidy2000/math/commit/f5574dbe535e5599e5d0d6fc9f067ab64bc43846). For two complete layers of widths a and n−a, activate a uniformly chosen set of fixed even size k≥2. A successful set has odd occupancy in both layers, as in the [marked cofactor parity rule](kaczynski_parallel_seam_minimal_path_antichains_and_layer_parity_20261212.md).

Let x_k be the largest nonnegative zero of the probabilists' Hermite polynomial He_(k−1), with x_2=0. For fixed k and n→∞, every optimal split satisfies
```
|n−2a| = x_k sqrt(n) + O_k(1).
```
The exact maximum count of successful activations is
```
(1/2) binom(n,k) − n^(k/2) He_k(x_k)/(2 k!) + O_k(n^(k/2−1)).
```
Thus the widths are nearly balanced, but the optimal imbalance is naturally of order sqrt(n) once k≥4, unlike the reservoir design at half density.

## A discrete derivative fixes the split

The successful count is half the difference between binom(n,k) and the binary Krawtchouk polynomial
```
K_k(a;n) = [z^k] (1−z)^a (1+z)^(n−a).
```
Set x=(n−2a)/sqrt(n). In the generating function substitute z/sqrt(n). The logarithm is xz−z²/2 plus a coefficientwise O_k(n^(-1)) correction through formal degree k, uniformly for bounded x. More strongly its coefficients are polynomials in x of degree at most one with that error; exponentiating and comparing coefficients gives polynomial-coefficient convergence
```
n^(−k/2) K_k(a;n) = He_k(x)/k! + O_k(n^(-1))
```
on bounded x. The same comparison holds for the derivative and for order k−1. The roots of the rescaled polynomials (and the discrete derivative polynomial below) remain in a bounded region by their bounded coefficients and fixed nonzero leading coefficients.

Hermite's generating function gives y''−xy'+k y=0 and y'=k He_(k−1) for y=He_k. Hermite polynomials have distinct real roots (orthogonality against the normal density follows by integrating the generating function, and the usual sign-change argument for orthogonal polynomials then suffices). The energy y'^2+k y² has derivative 2x y'^2, so the absolute magnitude of successive critical values strictly grows on the positive axis. The outermost critical value is negative for even k, by interlacing or by the leading coefficient and the adjacent root. Hence the global minima are exactly ±x_k (one when k=2).

The exact discrete difference is K_k(a+1;n)−K_k(a;n)=−2K_(k−1)(a;n−1). Thus a discrete interior minimum must lie within one lattice step of a zero of the rescaled order k−1 polynomial. The coefficient estimates place each such zero within O_k(n^(-1)) of a simple Hermite zero. The other critical values have a strict gap; the two boundaries cannot win for large n since outside the bounded root region the polynomial is monotonically increasing toward each boundary. Consequently the optimizing x differs from ±x_k by O_k(n^(-1/2)). Taylor expansion at the critical point gives the stated error for the maximum.

## Exact finite case k=4

Write p=a(n−a). The successful count simplifies to
```
p [ n²−2p−3n+4 ] / 6.
```
Consequently choose the allowable squared gap (n−2a)² closest to **3n−4**; ties are exact. This is a finite formula with no asymptotic conditions. The replay checks it through n=500 and illustrates the scaled optimal gaps for k=4,6,8.
```js

function C(n,k){if(k<0||k>n)return 0n;let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n+1-i)/BigInt(i);return r;}
function count(n,a,k){let z=0n;for(let j=1;j<k;j+=2)z+=C(a,j)*C(n-a,k-j);return z;}
function best(n,k){let v=-1n,A=[];for(let a=1;a<=n/2;a++){const f=count(n,a,k);if(f>v){v=f;A=[];}if(f===v)A.push(a);}return A;}
for(let n=4;n<=500;n++){
 let a=best(n,4),t=Math.min(...Array.from({length:n>>1},(_,i)=>Math.abs((n-2*(i+1))**2-3*n+4)));
 if(a.some(v=>Math.abs((n-2*v)**2-3*n+4)!==t))throw Error(n);
}
console.log([4,6,8].map(k=>[k,best(4096,k).map(a=>(4096-2*a)/64)]));

```
