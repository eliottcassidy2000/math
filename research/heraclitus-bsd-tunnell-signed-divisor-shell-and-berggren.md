# The BSD manuscript's congruent-number test is a signed divisor-shell sum

The December 19 [BSD rank manuscript, §16.4](https://www.alphaxiv.org/abs/2612.birch-and-swinnerton-dyer-rank-conjecture.pdf#page=891) uses its rank theorem to obtain the converse in Tunnell's criterion. This is the direct route from the paper to the archive's Pythagorean triangles. There is also an exact and independent translation from its finite lattice count to a marked divisor ledger. The distinction matters: the following integer identity does not use BSD, while interpreting its zero as sufficient for a rational area uses the manuscript's claimed rank equality.

Let n be positive squarefree. Use m=n and t=2 for odd n, or m=n/2 and t=4 for even n. In either case m is odd. Write R_u=#{(x,y,z) in Z³ : x²+t y²+u z²=m}. For an odd positive integer d use
```
χ₂(d)=+1 for d≡1,3 mod 8, −1 for d≡5,7 mod 8;
χ₄(d)=+1 for d≡1 mod 4,   −1 for d≡3 mod 4.
```
The finite test has the exact form
```
R₃₂−R₈/2 = Σ_(8z²<m) (−1)^z Σ_(d | m−8z²) χ_t(d),
```
where z ranges over signed integers. This converts the three-dimensional count into a square-shell walk with a signed divisor read at each shell. One must keep the sign on z: summing the unsigned shell counts loses the cancellation.

## Elementary norm count

For positive odd b, the count of x²+2y²=b is twice the χ₂ divisor sum. In the norm-Euclidean ring Z[sqrt(−2)], units contribute two, a split prime of exponent e contributes e+1 choices, and an inert prime contributes one for even e and none for odd e. The split/inert test at an odd prime is the quadratic character of −2, respectively the signs above (apply the supplementary quadratic-reciprocity laws). This is exactly the Euler factor of the divisor sum. Norm Euclideanity follows by rounding the two coefficients in the quotient to the nearest integers; the error norm is at most 3/4.

For x²+4y²=b use the Gaussian norm. The full sum-of-two-squares count is four times the χ₄ divisor sum by the same argument; because b is odd, swapping the coordinates interchanges the two parity types bijectively. Exactly half have even second coordinate, giving the desired two times the divisor sum. Now split the z-coordinate of R₈ by its parity. Even z are counted by R₃₂ after rescaling. Pairing each shell with its indicated sign gives the formula without having to count the two three-dimensional regions separately.

## Three concrete archive connections

| Squarefree area n | R₈ | R₃₂ | Signed shell sum |
|---|---:|---:|---:|
| 1 | 2 | 2 | 1 |
| 2 | 2 | 2 | 1 |
| 3 | 4 | 4 | 2 |
| 5 | 0 | 0 | 0 |
| 6 | 0 | 0 | 0 |
| 7 | 0 | 0 | 0 |
| 10 | 4 | 4 | 2 |
| 13 | 0 | 0 | 0 |
| 34 | 8 | 4 | 0 |
| 37 | 0 | 0 | 0 |

* **Berggren and the 3–4–5 shell.** Area 6 starts at the root of the primitive integer ternary tree. The point (12,36) on y²=x³−36x gives legs (144−36)/36=3 and 2·6·12/36=4, with hypotenuse 5. The tree enumerates primitive integer shapes; a rational area instead permits rational scaling and depends on the square class of the primitive area. Thus finite enumeration of the tree is not a negative certificate, whereas Tunnell's divisor test is finite. The [archive's congruent descent](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session242_congruent_descent_20261110/arithmetic/ARITHMETIC.md) keeps that square-class information explicitly.
* **Gauss-circle counting, but with a sign.** Each fixed z selects a single boundary shell of a binary ellipsoid, not the whole interior disk. The divisor test is a boundary count with cancellation, not an unweighted area error. At n=34 the z=0 shell contributes +2 and z=±1 contribute −1 each: the test vanishes by actual cancellation. By contrast n=6 has both raw counts zero. Equal signed answers can therefore hide different shell behavior.
* **Divisor boards and square-sum traces.** The norm count can be stored as a board indexed by (z,d), retaining d|m−8z² and the sign supplied by χ_t(d). Summing an unsigned board is not enough to recover the signed total; the two sign marks are part of the input. The finite computation does not require the Paley trace-table method, which instead reads local Frobenius inputs for the L-function.

## Exact finite cross-check

For every positive squarefree n≤2048, direct enumeration of both ternary forms and the divisor-shell formula agree (1,245 cases). The replay uses just integer divisibility and square checks:
```js
function chi(d,t){let r=d%(t===2?8:4);return t===2?(r===1||r===3?1:r===5||r===7?-1:0):(r===1?1:r===3?-1:0);}
function D(m,t){let s=0;for(let d=1;d<=m;d++)if(m%d===0)s+=chi(d,t);return s;}
function R(m,t,u){let r=0;for(let z=-Math.floor(Math.sqrt(m/u));u*z*z<=m;z++)for(let b=-Math.floor(Math.sqrt((m-u*z*z)/t));u*z*z+t*b*b<=m;b++){let s=m-u*z*z-t*b*b,x=Math.floor(Math.sqrt(s));if(x*x===s)r+=x?2:1;}return r;}
for(let n=1;n<=2048;n++){let sf=true;for(let d=2;d*d<=n;d++)if(n%(d*d)===0){sf=false;break;}if(!sf)continue;const t=n%2?2:4,m=n%2?n:n/2;let s=0;for(let z=0;8*z*z<m;z++)s+=(z%2?-1:1)*(z===0?1:2)*D(m-8*z*z,t);if(2*s!==2*R(m,t,32)-R(m,t,8))throw Error(n);}
```

Source distinction: the equivalence between vanishing of the weighted count and the central value is the Tunnell/Waldspurger input cited in the manuscript. The passage from a central zero to a rational triangle is the step that depends on the new rank theorem. The identity and the integer replay above do not independently verify that global step.
