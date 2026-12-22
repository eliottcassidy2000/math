# One-prime Gram: exact norm and onset of the collective mode

2026-12-22. Extends [Euler's sharp leading slope](https://github.com/eliottcassidy2000/math/blob/9e786c3bbde765edacef0e8cc5bd12e7bc471ffb/research/euler-erdos25-one-prime-gram-rank-one-sharp-slope.md). For a finite nonempty alphabet P, one prime per row, with distinct prime powers and unrestricted depths/residues, the worst Gram norm is exactly a scalar threshold or the root of one scalar equation. This is a Gram inequality, not a proof of actual divisor-cover distortion or Erdős #25.

## Exact infinite depth envelope

Set r_p=p^(-1/2), L_p=(1+r_p)/(1-r_p), L=max L_p, S=sum 1/(p-1). The aligned infinite Gram is G=D+vv^T, with v_(p,a)=r_p^a and D block diagonal, D_p(a,b)=r_p^|a-b|-r_p^(a+b) for a,b>=1. Euler proved positivity and entrywise domination of arbitrary residue packets; every finite submatrix embeds in the aligned infinite matrix, and growing finite initial segments exhaust its operator norm. Thus it suffices to compute ||G||.

D_p has norm L_p: the geometric row sum is at most L_p, and long vectors constant on a far-out interval approach L_p in Rayleigh quotient (the reflected term tends to zero). Its inverse is the positive half-line Jacobi matrix J_p with diagonal (1+r²)/(1-r²) and adjacent entries -r/(1-r²). Direct multiplication with D verifies both inverses, including the boundary at a=1. Also J_p v_p=(r/(1-r²))e_1.

For lambda>L, put
```
X_p = 1 + r_p² - (1-r_p²)/lambda
u_p = 2 r_p² / (X_p + sqrt(X_p²-4r_p²))
F_p(lambda) = u_p / (lambda(1-u_p)).
```
The formula extends continuously to lambda=L, with u_p=r_p when L=L_p. To derive it, solve (lambda J_p-I)y=J_p v_p. The decaying recurrence solution is y_a=t^a/lambda, where t=u_p/r_p solves t+t^(-1)=X_p/r_p with t<1. The boundary equation follows from the missing a=0 neighbor. Therefore v_p^T y = F_p(lambda). The formula is the exact susceptibility of a whole tower, not a row-sum estimate.

For lambda>L, lambda-G is positive semidefinite iff sum F_p(lambda)<=1: conjugate by the square root of lambda-D and use the rank-one eigenvalue. Each F is positive, strictly decreasing and tends to zero. Consequently:
* If sum F_p(L)<=1, the supremum is exactly L.
* Otherwise the unique lambda>L with sum F_p(lambda)=1 is the supremum.

The latter is a collective eigenmode, with positive block eigenvector y_a=t_p^a/lambda up to normalization. The former is a band-edge supremum approached by long tower packets. This statement includes all finite depth packets and does not assert every packet attains the supremum.

## Large alphabet correction

Let A=sum 1/(p-1)^2 and B=sum 1/(p-1)^3. Both are absolutely bounded uniformly over alphabets. From (D_p v_p)_a=a r_p^a we obtain
```
||v||²=S
<v,Dv>=S+A
||Dv||²=S+3A+2B.
```
With e=v/sqrt(S), the Rayleigh lower bound is S+mu, mu=1+A/S. On e-perp the compression of G is that of D, with norm <=L. For S+mu>L, Schur complementation at the top eigenvalue yields
```
0 <= ||G||-(S+mu) <= ((A+2B)/S - A²/S²)/(S+mu-L).
```
Indeed the numerator is the squared norm of the off-diagonal column (I-ee^T)De. In particular as S grows the exact expansion is S+1+A/S+O(S^-2) uniformly, since L<=3+2sqrt(2). The previously bounded additive correction converges to one, and the next coefficient retains the squared reciprocal mass.

## Certified onset for consecutive-prime alphabets

For every fixed minimum prime p0 add all subsequent primes up to cutoff. The table gives the first cutoff for which the collective eigenvalue strictly exceeds L. The comparison uses integer intervals of scale 10^28; every earlier partial sum is smaller since the summands are positive.
 
| p0 | number of primes | last prime |
|--:|--:|--:|
| 2 | 146269 | 1961173 |
| 3 | 557 | 4049 |
| 5 | 60 | 293 |
| 7 | 46 | 227 |
| 11 | 23 | 103 |
| 13 | 27 | 131 |

For p0=2 the prior sum is <0.999999986666 and the next sum >1.000000092269. No numerical eigenvalue convergence is used to certify these crossings. Reproduce all six with the exact JS interval checker below. The difference between threshold and asymptotic slope is genuine: even a large shared alphabet can have a worst mode localized far down its smallest-prime tower.

Three archive transfers:
* [Session 197 physical cyclic Gram forest](https://github.com/eliottcassidy2000/math/blob/fd645bb8b9b7c30d73bd25df09543e1f07cedfe8/session197/path-polynomials/CYCLIC_GRAM_FORESTS.md): its path-cover Gram has a local Jacobi form; here the inverse of the dense covariance is local, so the same path elimination produces a susceptibility rather than a determinant.
* [October Collatz continued-fraction codec](https://github.com/eliottcassidy2000/math/blob/fd645bb8b9b7c30d73bd25df09543e1f07cedfe8/05-knowledge/results/continued_fraction_collatz_codes_20261014a.md): keeps state/clock apart from an exponent. Here the constant-tail continued fraction t=1/(X/r-t) eliminates depth for the norm only, not the residue data or divisor cover.
* [Shannon's shared-endpoint Rule 30 chain](https://github.com/eliottcassidy2000/math/blob/fd645bb8b9b7c30d73bd25df09543e1f07cedfe8/05-knowledge/results/shannon_rule30_touching_extremal_pairs_tridiagonal_mixing_20261212.md): a two-state transfer accounts for neighboring bond interactions. Here the characteristic roots of a two-state transfer select the decaying branch; the band edge is exactly where those roots coalesce. Neither conclusion is a single-seed Rule 30 prediction.

Replay:
```js
const Q=10n**28n, unit=[Q,Q], P=n=>[BigInt(n)*Q,BigInt(n)*Q], floor=(a,b)=>a/b, ceil=(a,b)=>(a+b-1n)/b;function add(a,b){return [a[0]+b[0],a[1]+b[1]]}function sub(a,b){return [a[0]-b[1],a[1]-b[0]]}function mul(a,b){return [a[0]*b[0]/Q,ceil(a[1]*b[1],Q)]}function div(a,b){return [a[0]*Q/b[1],ceil(a[1]*Q,b[0])]}function isqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(1){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}function sqrt(a){return [isqrt(a[0]*Q),isqrt(a[1]*Q)+1n]}
function f(p,p0,L){let v=div(unit,P(p));if(p===p0){let r=sqrt(v);return div(r,add(unit,r))}
let X=sub(add(unit,v),div(sub(unit,v),L));let u=div(mul(P(2),v),add(X,sqrt(sub(mul(X,X),mul(P(4),v)))));return div(u,mul(L,sub(unit,u)))}
let N=1961173,mask=new Uint8Array(N+1),ps=[];for(let n=2;n<=N;n++)if(!mask[n]){ps.push(n);if(n*n<=N)for(let j=n*n;j<=N;j+=n)mask[j]=1}
for(let p0 of [2,3,5,7,11,13]){let L=div(add(sqrt(P(p0)),unit),sub(sqrt(P(p0)),unit)),s=[0n,0n],i=0;for(let p of ps){if(p<p0)continue;let old=s;s=add(s,f(p,p0,L));i++;if(s[0]>Q){if(old[1]>=Q)throw Error("ambiguous previous");text({p0,i,p,previous:old.map(String),now:s.map(String)});break}if(s[1]>=Q)throw Error("ambiguous crossing")}}

```
