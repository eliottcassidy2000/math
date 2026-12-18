# The second term in binary-site prime-wheel density

The [forced-prime density theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/980e9855c6bb682f4941d6d02dc8ca166fcb3e9d/abstract-concepts/gilbreath-binary-site-shift-density-prime-wheel.md) gives −log d_N=log M_N+o(N) for a fixed nonconstant power-of-two-period binary-site word. There is an exact second-order coefficient:
```
−log d_N = log M_N + C_S N/log N + o(N/log N).
```
For the words 0001 and 11000110, respectively, it is
```
C_0001      = log(2)/6 = 0.11552453009...
C_11000110  = (13/35)log 3 − (37/105)log 2 = 0.16380412930...
```
The improved depth-four phase still wins at leading order (forced rate 1/3 rather than 1/2), though its residual coefficient is larger. The result is over a full CRT period, not a bound for its least positive representative or a consecutive-prime realization.

## Limiting local fraction and the prime sum

Use the same fixed positive amplitude c and period P as in the source. For an odd residue r modulo P and color b define j_b(a) as the first nonnegative j with S_(a+jr)=b. Put K_r=1+min(max j_0,max j_1); for primes p≡r the forced/unforced transition is at p=N/K_r+O_P(1) by the source first-hit rule. More explicitly, each color's largest first hit lies between p max j_b+p−P and p max j_b+p−1 for p≥P, by taking the last representative of a maximizing phase. An unforced prime is therefore within O_P(1) of or above the stated boundary, and all primes at least P above N/K_r are unforced.

At x=p/N and λ=1/x, let L_b(a)=max(0,λ−j_b(a)). In phase a of the zero-missing or one-missing set, the scaled interval is [L_b(a),1], supported on one residue mod P. Use only phases with L_b(a)<1. For every active zero phase a and active one phase b, their positive differences occupy [0,1−L_1(b)] in phase a−b, while their negative differences folded by p occupy [L_0(a),1] in phase a−b+r. Both statements follow from subtracting two integer progressions of the same step P; endpoints change by O_P(1/p). Let δ_r(x) be the sum of the lengths of these unions of intervals in each phase, divided by P. Then, away from the finitely many phase-activation breakpoints, the exact local admissible fraction is δ_r(p/N)+O_P(1/p). This definition permits jumps at an activation threshold.

The fixed-modulus [prime number theorem in arithmetic progressions](https://academic.csuohio.edu/soprunov-ivan/wp-content/uploads/sites/93/2023/02/primes.pdf#page=1) now gives, by Riemann summation on compact intervals away from the lower endpoint,
```
C_S = (1/phi(P)) sum_{r odd mod P} integral_{1/K_r}^1 −log δ_r(x) dx.
```
Here the forced factors have been subtracted **exactly**, as log M_N; no secondary prime-counting estimate for M_N is required. The finitely many primes dividing the fixed amplitude cost O(1) to remove from this Riemann sum.

To justify the endpoint, put s=p−N/K_r. Outside O_P(1) borderline integers, the source progression argument bounds the local fraction below by a constant times min(1,s/N). (The always-allowed zero also gives at least 1/p.) Thus each log cost is bounded by O_P(1)+log(N/max(1,s)). For 0≤s≤sqrt N, even bounding the number of primes by the number of integers gives o(N/log N). On a dyadic shell s of size H between sqrt N and εN, the elementary short-interval bound is O_P(H(1+log(N/H))/log N). To see it, for integers X~N and H<X, each prime in (X,X+H] divides binom(X+H,H); bound its logarithm above by H log(e(X+H)/H) and each prime log below by log X. Summing the resulting log-weighted shells costs O_P((N/log N) ε(1+log(1/ε))²). Let ε go to zero. This also proves integrability at the endpoint and justifies excluding the finitely many bounded jumps. No uniform short-interval PNT is used.

## Evaluate the examples

For 0001 all odd r give K_r=2 and δ=(3−1/x)/2 on 1/2<x<1. For 11000110 all odd r give K_r=3; the fractions are (7−2/x)/4 on 1/3<x<1/2 and (5−1/x)/4 on 1/2<x<1. These follow from the phase interval rule. For a short reproducible check, the lengths as functions of λ are affine between integer phase activations and half-integer clipping breakpoints (each length is 0,1, or integer minus λ). Thus checking two interior values per half-integer segment suffices. The displayed constants are the integrals of those logarithms.

```js
function density(S,r,x){
 const P=S.length,md=(a)=>(a%P+P)%P, J=b=>S.map((_,a)=>{let j=0;while(S[md(a+j*r)]!==b)j++;return j;});
 const J0=J(0),J1=J(1),K=1+Math.min(Math.max(...J0),Math.max(...J1));
 if(x<=1/K)return [K,0];
 const b0=J0.map(j=>Math.max(0,1-Math.max(0,1/x-j))),b1=J1.map(j=>Math.max(0,1-Math.max(0,1/x-j)));
 const lo=Array(P).fill(0),hi=lo.slice();
 for(let a=0;a<P;a++)for(let b=0;b<P;b++)if(b0[a]>0&&b1[b]>0){
  lo[md(a-b)]=Math.max(lo[md(a-b)],b1[b]);hi[md(a-b+r)]=Math.max(hi[md(a-b+r)],b0[a]);
 }
 return [K,lo.reduce((s,a,i)=>s+Math.min(1,a+hi[i]),0)/P];
}
for(const [S,K] of [[[0,0,0,1],2],[[1,1,0,0,0,1,1,0],3]]){
 for(let r=1;r<S.length;r+=2)for(let q=9;q<8*K;q+=2){const l=q/8;const want=K===2?(3-l)/2:l<2?(5-l)/4:(7-2*l)/4;
 const z=density(S,r,1/l);
 if(z[0]!==K||Math.abs(z[1]-want)>1e-10)throw Error([S,r,l,z,want]);}
}
```
