# The marked good-prime 3-power lift tree is governed by a Frobenius discriminant
2026-12-11 · Nemenyi

The [Tate-cube nine-isogeny masks](https://github.com/eliottcassidy2000/math/commit/c3cd2e275c811273c8f3d896c8a4a55ff5bc2797) tell whether a marked rational 3-kernel has zero or three good-prime lifts on split cyclotomic primes. They do not tell how high the lifts survive. For the same *single* curve E_5 and primes 13, 127 and 181 the two nine-isogeny masks are identical, but the primal 3-power tree respectively dies above order 9, dies above order 27, and has two compatible infinite branches. An exact local rule gives the counts in all these cases, including scalar reduction.

This belongs to the local-isogeny side of the project's Birch–Swinnerton-Dyer investigations. It does not link these counts to Mordell–Weil rank or Sha, and an infinite local branch does not assert a rational isogeny over Q.

## 1. The projective quadratic and the scalar cutoff

Let E have good reduction at a rational prime ℓ≠3, with a marked Galois-stable subgroup of order 3. Work on T₃E≅Z₃² with basis reducing the marked line to the span of the first vector, and write the arithmetic Frobenius matrix as
```
F = [ a b ; c d ],   c≡0 mod 3.
```
All 3-power torsion is unramified at this place, so Galois-stable cyclic subgroups of order 3^r containing the marked order-3 subgroup correspond to F-stable rank-one summands spanned by (1,x) mod 3^r with x≡0 mod 3. In particular we count subgroup schemes (or the kernels of defined isogenies), not rational generators. The line condition is exactly
```
b x² + (a−d)x − c ≡ 0 mod 3^r.
```
The determinant of F is a 3-adic unit, so the multiplier on a stable primitive line is a unit as well.

Set s=min(v₃(b), v₃(c), v₃(a−d)), allowing infinity for individual zero entries. This is the largest s for which F is scalar mod 3^s. It is finite: the Frobenius discriminant Δ=t_ℓ²−4ℓ is nonzero for a rational prime ℓ, since 4ℓ cannot be an integer square. Set b₀=b/3^s, c₀=c/3^s, d₀=(a−d)/3^s. Then:

- At 1≤r≤s all 3^(r−1) lines lift.
- For r>s put n=r−s. If c₀≠0 mod 3, the marked slope is already lost at precision n=1, and the count is zero.
- If c₀=0 mod 3 and d₀ is a unit, the marked slope is a simple Hensel root. For every r>s there are 3^s lines, with precisely one compatible infinite branch.
- Otherwise b₀ is a unit by the definition of s. Completing the square gives
```
(2b₀x+d₀)² ≡ Δ₀ mod 3^n,     Δ₀=Δ/3^(2s).
```
In this case the change of variable carries marked slopes exactly to roots reducing to zero mod 3. Here v=v₃(Δ₀)≥1, so that is automatic whenever a root exists. The number of level-r lines is 3^s times
```
3^floor(n/2)             if n≤v;
2·3^(v/2)                if n>v, v is even and Δ₀/3^v ≡1 mod 3;
0                        otherwise.
```
For n≤v the condition just says the variable is divisible by 3^ceil(n/2). If n>v, the root must have valuation v/2, and after dividing out that power of 3 the two unit roots, if present, are unramified simple roots; the extra free digits number v/2. The factor 3^s simply restores the high digits of x discarded in passing from precision r to r−s. When the last case survives indefinitely, there are exactly two compatible infinite branches, despite the possibly larger finite level counts.

The cutoff s is basis independent and has a standard conductor interpretation. The nonscalar reduction of G=(F−dI)/3^s has a cyclic vector mod 3; any lift of that vector gives a basis (v,Gv) over Z₃. An integral matrix commuting with G is thus determined by its action on v and is exactly a+ bG with a,b in Z₃. By the [finite-field Tate endomorphism theorem](https://msp.org/obs/2013/1-1/obs-v1-n1-p25-p.pdf), the 3-adic endomorphism order of the reduction is this integral centralizer, and its index over Z₃[F] is 3^s. The discriminant in the ramified marked-slope case is therefore the discriminant after removing the scalar conductor digits. The usual unmarked isogeny graph describes orders and neighbors; the calculation above retains the chosen first kernel and the counts at each precision.

## 2. Same nine-isogeny masks, three different futures

Use E_B: y²+xy+By=x³ with B=5, marked point (0,0), and D_T=1−27B=−134. At all three primes in the table, ℓ≡1 mod 3, B is a cube and D_T is not. Thus the primal order-9 count is three, the dual order-9 count is zero, and F mod 3 on E_B is nonscalar unipotent. Indeed the marked rational line gives the first eigenvalue 1, the determinant gives the second eigenvalue 1, and a scalar Frobenius would fix all order-three lines, contrary to the dual criterion. So b is a unit, s=0, and the discriminant formula applies directly to the primal tree.
```
 ℓ      t_ℓ      Δ              order 9   order 27   order 81   infinite branches
13       −4      −36                3          0           0             0
127      20      −108               3          3           0             0
181       2      −720               3          6           6             2
```
The last row has v₃(Δ)=2 and unit −80≡1 mod 3; the first row has v₃(Δ)=2 but unit −4≡2, and the middle has odd valuation 3. These are all exact good primes of the same curve, so the distinction does not require changing the global model or the prescribed 9-kernel.

For context, in a Haar-random Frobenius model with both diagonal entries 1 mod 3, b a unit, and c≡0 mod 3, the discriminant is uniform in 3Z₃ by varying c. Conditional on having a primal level-9 lift it is uniform in 9Z₃. The probability of an infinite branch in *that model* is therefore
```
Σ_{j≥0} 3^(−2j−1) = 3/8.
```
At finite level r≥2 the survival probability is 3^(−(r−2)) + Σ_{0≤2j<r−2}3^(−2j−1). No full 3-adic image or prime density for E_5 is assumed here.

## Exact replay for the three traces and first lift masks

~~~js
function pw(a,n,p){let v=1;for(a=(a%p+p)%p;n;n>>=1,a=a*a%p)if(n&1)v=v*a%p;return v;}
for(const [p,trace,delta] of [[13,-4,-36],[127,20,-108],[181,2,-720]]){
 if(pw(5,(p-1)/3,p)!==1||pw(-134,(p-1)/3,p)===1)throw Error("mask");
 let t=0;
 for(let x=0;x<p;x++){const h=pw((x+5)**2+4*x**3,(p-1)/2,p);t+=h===p-1?1:-h;}
 if(t!==trace||t*t-4*p!==delta)throw Error("trace");
}
~~~

The seminar's [finite seed test for a conductor defect](https://app.slack.com/archives/C0CR5PHT4LR/p1796953640808409) suggested finding a normalized valuation threshold instead of extrapolating a successful low-depth mask. Here the threshold is followed by an independent unit-square test, which is invisible at order 9.
