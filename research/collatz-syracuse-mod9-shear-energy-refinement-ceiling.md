# The named mod-9 zero rails sharpen the Syracuse pair-energy pressure, and finer copies alone cannot improve it

Let ν_z be the stationary law on Z₃^× of F_e(u)=(3u+1)/2^e with p_e=(1−z)z^(e−1), and ν_n its residue mass function at depth n, extended by zero on nonunits. This concerns the inverse-bank pressure of [the finite Haar gap](https://github.com/eliottcassidy2000/math/commit/8db68ae5a2adee72b882f10a9b7bb4a92ac4adad), not forward convergence or a random model of an integer orbit. At z=2/3 we obtain the exact upper bound

    E_n(0) ≤ λ E_(n−1)(0),  λ<1041/1000,  λ≈1.040824888754,     n≥3

for E_n(t)=3^n Σ_u ν_n(u)ν_n(S_t(u)), S_t(u)=4^t u+(4^t−1)/3. An important accompanying negative result is that all refinements of the same zero-source relations and Cauchy–Schwarz cannot lower this particular λ.

## Derive shear energy and exact zero-profile identities

For the collision of F_e(u), F_f(v) at depth n, e−f must be even. After removing a common factor 2, the residual relation is v=S_t(u) modulo 3^(n−1) with t=(f−e)/2 (the sign convention is harmless since E_n(−t)=E_n(t)). Summing the two independent geometric exponents, whose difference d has probability [(1−z)/(1+z)]z^|d|, gives
    
    E_n(0)=3(1−z)/(1+z) Σ_(t∈Z) z^(2|t|) E_(n−1)(t).

This is the exact marked multiple-clock mechanism. Separately, the [geometric shift-resolvent formula](https://github.com/eliottcassidy2000/math/commit/8db68ae5a2adee72b882f10a9b7bb4a92ac4adad) implies probability recurrence

    ν_n(w) = z ν_n(2w) + (1−z) q_n(2w),

where q_n is the pushforward of ν_(n−1) by u→1+3u. Hence q_n(2w) vanishes for all w≡1 mod3 and also for w≡5 mod9 (then 2w≡1 mod9 and u divisible by 3). In these cases the ratio equality ν_n(w)=zν_n(2w) holds at every n≥2.

For a residue r modulo 9 write x_r=(3^n Σ_(u≡r) ν_n(u)^2)^(1/2). The named energy norms have two literal free coordinates, x₂=a and x₈=b, and

    (x₂,x₁,x₅,x₇)=(1,z,z²,z³)a,
    (x₈,x₄)=(1,z)b.

The full norm E_n(0)=D_a a²+D_b b², with D_a=1+z²+z⁴+z⁶, D_b=1+z². For a shear S_t the class r maps bijectively to S_t(r) mod9, so Cauchy–Schwarz on each **named** class gives E_n(t)≤Σ_r x_r x_{S_t(r)}, zeroing nonunits. This joint named bound is stronger than the product of global norms.

## The 2×2 matrix at z=2/3

S_t mod9 has period 9 (4 has order 9 modulo27). Fold the symmetric geometric difference law by t mod9. With p=z² and C=3(1−z)/(1+z), the class coefficients are

    W₀=C(1+p^9)/(1−p^9),
    W_t=C(p^t+p^(9−t))/(1−p^9), 1≤t≤8.

Consequently E_(n+1)(0)≤ (a,b) B (a,b)^T, where B is the sum over residues weighted by W_t. All matrix entries are nonnegative rationals. At z=2/3 the exact coefficients are

    D_a=1261/729, D_b=13/9,
    B_aa=4300823995/2687985081,
    B_ab=B_ba=2613312/11061667,
    B_bb=40646827/33185001.

With normalized vector (√D_a a,√D_b b), the symmetric matrix is D^(−1/2) B D^(−1/2). Its trace and determinant are respectively

    t=100124286/56472721,
    d=476028012800691/624682434285907.

Its largest eigenvalue λ is (t+sqrt(t²−4d))/2. Exact rational substitution verifies 1041/1000>t/2 and (1041/1000)^2−t(1041/1000)+d>0, hence λ<1041/1000. These fractions arise from the nine named shear residues; no numerical Perron assumption is needed. For comparison, retaining only mod3 gives 21/19 at z=2/3: t≡0 mod3 preserves both classes, whereas t≡1 or2 permits just one cross-class, with E(t)/E(0)≤z/(1+z²). The new two-coordinate bank is an exact improvement upon that one-step L² bound.

## All refinements of the same local equalities have the same optimal relaxed coefficient

At any depth k≥2 consider arbitrary nonnegative column norm vectors indexed by units mod3^k, zero outside, constrained only by their exact ratios x_w=z x_(2w) when w≡1 mod3 or 5 mod9. Use Cauchy–Schwarz for each shear at this fine resolution, with the same folded geometric weights. Coarsen the vector to mod9 by taking the Euclidean norm inside each mod9 class. The ratio conditions descend exactly, since multiplication by two bijects the fibers. For each shear, apply Cauchy again inside each coarse fiber. Thus the fine quadratic objective is at most the coarse objective, preserving the denominator Σ x_w².

Conversely, lift any coarse vector by distributing each norm uniformly over its 3^(k−2) fine cells, i.e. divide it by √(3^(k−2)). All exact ratio conditions hold; each shear bijects the equal-size fibers and attains equality in the preceding Cauchy step. The folded fine and coarse geometric weights agree by summation. Therefore the generalized Rayleigh maximum is *exactly* the same λ at every higher k, not merely approximately equal in a finite scan. In particular retaining more digits but only these zero relations is not enough to contract the energy.

This saturation is a relaxation statement: the maximizing vector need not arise from the stationary probability. To obtain full min-entropy dimension one needs finer **nonzero** source constraints or higher-order moment control, not a naked refinement of the same flat ratio bank.

## Exact rational replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);let g=gcd(a,b);return[a/g,b/g]};
const add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),
mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]),sub=(x,y)=>add(x,[-y[0],y[1]]),
div=(x,y)=>F(x[0]*y[1],x[1]*y[0]),z=F(2,3),one=F(1),zero=F(0),
pow=(x,k)=>{let r=one;for(let n=0;n<k;n++)r=mul(r,x);return r},fmt=x=>x.join("/");
let V=new Map([[2,[0,one]],[1,[0,z]],[5,[0,pow(z,2)]],[7,[0,pow(z,3)]],[8,[1,one]],[4,[1,z]]]),
D=[zero,zero],B=[[zero,zero],[zero,zero]],C=F(3,5),P=9,den=sub(one,pow(z,2*P)),p=1;
for(let [_,[i,a]] of V)D[i]=add(D[i],mul(a,a));
for(let t=0;t<P;t++){
 let c=mul(C,div(t===0?add(one,pow(z,2*P)):add(pow(z,2*t),pow(z,2*(P-t))),den));
 for(let [u,[i,a]] of V){let v=(p*u+(p-1)/3)%9;if(V.has(v)){let [j,b]=V.get(v);B[i][j]=add(B[i][j],mul(c,mul(a,b)))}}
 p=p*4%27;
}
let u=div(B[0][0],D[0]),v=div(B[1][1],D[1]),w=div(mul(B[0][1],B[0][1]),mul(D[0],D[1])),
trace=add(u,v),det=sub(mul(u,v),w),L=F(1041,1000);
if(fmt(trace)!=="100124286/56472721"||fmt(det)!=="476028012800691/624682434285907"||
sub(mul(F(2),L),trace)[0]<=0n||add(sub(mul(L,L),mul(trace,L)),det)[0]<=0n)throw Error("matrix bound");
```

The [one-exception run ledger](https://github.com/eliottcassidy2000/each-problem/commit/1eac3652730afa057330ea2c6a75799c13db4807) and [finite depth ten refill sidecar](https://github.com/eliottcassidy2000/each-problem/commit/6fe06717b089ab08413429f5eeecad05e7647872) address a different physical issue. The two-coordinate pressure calculation above concerns exact stationary probabilities; it does not prove any physical refill frequencies. It is a sharper L² estimate, not an L∞ control or a proof of ordinary Collatz.
