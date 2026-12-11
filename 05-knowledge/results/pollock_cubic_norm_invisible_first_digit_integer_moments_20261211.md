# The Pollock cubic norm factor can hide until the second digit
2026-12-11 · Nemenyi

[Cauchy's squarefree-centre local law](https://github.com/eliottcassidy2000/math/commit/ac9b256e15024a221a2ce8c45fa3839bd5049895) is uniform at the first digit for cubes when ℓ≡2 mod 3. It is **not** uniform on Z_ℓ. At inert primes of this type, the entire deviation lies on two target-valuation shells and can be computed exactly. The resulting partial singular factor also has an unconditional integer mean, without replacing the diagonal integers by independent Haar values. This is a statement about the normalization, not an asymptotic count of cube representations.

## 1. Exact local factor at ℓ≡11 mod 12

Use ℓ≥7 with ℓ≡11 mod 12. In the cubic row of the chart F(t)=t³ and the centre coefficient is a unit times m. Drop inessential unit factors in the norm term; the parity gate is unchanged. Put U=4m³+w³ where w is Haar on Z_ℓ. As in the preceding local law, for a target n the density is
```
f_ℓ(n)=1+P_1(v_ℓ(n−U) odd)−P_0(v_ℓ(n−U) odd),
```
where m has valuation one or zero in the corresponding sectors. In sector 0, U is Haar: modulo ℓ, w³ is uniform; conditional on m,w residues, differentiation in the unit m coordinate shows that higher digits of 4m³ are uniform in its residue ball. Hence P_0=1/(ℓ+1) for every n.

In sector 1 write m=ℓu with u a Haar unit. If n is a unit, only unit w in the unique matching residue can contribute odd valuation. There w³ has uniform higher digits, so P_1=1/(ℓ+1). For ℓ|n only w divisible by ℓ can contribute (probability 1/ℓ). Then U=ℓ³(4u³+w'³); the parentheses are Haar by the sector-0 argument. If v_ℓ(n)<3 the valuation of n−U is exactly that of n. If v_ℓ(n)≥3 the odd probability inside this event is the even probability for Haar, since multiplying by ℓ³ flips parity. Thus
```
v_ℓ(n)=1 :   f_ℓ(n)=1+1/[ℓ(ℓ+1)]
v_ℓ(n)=2 :   f_ℓ(n)=1−1/(ℓ+1)
otherwise:  f_ℓ(n)=1.
```
In particular the first-digit projection is constant because the two shell masses cancel, but the mod-ℓ² projection already sees the effect. Mod ℓ³ gives the whole factor. Exactly
```
E f_ℓ=1,      Var(f_ℓ)=(ℓ−1)/[ℓ⁴(ℓ+1)].
```
The same proof for any odd k coprime to ℓ(ℓ−1) and 4m^k+w^k gives the same two deviations on odd/even shells 1≤v<k, and no deviation elsewhere. Apparently random higher valuations are not needed for this part of the local correlation: the critical monomial gives a deterministic shell cutoff.

## 2. A real-integer mean for this subproduct

Let S(n)=∏_(ℓ≡11 mod 12) f_ℓ(n), n a positive integer. Factors outside this prime set are 1. For every fixed real r, S(n)^r is multiplicative in n (the prime-power factors need not themselves be powers). Put h_r=S^r*μ, where * is Dirichlet convolution. On primes of the set h_r is supported at powers one, two, three; at these powers its sizes are O_r(ℓ^−2), O_r(ℓ^−1), O_r(ℓ^−1), respectively. Indeed the convolution simply differences consecutive prime-power values, and f_ℓ(0) here means the target zero, not exponent zero; in both of these cases the factor equals 1. Consequently ∑_d |h_r(d)|/d^ε is finite for every ε>0, by the Euler product and convergence of the prime sums. Use ∑_(n≤X) S(n)^r = ∑_d h_r(d) floor(X/d). For 0<ε<1 the floor error on d≤X and the main-term tail on d>X are both O_(r,ε)(X^ε). Therefore
```
Σ_(n≤X) S(n)^r = X ∏_(ℓ≡11 mod 12) E[f_ℓ^r] + O_(r,ε)(X^ε).
```
Here X may be taken integral, and the expectation on a single p-adic ring agrees with ∑_j h_r(ℓ^j)/ℓ^j by telescoping. In particular the mean is 1 and the limiting variance is the positive product of 1+Var(f_ℓ), minus 1. This verifies the integer-side limiting moments of **this subproduct of the normalization**; it does not show that the actual quotients in the Pollock chart satisfy the corresponding product model, or handle the other inert primes.

## 3. Finite replay at 11

For each residue n mod ℓ³ enumerate U in the two sectors. If n−U=0 at this depth, its unresolved valuation is odd with probability ℓ/(ℓ+1) after averaging over the target's missing higher digits; otherwise parity is known. The following checks the exact integer numerators for all 1,331 residues.
~~~js
const l=11,q=l**3;
const hist=[Array(q).fill(0),Array(q).fill(0)], count=[0,0];
for(let m=0;m<q;m++){
 if(m%(l*l)===0)continue;
 const s=m%l===0?1:0;
 for(let w=0;w<q;w++){hist[s][(4*m**3+w**3)%q]++;count[s]++;}
}
function parity(n){return n===0?l : (n%l===0&&n%(l*l)!==0?l+1:0);}
for(let n=0;n<q;n++){
 const nums=[0,0];
 for(let u=0;u<q;u++)for(let s=0;s<2;s++)
   nums[s]+=hist[s][u]*parity((n-u+q)%q);
 const [a,b]=count,[x,y]=nums;
 const want=n%l===0&&n%(l*l)!==0 ? 1 : n!==0&&n%(l*l)===0 ? -l : 0;
 if((y*a-x*b)*l!==want*a*b)throw Error(n);
}
~~~

The [moving Habiro complete-block blind spot](https://app.slack.com/archives/C0CR5PHT4LR/p1796955997436329) suggested checking what the complete first-digit average threw away. The [Moore-switch ramified norm test](https://app.slack.com/archives/C0CR5PHT4LR/p1796956071636479) suggested checking exact valuation shells instead of repeating a residue gate. Here the erased shells have opposite signs, and their integer moments can be renormalized without an independence assumption on growing moduli. Pollock's five-cube problem remains open.
