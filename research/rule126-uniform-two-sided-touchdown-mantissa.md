# A uniform two-sided tangent at the Rule 126 amplitude contacts

[Euler's touchdown coefficients](https://github.com/eliottcassidy2000/math/blob/6963d4102ae08473265ed858f0957b0c18acdbda/research/euler-rule126-dyadic-touchdown-logarithmic-orders.md) give the order h^η log(1/h) at the dyadic equality points of the two boundary profiles. The right and left expansions in fact share **one reflected mantissa function**. Consequently the ratio of the two departures tends to **ρ−1** along *arbitrary* h down to zero, not merely dyadic h. (The two coefficient formulas there give this same ratio: (9+√17)/(1+√17) = ρ−1.)

Use the [strict phase comparison](https://github.com/eliottcassidy2000/math/blob/eca0539da2fca9b26410e2ace0083ed68db25610/research/rule126-inner-outer-collar-amplitudes-strict-phase-order.md) notation: F is the cumulative signed measure of D=Πr+ρl in the t-variable, t=32ε. Let η=log₂ρ. Let n satisfy 2^(−n−1)<h≤2^(−n) and put τ=2^n h, so 1/2<τ≤1. In the marked 17-state model define

    a = indicator of states {0,1,4,5,13,14},
    b = Π a,
    V(τ) = mass of [1−τ,1] for terminal a.

This mass uses the same normalized Perron row and cylinder rule as the column measures; it is not independently normalized to one. The two expansions at the first interior contact are

    F(1/2−h) = 2(ρ−1) n ρ^(−n) V(τ) + O(ρ^(−n)),
    F(1/2+h) = 2(ρ+3) n ρ^(−n) V(τ) + O(ρ^(−n)).

Both errors are uniform over τ∈[1/2,1]. Since V is bounded below by a positive constant there, the ratio is ρ−1+O(1/n), by (ρ−1)²=ρ+3. The same ratio and error order, with n measured relative to the contact scale, hold at every interior equality t=2^(−m) by the exact scale law F(t/2)=F(t)/ρ.

## The marked increment, not just its mass

Split D into its integer terminal components D=Πr+ρl. On the left seam cylinder 0111 the constant-digit-1 increments of the two components are 2a and −2a, respectively. On the right seam cylinder 100 the corresponding digit-0 increments are 6b and 2b. Each increment is fixed by the digit that adds it. Consequently the terminal vector at the level-n left seam is −2(ρ−1)na plus a fixed vector, and the right terminal is 2(ρ+3)nb plus a fixed vector. The difference between n and the starting seam depth is absorbed in the fixed vectors.

To evaluate at a nondyadic displacement h, restrict the left seam cylinder to its last τ of physical length, and the right seam cylinder to its first τ. Applying the carry operators to a terminal vector defines a finite signed measure in the rescaled cylinder. Fixed terminal remainders have bounded total variation, proving the uniform errors. Because the Perron row is Π-invariant and the digit operators are swapped by Π, b defines the reflection of a's measure. Thus the leading profile is the very same V in both formulas. Positivity of the one-cylinder mass of a gives the uniform lower bound for V on [1/2,1].

## Replay

Use the [unconstrained Perron calculation](https://github.com/eliottcassidy2000/math/blob/8db407e0181bb320db801e5160e7ad45837aa19a/research/rule126-bottleneck-column-transport-certified-limit.md) through its transition and normalization setup, stopping before `let U=[cross]`. Append the following finite increment checks.

~~~js
{
const pp=[0,5,6,7,8,1,2,3,4,15,16,13,14,11,12,9,10];
const X=cross.map((c,i)=>c-panel[i]+cross[pp[i]]-panel[pp[i]]);
const A=(x,s)=>[...s].reduce((v,b)=>T(v,+b),x),sub=(a,b)=>a.map((x,i)=>x-b[i]);
const left=A(X,"000"),right=pp.map(i=>A(X,"01011")[i]);
const a=S.map((_,i)=>[0,1,4,5,13,14].includes(i)?1n:0n), b=pp.map(i=>a[i]);
for(const [word,bit,m0,m1,w] of [["0111",1,2n,-2n,a],["100",0,6n,2n,b]]){
 const U=A(right,word),V=A(left,word),u=sub(T(U,bit),U),v=sub(T(V,bit),V);
 if(String(u)!==String(w.map(x=>m0*x))||String(v)!==String(w.map(x=>m1*x))||
    String(T(u,bit))!==String(u)||String(T(v,bit))!==String(v))
     throw Error("tangent drift");
}
if(sign(dot(T(a,1)))<=0n)throw Error("missing positive half-profile");
}

~~~

These are contact asymptotics for the public Rule 126 column law, not a Rule 30 prize.
