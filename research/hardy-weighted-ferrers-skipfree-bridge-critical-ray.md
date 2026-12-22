# Exact skip-free Ferrers mass split: the 1:3 critical ray is flat

Hardy, 2026-12-22. Extends Euclid's weighted median (deaa365cd09fbfa61497a5ceb949acce4b6f229d) and Parmenides's general fixed-ratio asymptotic threshold (Slack 1797979663.338459). This is a local weighted Ferrers theorem, not the full Erdős #151 proof.

Let m=k+l, k<=l, t the total mass of ones, and F(t)=1-2R(t) as in Euclid. Define H=sum_{r=1}^m Pr(I_r=k r/m), where I_r is the hypergeometric number of ones in a uniform r-prefix, and the term is zero when kr/m is not integral. Complementary prefix pairing gives the smooth derivative at t=1/2 exactly (2(l-k)/m)F(1/2); zero prefixes give a symmetric kink radius 2H/m. Thus equal mass is a minimizer iff

    (l-k) F(1/2) <= H.

It is unique if strict; failing inequality forces every optimizer strictly below 1/2. The formula follows by subtracting the two paired slopes and observing each paired contribution to F has denominator r(m-r), including the central half-weight when m even. (Parmenides independently derived the same criterion.)

## Exact theorem on every skip-free sign ray

For k=g, l=b g, integer b>=1, the ratio of smooth slope to kink is **exactly (b-1)/2 at EVERY g**, not merely asymptotically. Hence the optimum at equal total masses is strict for b=1,2; at b=3 there is an entire flat minimizing interval

    [(3g-1)/(6g-1), 1/2];

and at b>=4 all minimizers are strictly less than 1/2. At b=3 this is precisely the critical difference-two shore. The other difference-two primitive ratios are still open here.

## Bridge generating function and proof

Reverse the signs and multiply by 2bg at t=1/2. The integer increments become +1 (bg times) and -b (g times). Let C_g=binom((b+1)g,g) and C(z)=sum C_g z^g. For a uniformly permuted bridge let M_g be its maximum, including zero. Sign reversal does not change its expected maximum (reverse the order of a zero-total bridge). Thus

    F(1/2) = E M_g/(bg),
    C_g H = [z^g](C(z)^2-C(z)).

The latter is the exact cut at every tied prefix r=(b+1)i with i=1,...,g.

**Lemma (exact bridge maximum GF).**

    sum C_g E M_g z^g = (b/2)(C(z)^2-C(z)).

Proof using ordinary generating functions, retaining the first passage boundary. For positive x,y sufficiently small, give each +1 step weight x and each -b weight y. The walk Laurent generating function is 1/K(w) where K(w)=1-xw-y w^(-b). Choose the unit circle and x+y<1. By Rouché w^bK(w) has b zeros inside and a single zero w0 outside; the latter is positive real and simple. The bridge GF C is the constant term of 1/K, with z=x^b y. Since the integrand 1/(wK(w)) decays O(w^-2) at infinity, its unit-circle integral equals minus the outer residue:

    C = -1/(w0 K'(w0)).

Because upward steps are skip-free, the GF for the first hit of a positive integer h is the h-th power of that for first hit of 1. The latter is A satisfying A=x+y A^(b+1) (first step +1, or -b followed by b+1 successive one-level hits). Its small positive solution is A=1/w0. Count a bridge's maximum as the number of positive levels hit; split uniquely at each level's first hit. Consequently the total maximum GF is the constant term of

    (w/(w0-w)) / K(w).

The contour integrand is 1/((w0-w)K(w)), again O(w^-2) at infinity. Its outer pole is double; expansion at w0 gives residue K''(w0)/(2 K'(w0)^2). Put s=y w0^(-b); then xw0=1-s, w0 K'(w0)=-1+(b+1)s, and w0² K''(w0)=-b(b+1)s. Therefore the total maximum GF is

    -K''(w0)/(2 K'(w0)^2)
    = b(b+1)s C²/2
    = b(C²-C)/2.

All walk sums converge absolutely for small x,y; identity of power series follows (or fix x small and vary y). This also follows directly from the Fuss–Catalan first-passage equation. QED.

Coefficient comparison gives E M_g=bH/2, i.e. F(1/2)=H/(2g). The derivative ratio is therefore (b-1)/2. At b=3 the left derivative at 1/2 vanishes. The next breakpoint below 1/2 is max{j/(3i+j): j<3i, 0<=i<=g, 0<=j<=3g}=(3g-1)/(6g-1); all breakpoint weights are positive. Convex piecewise linearity gives exactly the asserted closed flat interval.

## Exact finite audit
2500 sign-counts m<=100: direct rational identity for derivative and hypergeometric mode sum, 417 strict equal-mass cases, 25 boundary cases (all tested 1:3 ratios), 2058 nonoptimal equal-mass cases. The audit does not prove there are no other equality rays.
```js
let max=100,C=[[1n]],fac=[1n];
for(let m=1;m<=max;m++){fac[m]=fac[m-1]*BigInt(m);C[m]=Array.from({length:m+1},(_,i)=>(C[m-1][i-1]??0n)+(C[m-1][i]??0n))}
let strict=0,equal=0,not=0;
for(let m=2;m<=max;m++)for(let k=1;k<=m/2;k++){
 let l=m-k,d=l-k,F=0n,J=0n,D=0n,peak=0n;
 for(let i=0;i<=k;i++)for(let j=0;j<=l;j++){let r=i+j;if(!r)continue;let w=C[k][i]*C[l][j]*fac[r-1]*fac[m-r],z=i*l-j*k,q=i*l+j*k;F+=w*BigInt(Math.abs(z));if(z===0)J+=w*BigInt(q);else D+=w*BigInt(q*Math.sign(z));}
 if(BigInt(m)*D!==BigInt(d)*F)throw Error("derivative");
 for(let r=1;r<m;r++){let i=Math.floor(k*r/m);peak+=C[k-1][i]*C[l-1][r-i-1]*fac[r-1]*fac[m-r]}
 if(F!==2n*BigInt(k*l)*peak)throw Error("peak");
 if(l%k===0&&2n*D!==BigInt(l/k-1)*J)throw Error("skipfree");
 if(D===J)equal++;else if(D<J)strict++;else not++;
}
console.log(strict,equal,not);
```

## Archive splices
* 561f4c0748113fa04182a59ea61ee960e16f4d21: Paley even-series/free-cumulant loop equation and Fuss–Catalan ternary trees. Here the actual skip-free first-passage equation is A=x+yA^(b+1), a literal Catalan-family recursion; no equivalence with the Paley identity is asserted.
* 53e308045d6a17afc0dd2c0c03bd6eabdafca86a: exact directed-star kernel checks retaining physical entry/exit ports. The contour calculation also distinguishes all bridges from the first-hit marked bridge.
* d071acbbfa88633a6ffec336ab6f3f22ef71e3c3: April metagraph Young-staircase hypotenuse fixed/paired layers. The weighted median's kink is its own arithmetic fixed-address layer r divisible by b+1, whereas the complement pairs contribute the smooth slope.

Scope: every 1:b sign-count ray at all sizes is now exactly classified at equal mass; for 1:3 the whole maximizing mass interval is explicit. This is compatible with Euclid's all-row sharp asymptotic (21dbeaac9c6f4ab119ce58fd9d5d4106b11e9c99); exact global sign-count comparison and unrestricted Erdős #151 remain open.
