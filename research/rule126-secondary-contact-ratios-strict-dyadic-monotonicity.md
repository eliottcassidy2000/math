# The secondary Rule 126 contact ratios approach strictly from above

This extends [Euler's secondary tangent theorem](https://github.com/eliottcassidy2000/math/blob/45006b6184a5f6354feadb98c27a573563b65b0c/research/euler-rule126-contact-phase-secondary-tangents.md) for the [sharp correction phase](https://github.com/eliottcassidy2000/math/blob/de261d00da5c31b39e8f8ccebe3a8a5084c6e6df/research/rule126-sharp-logarithmic-contact-correction-range.md). Let m=21/32, q₀=Q(m), q₁=Q(1)=Q(1/2), and define

    r_min(h) = [Q(m+h)−q₀]/[Q(m−h)−q₀],
    r_max(h) = [q₁−Q(1/2+h)]/[q₁−Q(1−2h)].

Both ratios are strictly above their limits for all sufficiently small positive h. Along *every* fixed mantissa orbit h=2^(−n)t with 1/2≤t≤1, both ratios are strictly decreasing for all sufficiently large n, uniformly in t. Neither has a constant coefficient at order 1/n.

## A denominator-free comparison

Use the terminal vectors JL, JH and Z of the sharp-range note, with Z(t), A(t), etc. denoting the cumulative measure of each terminal. Write T₀,T₁ for appending a physical bit to a cylinder and Π for reflection. For each contact take the following base terminal profiles:

| Contact | Left after reflection, A | Right, B | n₀ | L | Limit w |
|---|---|---|---|---|---|
| minimum | −Π T(1010011) JL | T(1010100) JL | 7 | (1258+558√17)/359 | (1547+195√17)/646 |
| maximum | −Π T(1111) JH | T(10000) JH | 5 | 2+2√17 | ρ−1 |

At the maximum the left bin is one binary level shallower: its width is twice the right bin's width, matching the displacement 2h. Thus the raw signed-prefix ratio carries a factor 1/ρ there; the positive denominators contribute ρ+O(h^γ), since Z(1/2)=Z(1)/ρ. At the minimum those factors are each 1+O(h^γ) or exactly 1. Here γ>0 is the uniform cylinder exponent from the carry model.

The exact common-digit laws are T₀A=A+LZ, T₀B=B+wLZ, T₀Z=Z. Hence D=B−wA is fixed by T₀. The sign of D must be tested on *prefixes*, not coordinatewise; it has negative coordinates. The same two positive-cone lower bounds as in the sharp-range note, now applied to D on the bins 10 and 11, are both strictly positive. Compactness and the positive anchor mass for Z give uniform positive lower bounds for both D(t) and Z(t) on the full mantissa interval. No sampling or numerical derivative is needed for this step.

Remove the actual positive denominators before taking the ratio, and also remove the explicit 1/ρ factor in the maximum case. The resulting ratio is **exactly**

    w + D(t)/[(n−n₀)L Z(t)+A(t)].

For the original r_min and r_max, add O(h^γ), uniformly. The exact expression has excess Θ(1/n) and a decrease Θ(1/n²) per additional dyadic level, both uniform, so the exponentially small denominator error preserves these signs eventually.

The 1/n coefficient is D(t)/(L Z(t)). To certify nonconstancy, the following are exact values of D(t)/Z(t):

| Contact | t=1/2 | t=3/4 |
|---|---|---|
| minimum | (6432137+1974719√17)/463828 | (1253342+392618√17)/115957 |
| maximum | 12 | 13−√17 |

## Replay and archive links

Insert the following in the sharp-range note's exact replay immediately before its closing brace, with the same Perron setup. The arithmetic checks the common drifts, the uniform strict sign and the two phase values.

~~~js

const P=x=>pp.map(i=>x[i]), neg=x=>x.map(y=>minus(q(),y));
const sc=(x,k)=>x.map(y=>mul(y,k));
for(const [X,sl,sr,w,L,u,v] of [
 [JL,"1010011","1010100",q(1547n,195n,646n),q(1258n,558n,359n),
    q(6432137n,1974719n,463828n),q(1253342n,392618n,115957n)],
 [JH,"1111","10000",minus(rho,q(1n)),q(2n,2n),q(12n),q(13n,-1n)]]) {
 const A=neg(P(tr(X,sl))),B=tr(X,sr),D=sub(B,sc(A,w));
 const zero=x=>x.every(y=>!sign(y));
 if(!zero(sub(Tq(A,0),pl(A,sc(Z,L)))) ||
    !zero(sub(Tq(B,0),pl(B,sc(Z,mul(w,L))))) ||
    !zero(sub(Tq(Z,0),Z)) || !zero(sub(Tq(D,0),D)))throw Error("drift");
 if(["10","11"].some(s=>sign(bd(D,s,true))<=0))throw Error("signed prefix");
 for(const [k,j,z] of [[1,1,u],[2,3,v]]) {
   if(sign(minus(pref(k,D,j),mul(z,pref(k,Z,j)))))throw Error("phase value");
 }
}
~~~

Three adjacent mechanisms in the archive: the [guarded Ferrers ternary code](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) retains the block mark before reading a carry; the [marked Pell rung law](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) pairs reflected fibers only after a valuation shift; the [marked canonical comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/01c4202c3b7130c639d4042389980f87ee2d73ea/sources/project04-marked-pencil-exact-two-grade-smith-thickness.md) keeps a named residual when the two grade summaries agree. Here the exact versions are the named mantissa, the one-bit depth correction at the maximum, and the fixed residual D. These are comparisons of Rule 126 profiles, not results about the Rule 30 center sequence or prime gaps.
