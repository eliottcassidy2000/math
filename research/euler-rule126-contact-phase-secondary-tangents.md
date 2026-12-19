# Secondary tangents at the extrema of the Rule 126 contact phase

Let Q be the [sharp logarithmic correction phase](https://github.com/eliottcassidy2000/math/blob/de261d00da5c31b39e8f8ccebe3a8a5084c6e6df/research/rule126-sharp-logarithmic-contact-correction-range.md). Write m=21/32, q₀=Q(m), and η=log₂ρ. The unique minimum is itself a two-sided logarithmic contact: its deviations are Θ(h^η log(1/h)), and the reflected mantissa cancels in their ratio. For arbitrary h→0 from above,

    [Q(m+h)−q₀] / [Q(m−h)−q₀]
      = (1547+195√17)/646 + O(1/log(1/h)).

At the dyadic maximum q₁, expressed on the phase period [1/2,1], the two departures likewise have a uniform ratio:

    [q₁−Q(1/2+h)] / [q₁−Q(1−2h)]
      = ρ−1 + O(1/log(1/h)).

The factor 2 in the left displacement measures matching *relative* offsets under multiplication by two; without it, using the left-hand phase continuation near 1/2 gives the same formula. This extends the earlier contact analysis from the transport profile to its first logarithmic correction.

Use the two signed terminals JL, JH from the sharp-range note. Their prefixes are (Q−q₀)cZ and (q₁−Q)cZ, where Z denotes the positive cumulative measure. Let a be the indicator of {0,1,4,5,13,14} and b=Πa. For each of the following left/right cylinders the marked signed increment is a multiple of the listed vector, fixed by the final digit:

| Terminal | Side | Starting cylinder | Increment |
|---|---|---|---|
| JL | left of m | 1010011 | −(1258+558√17)a/359 |
| JL | right of m | 1010100 | (5876+1716√17)b/359 |
| JH | left of 1 | 11 | −(2+2√17)a |
| JH | right of 1/2 | 10000 | (18+2√17)b |

At dyadic depth n, the two relevant terminal vectors are consequently their listed increments times n plus fixed remainders. The Perron row is reflection invariant, so a evaluated on the last τ and b evaluated on the first τ give the same positive mass, uniformly bounded below for τ∈[1/2,1]. Remainders contribute O(ρ^(−n)) to a tail of that scale. The denominator cZ converges to its contact value with error O(h^γ), from the uniform mass bound of the carry model, so it does not affect the first ratio. For the second ratio the two denominators differ asymptotically by ρ, since Z(1/2)=Z(1)/ρ. This factor exactly cancels the ratio from measuring displacements at depths n and n−1. The quotient of drift weights at the maximum thus remains (18+2√17)/(2+2√17)=ρ−1.

Replay: insert into the sharp-range note's exact check, before the closing brace:
~~~js
const A0=a.map(x=>q(x)),B0=Z;
for(const [X,s,bit,direction,weight] of [
 [JL,"1010011",1,A0,q(-1258n,-558n,359n)],
 [JL,"1010100",0,B0,q(5876n,1716n,359n)],
 [JH,"11",1,A0,q(-2n,-2n)],
 [JH,"10000",0,B0,q(18n,2n)]
]){
 const w=tr(X,s),d=sub(Tq(w,bit),w);
 if(sub(d,direction.map(x=>mul(x,weight))).some(x=>sign(x))||
    sub(Tq(d,bit),d).some(x=>sign(x)))throw Error("secondary tangent");
}
~~~
This is a local result for the Rule 126 column measures, not a Rule 30 prize.
