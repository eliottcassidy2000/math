# Exact fixed Fano read budgets for every number of errors

The [five-way wheel fiber](https://github.com/eliottcassidy2000/math/blob/5f53ff8ac803be876624ced9ce868a690bf20b24/research/shannon-gilbreath-five-way-fano-fault-mixed-reports.md) has binary addresses 0,1,2,3,4. Every nonzero vector in F₂³ occurs as a difference. Thus for a fixed bank of linear Boolean reports, pair distance at least d is exactly the requirement that the associated three-dimensional binary linear code have minimum distance at least d.

**All linear reports allowed.** The exact minimum length is
```
d + ceil(d/2) + ceil(d/4).
```
For completeness, take a nonzero minimum-weight codeword of weight D≥d. Puncture its support and quotient by its span. The quotient has dimension two: if another codeword vanishes outside that support, it and its sum with the chosen word cannot both have weight at least D. More generally the two weights sum to D plus twice their common residual weight, so the residual minimum is at least ceil(D/2). Repeat this argument in dimension two to obtain the displayed lower bound. For distances 1,2,3,4 take the three unit reports, their extension by the triple XOR, the simplex with one report deleted, and the full seven-report simplex respectively. Each full simplex adds four to every nonzero distance, proving sharpness for all d. Thus t lies cost exactly 7q+3 reads if t=2q, and 7q+6 if t=2q+1.

**Only separate coordinates plus the triple XOR.** The exact minimum length is 2d+[d odd]. If a,b,c count the separate bits and z counts the triple XOR, the six weight-one and weight-two differences impose
```
a+z,b+z,c+z,a+b,a+c,b+c ≥ d.
```
Summing gives total length at least 2d. Equality forces all four counts equal to d/2 and so is impossible for odd d. Set a=b=c=ceil(d/2), z=floor(d/2); the weight-three difference also passes. In particular t lies cost 4t+3 reads with this restricted mix.

These are fixed-bank budgets **with independent repetitions permitted**. They do not assume that a repeated physical observation supplies a fresh independent answer, and do not contradict the sharper no-reread or adaptive analysis for one error. They concern the abstract read register, not a prime oracle.
