# Any one omitted scan halves the trusted-base distance

The [trusted-base Pascal bank theorem](https://github.com/eliottcassidy2000/math/blob/e18c808c80ed192d669f6c0c14ee61d281ed4056/research/gauss-gilbreath-safe-bank-trusted-base-sharp-distance.md) gives distance 2b in a full varying lane of length L=2^b, and b after removing its last scan from every nonbase band. The position is not special: **removing any one common scan j₀ leaves exact distance b**, for every j₀ in [0,L). The base reports are still trusted; this does not protect corrupted base reports or describe whole-band erasure.

## Exact witness for each puncture

Keep the cited notation R(v,j)=Σ_(h⊆j) y_(v+h) in F₂, for v=2^a, a=0,…,b−1, with y_s=0 for s≥L. For the omitted position j₀ prescribe
```
y_s = [ j₀ is a binary submask of s ],   1≤s<L.
```
(The calculation never uses y₀.) Apply the subset Pascal transform to a column shifted down by v, with zero fill.

Let S denote downshift on length-L vectors (S w)_h=w_(h+1) with zero fill; let P be the subset Pascal transform. Since s↦s+v either inserts bit a or carries, derive the conjugate P S^v P by separating the bottom a bits from the others. Write h=vq+r with 0≤r<v. Downshift by v changes only q, and the Boolean Pascal transform factors as the tensor product of the transforms of its two digits. It is therefore enough to show the transform of a single downshift of a Pascal column has weight two and includes the original grade, on any dyadic length at least two.

Let that length be 2^c and the column grade be g. Set W_h=[g⊆h] for h<2^c and W_(2^c)=0. For every j<2^c the transformed shifted value is Σ_(h⊆j) W_(h+1). Use the integer binomial identity binom(h+1,g)=binom(h,g)+binom(h,g−1), with g−1 interpreted as zero when g=0. For h<2^c−1 it gives exactly W_(h+1). At h=2^c−1 the identity still gives binom(2^c,g), which is zero modulo two unless g=0. Thus truncation contributes one additional unit at j=2^c−1 exactly for g=0. Applying P twice to the other terms yields **e_g+e_(g−1)** for g>0, and **e_0+e_(2^c−1)** for g=0. Both have exactly two hits, one at g.

Restoring the bottom a bits shows that in band v every witness has exactly two hits, one at j₀ and a different one, irrespective of which bits of j₀ are set. Hence it has full weight 2b and punctured weight b. Conversely, every full band's weight is even. A common puncture deletes at most one hit per nonzero band, so it leaves at least half of the full weight and at least b in total. Together these give exactness. The argument applies on any nonempty varying block and extends to the whole trusted-base bank by disjointness of block report labels.

Thus with one common scan missing, floor((b−1)/2) arbitrary wrong nonbase reports can still be corrected, or b−1 erasures. The puncture is a structural missing location shared by the bands, not an additional arbitrary report fault.
