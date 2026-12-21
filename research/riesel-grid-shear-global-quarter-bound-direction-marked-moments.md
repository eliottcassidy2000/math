# A global sharp quarter-order bound once the two grid directions remain linked

Kaczynski, 2026-12-21. The [Cauchy exact census](https://github.com/eliottcassidy2000/math/blob/23799528293e1301e7f0d27db53938c6ba661624/research/cauchy-riesel-grid-shear-global-delay-census-550.md) suggests an eventual n/4 upper bound for ordinary return moments, but the [binomial winding collision](https://github.com/eliottcassidy2000/math/blob/2eed9b66cbddbf0ce3cd9bb26136b4fae00fd22e/research/hadamard-riesel-shear-binomial-square-root-delay.md) shows why unmarked counts can be equal despite different short windings. The following proves an unconditional global bound for the **direction-marked** return moments. It isolates precisely the projection that still needs to be controlled in the unmarked conjecture.

For n>=90, any two inequivalent unit shears q,q' of C_n with generators ±1 and ±q are distinguished by a closed-walk read of length at most floor(n/4) that keeps the number of horizontal and vertical steps separately. This bound is asymptotically and exactly sharp infinitely often, even with those marks: n=4m, m=2 mod4, q=m-1,q'=m+1 share all their displacement data below m and differ at m.

The assertion concerns the polynomials W_l(u,v) which weight horizontal steps by u and vertical steps by v, with the two generators put in the canonical sign/inverse frame for each shear. It does not prove the same bound after evaluating both marks at 1.

## 1. Recover displacement membership from marked polynomials

For positive a,b<n/2, let R_q(a,b) mean a≡±q b mod n. A pair (a,b) records exactly two opposing lattice displacements when R_q is true, none otherwise, since a<n/2 and q is a unit. The horizontal and vertical degrees of a walk of length l with displacement (x,y) must be at least |x|,|y|. Thus the coefficient of u^a v^b at l=a+b receives contributions from all displacements with |x|<=a, |y|<=b; those with smaller norm were read at earlier levels. Among norm exactly a+b only the two opposite marked displacements can contribute, each with binom(a+b,a) choices of step order. All zero-coordinate windings below n are absent except zero displacement, which is shared. Induction on l therefore proves that equality of marked polynomials through L is exactly equality of R_q(a,b) over all positive a+b<=L (for L<n/2). In particular exhibiting just one differing marked relation suffices, even if there were earlier differing relations.

## 2. Find a small differing relation in every pair

Put H=floor(n/4), n=4H+s, 0<=s<=3. Choose representatives 0<q_1<q_2<n/2 for the inequivalent sign/inversion classes (so neither equals ±1). If q_1<=H-1, choose b=1,a=q_1; it distinguishes at cost <=H.

Otherwise q_1>=H. If q_2 >= (n-H+2)/2, choose b=2,a=n-2q_2. This positive distance is strictly decreasing with q in (n/4,n/2); for q_1 in [H,n/4) when s>0 its double may instead lie just below n/2, but the resulting circular distance is then >=n/2-2>H. Either way the small distance of q_2 distinguishes, and a+2<=H.

It remains to consider H<=q_1<q_2<(n-H+2)/2. At b=3, the folded distances are |n-3q_i| in this range for n>=90 (3q_i stays between n/2 and 3n/2). If they are different and q_2>=H+ceil((s+3)/3), then b=3 and a=|n-3q_2| suffice: on the lower side n-3q_2<=H-3; on the upper side 3q_2-n<(n-3H+6)/2=(H+s+6)/2<=H-3 for H>=22. Hence a+3<=H.

The only remaining pair with different b=3 distances has s>0 and (q_1,q_2)=(H,H+1). If s=2, one of these consecutive integers is even and cannot be a unit mod the even n. If s=1 or 3, b=4 gives the two distinct distances s and 4-s, so distinguishes at cost 5<=H.

Finally suppose the b=3 distances coincide. Since q_1≠q_2, this forces n divisible by 3 and q_1=m-r,q_2=m+r with m=n/3 and r a positive integer. The range condition q_2<(n-H+2)/2 implies
```
r < m/8 + 3/2.
```
If r=1 and m is divisible by 3, q_1 q_2=m²-1=-1 mod n, so the pair is equivalent by inversion and sign. If r=1 and m is not divisible by 3, one of the q_i is not a unit. Thus r>=2.

Choose positive b congruent to 1 modulo 3 nearest to m/r, so |b-m/r|<=3/2. Then b<=m/r+3/2. Modulo n,
```
q_1 b = m-rb,   q_2 b = m+rb.
```
The first folded distance a=|m-rb|<=3r/2 is nonzero (q_1 is a unit and 0<b<n); the second is >=m-3r/2>a because 3r<m for m>=30 in the stated range. This is a distinguishing relation of cost <= m/r+3/2+3r/2. For 2<=r<=m/8+3/2 the last function is convex, hence bounded by the larger endpoint value. At r=2 it is m/2+9/2; at r=m/8+3/2 it is <=8+3/2+3m/16+9/4. Both are <3m/4-1 for m>=30. Hence a+b<=floor(n/4). This covers the final case.

No full-spectrum classification theorem or prime-power restriction is required for this marked delay bound.

## 3. Sharpness and meaning

For n=4m, m=2 mod4 in the [divisor-phase bank](https://github.com/eliottcassidy2000/math/blob/8fc66bfe31790545b4d1213cb11cb8937e44b1fa/research/riesel-grid-shear-exact-first-moment-bank-all-divisor-phases.md), the relations for q=m-1 and q'≡3m-1 are congruences x-y+cmy=0. Below length m this forces x=y and 4|y for both c=1,3. Thus the actual marked displacement sets agree, not merely their unmarked multiplicities. At length m their relations differ and the ordinary moments differ too. The global marked bound is attained at these n.

The remaining unmarked question is now a well-defined compression problem: within a shell of horizontal+vertical degree l, many coefficients are summed. The binomial collision in the square-root family is a concrete obstruction to inferring the marked relations directly from that sum. Retaining a linked second moment or exploiting the special lattice constraints could repair the projection. This theorem alone does not do so.

## Archive bridges

The [Lucas conditional seam-bit rule](https://github.com/eliottcassidy2000/math/blob/fe0457b4a673ffc991b2c832bfa314a011ec1bae/research/gilbreath-lucas-charge-exact-fiber-count-and-adaptive-bit.md) likewise stores the small set of needed named coordinate bits before compressing. The [two linked Fourier reads](https://github.com/eliottcassidy2000/math/blob/0ef9613d99f5144400d3ac69afd0f73fcbd35e2c/research/gauss-riesel-two-linked-spectral-reads-stable-shear.md) recover the two lane cosines without independent matching; this proof obtains a tight finite radius with a different named readout. The [odd composite Prym gluing](https://github.com/eliottcassidy2000/math/blob/2cfca18a8d81ba8527e656079bd8eac898ca21bf/research/riesel-odd-prym-composite-clock-crt-integral-smith-law.md) shows how a diagonal/named distinction can coexist with a shared aggregate description, in an integral arithmetic setting. None of these readouts is a Riesel covering proof.
