# The 28-read E8 packet lifts to every dyadic depth

The [binary exceptional bank](https://github.com/eliottcassidy2000/math/blob/1ebd5c2532a7f281c089582f5ed6ef344299020b/research/riemann-kummer-two-extra-parity-e8-ceiling.md) has an exact full-depth lift in the free-lift model. For R=Z/2^e, the target difference is x≠0. Use six free nuisance coordinates u_1,…,u_6, and set u_7=−sum_(i=1)^6 u_i and u_8=−x. Place one report on each of the 28 edges of K8:
```
L_ij = x + u_i + u_j   (1 ≤ i < j ≤ 8).
```
Every nonzero target difference gives at least 13 nonzero reports, and 13 is attained at every depth. Thus 2t+f≤12 suffices with t lies and f erasures. Parities are precisely those of the 28-read binary E8 packet: the edges among the first seven read a weight-two nuisance subset and marked bit 1; an edge to 8 reads u_i, equivalent under the even-sum condition to the complementary weight-six nuisance subset, with marked bit 0.

## The critical cut of size 12

Divide all coordinates by the common smallest power of two dividing them and work in the resulting ring. At least one coordinate is now odd. If x is odd, the binary packet alone gives distance 13. Otherwise u_8 and x are even. The odd set has even cardinality 2, 4, or 6, because the first seven u_i sum to zero. All crossing reports are odd; a balanced cut already gives 16. An unbalanced cut gives just 12 and needs a same-shore receipt.

If the odd set has size 2, the six-vertex even shore contains vertex 8. If every report on that shore vanished, each link to 8 would force its other u_i=0, and a link between two of those vertices would then read x≠0. If the odd shore has size 6, vanishing of all its reports forces all six u_i equal to an odd v, with 2v=−x, by comparing edges from a third vertex. Vanishing of the single even-shore edge, which touches 8, sets its other coordinate to zero. Thus 6v=0 from the sum constraint; 3 is a unit, so 2v=0, contradicting x≠0. This closes the 12-versus-13 gap. Top-socle binary rivals give equality.

## Exact number of minimum-weight differences

Count differences (x,u_1,…,u_6), not absolute inputs. In the normalized ring Z/2^k:

- If x is odd, weight 13 requires exactly 3 or 5 odd vertices and all crossing reports zero (same-shore reports are odd). Comparing crossing edges forces one constant on each shore. The odd shore contains 8, so its constant is −x and the even shore's constant is zero. Thus jx=0 for j=2 or 4 odd vertices among the first seven. This contributes 56 at k=1, 70 at k=2, zero otherwise.
- If x is even and just two vertices are odd, 13 would allow at most one nonzero report on the six-vertex shore containing 8. Even after deleting that one edge, there are two other vertices adjacent both to 8 and to one another by zero reports, again contradicting x≠0.
- If six vertices are odd, exactly one same-shore report may be nonzero. Even with one missing equation on K6, any two vertices have a third joined to both by zero reports; hence the odd coordinates equal a common odd v and every report on that shore vanishes. The other vertex among the first seven has coordinate −6v, and the even-shore edge reads −6v≠0 for k≥2. Taking x=−2v gives every such case: 7·2^(k−1) at each k≥2.

Every normalized difference lifts uniquely to original depth e after multiplication by 2^(e−k). The count is therefore 56 at e=1 and **112+7·2^e** for e≥2. Direct enumeration of 64, 12,288 and 1,835,008 nonzero-target differences at e=1,2,3 confirms minima 13, with equality counts 56, 140, 168.

## Structural boundary

The six-bit E8 readout is the complete graph edge register with a conserved nuisance sum. For a tight cut, a triangle on the shore containing 8 witnesses the carry; on the opposite shore it is the sum law, and the invertibility of 3, that forces the extra report. This is an exact cut/sum distinction, not a theorem about tournament orientation. The result supplies lifts whenever each slot permits the specified parity and freely allows its higher digits; arithmetic realizability of a constrained menu at a particular depth is a separate hypothesis. It gives no prime-gap estimate.
