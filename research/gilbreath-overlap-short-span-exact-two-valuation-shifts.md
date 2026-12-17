# Short admissible overlap at every selected dyadic precision

The [maximal-overlap construction](https://github.com/eliottcassidy2000/math/blob/4aae3828dd828b30e397e149210be68c5b35006b/research/gilbreath-maximal-overlap-five-gap-first-drop-controls.md) has an optimal two shared gaps. The span can be substantially shortened without changing the overlap or losing admissibility. For q=2^s with s≥5 and s≡1 or 2 mod 4, take this eight-gap half-gap tape, then multiply it by 3:
```
(1,2,q+5,1,2,5,q+1,2).
```
The first and fourth starts give the two five-gap windows. Before scaling their unsigned left edges are (1,1,q+2,q+1,1) and (1,1,2,q−9,1), with positive first drops at depths 3 and 4. The valuation triangle agrees exactly; before scaling its rows are (0,1,0,0,1), (0,0,2,0), (1,0,0), (0,1), (0). The two variable top positions differ by exactly q. The first two and last gaps and the sums agree.

The nine prefix sums before scaling and converting from half-gaps are (0,1,3,q+8,q+9,q+11,q+16,2q+17,2q+19). Full offsets multiply this list by 6, automatically passing 2 and 3. For q≡2 or 4 mod 5 the list occupies three or four residues respectively. At 7, as q runs through the six nonzero residues, the occupancy counts are 5,6,6,6,5,3. Larger primes exceed nine. Thus the full joint physical span is **12q+114**.

## Why the unscaled leading span coefficient is sharp

In any tape of exact maximal overlap with these anchors and sums, the windows are (a,b,c,a,b) and (a,b,c+δ,a−δ,b). If the first drops occur at depth at least 2, then |b−a|≥a and positivity makes b≥2a. If δ>0 and 2^s divides δ, positivity requires a≥q+1, and the total half-span 2a+3b+2c is at least 8q+10. If δ<0 it requires c≥q+1 and the same total is at least 2q+10. Therefore the unscaled leading coefficient 2 of the new tape (2q+19) is best possible, with additive slack at most nine for unscaled positive integer tapes. This is not a sharp lower bound for *admissible* scaled tapes and does not assert prime occurrence. Multiplication by 3 is enough for the displayed construction; its purpose is arithmetic, not the unsigned first-drop test itself.

The shorter window is found by switching which of the two shared boundary values grows with q, keeping b=2a in the unscaled tape. This is the same marked-data strategy as the [overlap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): optimize placement before paying for the prime filters.
