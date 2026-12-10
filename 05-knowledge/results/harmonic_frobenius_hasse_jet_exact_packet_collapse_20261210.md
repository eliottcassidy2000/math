# Frobenius splits arbitrary marked jet charts into exact packets

At a good residue characteristic the [two-point Hasse ladder](https://github.com/eliottcassidy2000/math/commit/cb500824774c003f8204cd8d22d1b0d77324c3d8) gives distinct defect orders w,3w,... for equal jets. In equal characteristic p there is an exact, very different operation. A full p-power of jet multiplicity can be moved from the jet into the separation of the nodes. This works simultaneously at any number of nodes, not just a pair.

Let O be a discrete valuation ring of characteristic p>0, let a_1,...,a_t be distinct marked elements of O, and let the jet lengths be q r_i, where q=p^e is a common p-power. Put Y=X^q. The marked Hasse evaluation map at the original nodes is integrally equivalent to the direct sum of q copies of the Hasse evaluation map at the nodes a_i^q with lengths r_i. To see this, regard jets as reduction modulo (X-a_i)^(q r_i); this is exactly (X^q-a_i^q)^r_i in characteristic p. The polynomial algebra splits as an O[Y]-module:
```
O[X] = O[Y] direct-sum X O[Y] direct-sum ... direct-sum X^(q-1) O[Y].
```
The ideal of the simultaneous interpolation map is the monic product of the original jet powers, and each single-node ideal is pulled back from O[Y] as well. Thus the decomposition descends on the domain and on **every** labeled target, with the same q slots in the same frame. No perfection assumption on O is needed; this is a free module decomposition, not extraction of q-th roots.

All Smith valuations are therefore the reduced-chart valuations repeated q times. The transformed nodes satisfy v(a_i^q-a_j^q)=q v(a_i-a_j), so the marked gap is amplified by exactly q even though the number of jets per packet drops by q. For common multiplicities that are themselves q, one obtains q identical copies of the ordinary value interpolation map at the Frobenius nodes. In a same-residue Gaussian-style packet described by a valuation tree, this says to scale the tree heights by q and repeat the ordinary Smith profile q times. It does not transfer to characteristic zero merely because the nodes happen to reduce modulo p.

## A sharp converse for two equal jets

Take two nodes of gap valuation w>0 and equal jet length r. Write q=p^v_p(r) and r=qR. The first nonzero Smith valuation is exactly q w. Indeed, after separating the q copies, the original gap becomes q w and the reduced block has jet length R with p not dividing R. Its entry in the bottom row and first column is R times the new gap, and every entry is divisible by at least one copy of that gap. This proves the assertion without any good-prime bound on 2R-1. The original determinant valuation is r²w and there are r nonzero orders. Therefore they are all equal **if and only if r is a power of p**: if q<r then the first order q w is strictly below the mean r w; if q=r, each reduced packet is just the value map at two nodes and contributes one copy of r w.

Thus a flat budget and an odd ladder are both exact geometries, not competing convention choices: a full Frobenius block at a bad prime makes the budget flat, whereas coefficient minors in good characteristic retain the odd ladder. This computation matches the gluing-first idea of preserving a hidden overlap only in the chart where it is actually needed; it is not a lift of Frobenius to mixed characteristic or a construction of an absolute shtuka.
