# Overlapping Rule 90 cones beat the three-read tree bound

[Euler's theorem](https://github.com/eliottcassidy2000/math/blob/073efc6cec095ddd6f9076d6489229dadce98312/research/euler-broadcast-three-read-no-feedback.md) says that three adaptive leaf reads never beat a fixed triple in a sign-symmetric broadcast tree. This does not transfer to overlapping parity cones: three reads can help even when all four candidate observations have equal stand-alone reliability, and the masks can be literal Rule 90 cells. They are archival queries, not chronological streaming queries.

Start Rule 90 in sign coordinates, with a fair root sign R at site 0 and independent signs of mean ρ at all the other initial sites. At any spacetime address (t,j), the sign is the product from initial sites j−t+2s, for submasks s of t. Retain the four named cells
```
A=(3,1), B=(5,3), Z=(3,3), W=(3,−3).
```
Each includes site 0 and exactly three noise sites. In half-index coordinates after removing site 0 the noise sets are respectively
```
{−1,1,2}, {−1,3,4}, {1,2,3}, {−3,−2,−1}.
```
Thus the union uses exactly seven independent noise bits and all the observation channels are sign-flip symmetric. The residual XOR weight in triples ABZ, ABW, AZW, BZW is respectively 1,7,3,5. Read A,B, then Z on agreement and W on disagreement. For sqrt((sqrt(5)−1)/2)<ρ<1, its gain over the best fixed triple is
```
(2ρ³−ρ−ρ⁷)/4 > 0.
```
At ρ=4/5 this is exactly 279/78125; fixed success is 9/10 and adaptive success is 141183/156250.

## Score and sharp seven-noise lower bound

For any triple of root-odd output signs with common root correlation b and odd triple coefficient d, the Bayes gain over 1/2 equals [max(2b,b+d)+|b−d|]/4, by summing the two first-pair outcome types. This simplifies to max(2b,2d)/4. With first two reads fixed and two possible last queries, agreement selects the larger bucket max(2b,b+d); disagreement selects the larger |b−d|. First-leaf sign cannot affect which second leaf is best, by root-flip symmetry. For the stated masks b=ρ³, d is ρ on ABZ and ρ⁷ on ABW. The gain above follows, and the other two fixed triples give no larger score.

More generally, let every mask have the same noise weight w, and let the noise signs be independent with the same mean 0<ρ<1. If strict feedback gain occurs with at most three reads, agreement and disagreement must use different third masks. For some first two masks their symmetric difference D has size 2k. The two third choices have overlap sizes i,j with D and XOR weights w+2k−2i, w+2k−2j. Strict gain requires one triple coefficient to exceed b (so i≥k+1), and the other to lie below b and pull their sum below 2b. The arithmetic-geometric mean implies the two XOR weights must sum to more than 2w. Hence i+j<2k and j≤k−2. The smaller-overlap mask needs at least w−j sites outside D. Therefore the full noise universe has size at least 2k+w−j≥w+k+2≥2k+3≥7. Equal-weight three-read feedback cannot help with fewer than seven noise sites. Our four named Rule 90 cells attain that lower bound.

This is a statement about a biased independent entrance model for overlapping parity observations. It does not assert biased independence, or any transfer of this decision advantage, for the actual consecutive-prime gaps in Gilbreath's triangle. It isolates the exact tree hypothesis that breaks when overlapping read cones replace leaf paths.
