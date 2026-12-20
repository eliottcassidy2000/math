# Separation needs only half the universal log threshold just above a dyadic seam

In [the growing-omission Gaussian comparison](https://github.com/eliottcassidy2000/math/blob/bff447a87481a6ff1ffce147e59ecc9f10cff51b/research/gilbreath-strong-signal-growing-omissions-overlap.md), let Q=2H and j=H+r with 1≤r≤√Q. Thus Q is the least dyadic chart for j. Put x=λ/(4Q). Then the actual overlap is asymptotic to the sum of the weighted individual Gaussian overlaps whenever

    x ≥ (1/2) log Q − O(1).

This halves the earlier sufficient log threshold uniformly in this seam band. It is not a claim that the threshold is necessary.

For the prefix monomial flip code C(Q,j), split the Boolean cube by its highest bit. The first H monomials give an arbitrary word u on both halves. The next r give a prefix word v on the second half only. Thus the codewords are exactly (u,u+v), with u arbitrary and v∈C(H,r). The unnormalized weight enumerator obeys the exact recursion

    W_C(Q,j)(z) = (1+z²)^H W_C(H,r)(2z/(1+z²)).

Every named position with v=0 contributes either 0 or 2 to the weight, whereas a position with v=1 contributes 1 in either choice of u. The smaller prefix only depends on the low bits of the next dyadic size P≥r; each smaller word repeats H/P times. Hence

    0≤ W_C(H,r)(y)−1 ≤ (2^r−1) y^(H/P),     0≤y≤1.

Set z=e^(−x) and y=2z/(1+z²). In the stated regime, Hz²=O(1), r≤√Q, and H/P≥√Q/4, so the second factor differs from one by at most exp(−Ω(√Q log Q)). The first factor stays bounded. The relative Gaussian overlap error is at most O((W_C(Q,j)(e^(−x))−1)/√x), by the tail sum in the prior comparison. It therefore tends to zero.

Below the seam, j=H itself lives on its smaller chart. Just above the seam the larger chart appears but its newly activated flip patterns have large support: until the marked small prefix is wide enough, the leading overlap error comes from paired positions, not arbitrary single sites. This statement concerns the Gaussian model, not actual prime data.
