# The minimum two-cut product energy is a perfect-coloring test

In the [two-cut expansion argument](https://github.com/eliottcassidy2000/math/blob/3a63e7721aaf91ff1e754fd88f809908b94e686b/research/moore57-complementary-factors-uniform-expansion.md), assume Moore-57 exists, write B=A+8I, and take any sign vector z (including the product of shore signs). Exactly one of the following holds:

* z^T B z=50, and up to sign z is a perfect two-coloring with cells of sizes 1650,1600 and neighbor quotient [[25,32],[33,24]].
* z^T B z≥54.

Indeed, the previous proof gives z^T B z≥50. It is 65·3250−4|δ_G(z)|, so is 2 modulo 4. Equality forces equality in each step of 3250≤||Bz||²≤65z^TBz. The second equality removes the eigenvalue-15 part of z; the first says the entries of Bz all have absolute value 1. Thus Bz is constant, either 1 or −1. Take the plus choice. Summing yields sum(z)=50; writing Az=1−8z gives exactly the neighbor counts in the table. Conversely the table gives Bz=1 and energy 50.

In particular if the graph has no such equitable partition, the same complementary-cover proof raises its expansion coefficient to (35+54/3250)/8: its charge inequalities are unchanged. Even without excluding the partition, a pair of cuts that violates that higher coefficient on both factors must have a product sign vector realizing the displayed equitable partition. This is a reduction to a named finite structure, not a proof that the partition or graph is impossible.
