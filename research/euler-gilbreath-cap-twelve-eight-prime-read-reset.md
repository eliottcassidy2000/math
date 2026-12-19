# After the cap-twelve reset, eight named prime residues give the exact integer cell

Use the [certified cap-twelve binary reset](https://github.com/eliottcassidy2000/math/blob/0d65bac76dbbb13a574d1401cec9ddf4b7a56a4a/research/gilbreath-gap-twelve-unrestricted-binary-reset-depth-68.md), starting above 67. For any surviving cell at depth $d\ge68$ of the half-gap triangle, the exact **integer** cell is computable directly from the primes in its cone, without reading the intervening gaps.

Write the consecutive odd primes as $P_i$, $b_i=(P_i-1)/2\bmod2$, and let $S$ advance the index. The top half-gap parity is $b_i+b_{i+1}$ in $\mathbb F_2$. Absolute difference is ordinary subtraction modulo two, so at depth $d$ the parity is
$$
((1+S)^{d+1}b)_i
=\bigoplus_{j\subseteq_{\rm bit} d+1} b_{i+j}.
$$
The binary reset identifies that parity with the integer value, not merely a residue. The factorization into named submasks follows from $(1+S)^{2^k}=1+S^{2^k}$. It applies when every gap in the dependency cone is at most 12.

In particular at depth 68, $d+1=69=64+4+1$, so the only named offsets needed are
$$
0,1,4,5,64,65,68,69.
$$
These are a literal three-direction Boolean cube, with strides $1,4,64$. The same stride set is admissible in the [Rule 126 Gray-cube comparison](https://github.com/eliottcassidy2000/math/blob/d46d8461640822df70dc1528d6269084eef7b77b/research/rule126-gray-time-cubes-independent-bit-spectrum.md) because its bit indices $0,2,6$ are nonadjacent. The two roles differ: Gilbreath XORs the marked corners, whereas Rule 126 asks whether all of them can be simultaneously live.

The first deeper depth for a two-endpoint formula in this Boolean model is **127**, since $d+1$ must be a power of two. At depth $2^k-1\ge68$ the cell is 1 iff the two named endpoint primes have different residues mod 4. More generally the read count from the displayed formula is $2^{\operatorname{popcount}(d+1)}$ and cannot be lowered on unrestricted binary inputs; changing any one submask entry alone changes the answer. No lower bound on the number of reads for actual prime inputs is asserted. This does not reach cones with large gaps or the prime-2 boundary.
