# The leading defect has an exact renewal law in the fair binary model

Use the [deterministic defect transport](https://github.com/eliottcassidy2000/math/blob/0f3d0457c0851eaf6b925d05648af1e2b6ec50c4/research/gilbreath-row174-defect-transport-and-rise-clock.md). A leftmost defect of height h dies on its h-th upward transition of the unperturbed binary diagonal. Here is the exact reference distribution for that clock, and a deterministic test identifying what would have to be proved for actual primes.

Fix a right endpoint j in a one-sided infinite binary row extending indefinitely to its left; write B_r for the endpoint bit after r difference steps, which is XOR on the binary row. Pascal gives B_r=Σ_{k=0}^r (r choose k) b_{j−k} mod 2. The coefficient of b_{j−r} is one. Therefore the map from any finite input block (b_j,...,b_{j−r}) to (B_0,...,B_r) is a triangular binary bijection. With iid fair input, conditional on any specified initial diagonal history through row r, all future diagonal bits are iid fair. This assertion is for a named diagonal, not joint independence of neighboring diagonals or after conditioning on arbitrary off-diagonal information.

If the starting bit at row r is epsilon and the leading defect has height h, hold that state fixed and sample fresh fair continuation of the named diagonal. Then the number T of further rows required for the h-th rise is a sum of **2h−1+epsilon independent geometric(1/2)** waiting times, each with values 1,2,...: start by waiting for a one if epsilon=0, or by waiting for zero then one if epsilon=1, alternating thereafter. In particular, with k=2h−1+epsilon,

    E T = 2k,
    P(T=s)=C(s−1,k−1)·2^(-s),  s>=k,
    P(T>s)=P(Bin(s,1/2)<k).

The generating function is (z/(2−z))^k. This is a fair-input benchmark, not a claim about the prime data or about conditioning on a defect chosen adaptively from the full array.

There is also an exact deterministic finite-prefix counterpart. If a leftmost defect of height h persists for s more rows, the s fresh parity inputs, for a fixed initial history, must be one of exactly Σ_{q=0}^{k−1} C(s,q) words. Indeed a binary temporal word corresponds bijectively to its toggle pattern from the initial bit; the toggles alternate between rises and falls, so the h-th rise occurs at toggle k. The triangular Pascal map pulls this Hamming ball back bijectively to a concrete subset of parity inputs. Thus a parity constraint that forces a minimum Hamming distance k in these *named toggle coordinates* certifies death, without bounding every deviation in an absolute-difference cone. A long zero-toggle word is always algebraically possible, since the Pascal map is invertible; parity transport by itself cannot force the prime clock to advance.

Finally, if every named diagonal on a deterministic infinite binary background has infinitely many rises, any nonnegative defect field confined initially to diagonal indices j>=J eventually disappears at each fixed diagonal. Induct on j: the predecessor eventually vanishes forever; then the defect at j pays only for its own rises and eventually reaches zero. Countable intersection gives this local conclusion almost surely in the fair binary model. This does not imply a common finite time for an infinite array, certify the initial binary seed, or prove a rise condition for primes.
