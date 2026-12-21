# From a Tate-style communication obstruction to an exact Chan–Pak seam test

In [the Tate preprint](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/paper.pdf), §1.3 and §§2.3–2.6, a hypothetical nonalgebraic Tate class supplies high-order Brauer classes. Opposite twists give loss of sections and then a uniform gap between rank fractions for right and wrong guesses. Tensor powers make the *sum* of all wrong-guess errors small; three shears turn approximate addition into exchange. The contradiction (Lemma 2.12) is against approximating linear exchange by bounded products of local operations and block operators with subexponential block descriptions, even allowing a vanishing relative-rank error and Zariski closure. This is not an ordinary two-party rectangle-counting proof. In fact §2.5 explains exactly why the naive proof by fixing one input fails: a small-relative-rank error can erase the whole test subspace.

Here is a separate exact deterministic communication theorem for an actual tournament count, inspired by that distinction. Its input split, promise, output, and lower bound are all explicit.

## Chan–Pak collar: the marked carry costs exactly one bit

Use the [four-invariant terminal-bank score](https://github.com/eliottcassidy2000/math/blob/d8dce1e6ec9265d0e88d073e49526515b6b8dd52/research/hadamard-chan-pak-terminal-bank-four-invariants.md) and the [prefix/suffix formula](https://github.com/eliottcassidy2000/math/blob/8a7c982a1535799f380c63d4e20ad34775bd4515/research/hardy-chan-pak-terminal-bank-prefix-compiler-through-r15.md). Fix a public signature (h,g,C,D) and odd prime p not dividing h. Alice sees the prefix x and Bob sees the k-bit suffix y; Bob must output the Hamilton-cycle count modulo p. If b is the indicator that the first suffix bit is zero and W is the weighted sum of the remaining zero bits, write
     
    H(x,y) ≡ A(x)+B(y)+2hW x+2h b ceil(x/2) (mod p),
    A(x)=2hQ(x)+C·2^k x,
    B(y)=g+2hQ(y)+Cy+D(y mod 2).

The two local terms do not affect the character-matrix rank. For each fixed b, W independently takes every integer from 0 to 2^(k−1)−1. Let k satisfy 2^(k−1)≥p. Restrict Alice to any public interval of 2p consecutive valid prefixes (choose the prefix width with 2p possible leading-one prefixes). Keep the p suffixes W=0,…,p−1 for each b.

**The exact worst-case deterministic communication cost is ceil(log₂(2p)) bits**, even with interaction and Bob alone producing output. The count itself has only p possible outputs. Sending Alice's index in the public 2p-prefix interval gives the upper bound.

For the lower bound replace each entry H by ω^H for a primitive pth root of unity. The 2p prefixes represent distinct pairs (u,σ) where u=x mod p and σ=x mod 2. After removing the local row and column scalar factors, the row (u,σ), written across b=0 and b=1, is
     
    ( F_u, ω^(h(u+σ)) F_u ),   F_u(W)=ω^(2h uW).

The F_u are independent Fourier rows. For each u the two σ rows are independent since ω^h≠1; resolving in that Fourier basis separately in each half shows rank 2p. Every leaf of a deterministic binary protocol is a rectangle. With Bob outputting, the output may vary with Bob's input inside a leaf, but is independent of Alice's input inside it. The character matrix restricted to that rectangle (and extended by zeros) is therefore rank at most one. A depth-c protocol gives at most 2^c such summands. Thus c≥ceil(log₂(2p)).

For the fixed-no-carry restriction b=0 and any public interval of p consecutive prefixes, the same argument gives exactly ceil(log₂ p) bits. Turning on the carry choice doubles the character rank and adds one bit in these matched promises. For a tensor representation of the exact character table, the same rank calculation lower-bounds the product of wire dimensions cutting Alice from Bob. None of these exact arguments establishes the approximate exchange bound in the Tate paper's model.

## Proof burden for Chan–Pak

This rules out an undersized exact seam register for a public terminal signature. It is **not** a reduction from an absent Hamilton-count value to an impossible protocol: the rank jump above holds irrespective of whether any particular integer count is reached. To get such a proof one needs a coverage-specific implication, with a named decoder and its allowed inputs, from a missing value to a compression of the same promised count matrix (or a new, robust linear-operator reduction matched to the Tate model). In particular an inverse that sees the target integer globally is not automatically a low-communication protocol.
