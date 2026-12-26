# Positive unbounded integer offsets can hide one parity digit

2026-12-26. This resolves the positive unbounded-offset modeling question, not ordinary Collatz. There is a continuous map T: Z_2 -> Z_2 with literal even branch T(2x)=x and odd branch (3x+B(x))/2, where B(x) is a **positive odd ordinary integer for every odd 2-adic x**, unbounded, and continuous as a 2-adic function. T maps positive integers to positive integers. Every finite parity word is exactly Haar-fair, yet T is not Haar preserving. It is 4-Lipschitz, and its parity observer has exactly one extra input digit of lookahead.

## Construction

Write a=2^{v_2(x)} when x≠0, and a=0 at x=0. Let D erase the bit immediately after the first 1:
D(2^v(1+2b+4u))=2^v(1+2u), b in {0,1}; D(0)=0.
Let S insert a **one**, not a zero, at that position: S(y)=2y+2^{v_2(y)} for y≠0, S(0)=0.
Then DS=id, both preserve parity and commute with multiplication by 2. D is 2-Lipschitz and S is 1-Lipschitz. Conditional on the first 1 in a Haar bit stream, the remaining bits are fair and independent, so D preserves Haar. S has image A consisting of zero and those streams whose bit after their first 1 equals one, and S_*Haar equals normalized Haar on A (density 2 1_A).

Use the *affine* fair base C(x)=x/2 for even x, (3x+3)/2 for odd x. Multiplication by 3 conjugates the usual shortcut 3x+1 map to C over Z_2. Independently, conditional on either initial parity its output is Haar, since on the odd inputs x=1+2u the output is 3u+3. By induction every parity word of C is fair.

Define
- T(x)=x/2 if x even;
- T(x)=S(C(D(x))) if x odd.

For odd x=1+2b+4u, let y=(3x+9-6b)/4 in Z_2. This is C(D(x)). Define r(y)=2^{v_2(y)} when y≠0, r(0)=0. Then
```
T(x) = 2y + r(y) = (3x+B(x))/2
B(x) = 9 - 6b + 2r(y).
```
All B(x) are positive odd ordinary integers, minimum at least 3, even at y=0. This last detail is why the base constant is 3 rather than 1: with constant 1, the b=1 zero-output fiber would have offset -1. The function r is continuous including at zero, and locally constant away from zero. On each fixed b, y is an affine bijection of u in Z_2, so B is unbounded. Positive x implies y>0 and r(y)>0 and hence T(x)>0. In fact the offset is unbounded even on the positive integers (take b=1 and y=3 times an arbitrarily large power of two, yielding x=4 times that power minus 1). The composition gives the 4-Lipschitz bound on the odd branch and the literal even branch is 2-Lipschitz.

## Exact fair observation, biased state, and limiting law

For both parities, D T=C D and T S=S C. Thus T and C have the same parity words after applying D, and D preserves Haar. The itinerary of C is an isometric bijection of Z_2 onto binary tapes (both branch outputs are Haar and its first k bits depend only on x mod 2^k, making the finite map a permutation); write that observer Q_C. Then Q_T=Q_C D. Each k-bit word for T has exactly two preimages modulo 2^{k+1}; this is one hidden bit at every precision, not just a limiting word-frequency claim.

Write μ for Haar and ν=S_*μ=2 1_A μ. Since even inputs output μ and odd inputs output ν, T_*μ=(μ+ν)/2. In particular the residue probabilities of T(x) mod 4 are exactly (1/4,1/8,1/4,3/8), so T is not Haar preserving. From TS=SC and C_*μ=μ we obtain T_*ν=ν, and therefore for every h>=0
```
(T^h)_* μ = 2^{-h} μ + (1-2^{-h}) ν,
TV((T^h)_* μ, μ) = (1-2^{-h})/2.
```
The parity words remain Haar-fair at all times even as the physical state approaches a distribution at total variation distance 1/2 from Haar. Every nonzero trajectory enters the invariant section A after its first odd step. On A, T is exactly conjugate to C via D and S. None of these equalities transfers to a fixed offset 1, and they do not prove even generalized positive convergence.

## Offset size and scope

On odd Haar input, b is fair and independent of y (the odd-coordinate affine map is a Haar bijection). The offset takes values 9+2^{j+1} or 3+2^{j+1}, j>=0, with probability 2^{-j-2} for each of the two choices, adding masses if values coincide. The two exceptional y=0 values 3 and 9 have zero Haar probability. Thus the large-offset tail is of order 1/L at cutoff L. There are unbounded positive offsets, but no uniformly sublinear deterministic height bound: on appropriate positive powers of two the offset is comparable to x. Bounded *continuous integer* offsets are still covered by finite-table necessity. The boundary to test next is an unbounded offset with B(x)=o(x) on positive integers, or a uniform finite arithmetic range on an appropriate orbit family.

## Replay and provenance

Exact integer replay over 0<=x<65536 verifies DS=id, DT=CD, and TS=SC (196,608 equalities). For depths 1..13 every one of the 32,764 input residues across the tests gives exactly two lifts per word; the mod-4 output counts over the same 65536 input range are (16384,8192,16384,24576). These checks are ancillary to the all-depth proof.

- [Finite L33 matrix saturation](https://github.com/eliottcassidy2000/each-problem/commit/646c9c6279507ed28ccf5baf417ecbe509cb5035) and [causal threshold/bounded-offset proof and signed hidden-digit example](https://github.com/eliottcassidy2000/each-problem/commit/e96ca7aaa14563d6c9757c0560fa9331fd92a872): replace the binary shift on the erased chart by an affine odd branch and insert a one to make the physical coefficient 3 and offset positive.
- [Erdős #28 digit-memory barrier](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/research/erdos-28-digit-memory-barrier.md): equal observed word counts need not eliminate a retained boundary state.
- [Projective first-digit gluing](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/research/direction-gluing-first-digit-projective-divisible-sets.md) and [Pell clock delayed lift](https://github.com/eliottcassidy2000/math/blob/8cbe801a47a75d4252a65e59696523b2e9b30c7c/research/collatz-pell-square-clock-prime-powers-and-delayed-lifts.md): a named carrier, not only its reduced observer, needs comparison. Here an exact observer remains uniform while an invariant section becomes physically concentrated.
