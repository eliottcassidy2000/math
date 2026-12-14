# Both parities in every logarithmic-logarithmic shallow prime row

There is an absolute c>0 with the following property. For any fixed epsilon>0 and all sufficiently large X, take the normalized consecutive prime gaps on the primes in [X,3X]. In **every** absolute-difference row of depth 0≤t≤c log log X, keeping only cells whose input cones lie inside [X,3X], there are at least X^(5/12−epsilon) odd cells and at least that many even cells. In particular, no such row can consist of multiples of an even number over that full value window.

This is an unconditional arithmetic constraint on the actual prime array. It is a growing-depth horizontal-window result, different from [odd mass on the right antidiagonal](https://github.com/eliottcassidy2000/math/blob/34883f3ccd04a9ab1f7975617e852689b7b9403a/research/fermat_gilbreath_actual_antidiagonal_odd_count_diverges_20261214.md). It does **not** bound deep magnitudes; odd {0,d} obstructions are not excluded by the even-multiple statement. It does not cover the large shallow depths or smaller local widths in [Chase–Hunter–Tao's inverse theorem](https://arxiv.org/abs/2607.08712).

## 1. Many runs force many dyadic residue faults

Fix θ>7/12 with θ<1. Order odd primes p_i and write b_i=(p_i−1)/2 mod 2. If P is a power of two with P≤c₀ log log X for a sufficiently small absolute c₀, [Maynard's consecutive-prime run theorem, Thm. 3.3 and proof (6.26)](https://arxiv.org/pdf/1405.2593#page=11) gives X^(1−o(1)) start indices with p_i∈[X,2X+O(log X)], each followed by a block b_i,…,b_(i+P−1) of a single color in a prime-value span O(log X). We use the localized count in the proof before replacing it by an initial-segment estimate: the sifted intervals are [4n,4n+O(log X)] with n∈[X/4,X/2]. The tower-type loss exp(exp(O(P))) and the logarithm from the prime count are X^o(1) for small enough c₀, uniformly in the stipulated P-range.

For any one start, the fixed-modulus short-interval prime number theorem gives an opposite-color prime within O(X^θ) in value after the block. This is the q=4 case of [Timofeev's estimate as recorded in (6.28) of Maynard's paper](https://arxiv.org/pdf/1405.2593#page=11): take the interval length x^θ, choose a smaller fixed epsilon in (6.28), and use the prime number theorem in short intervals for the total count. Equivalently it follows from the short-interval arithmetic progression estimates discussed by [Koukoulopoulos](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf).

If that opposite prime has index j, there must be some i≤k≤j−P with b_k≠b_(k+P): otherwise moving forward by P along each residue class propagates the common initial color all the way through j. Every such witness k lies at prime value O(X^θ) from its assigned start, so receives at most O(X^θ) starts even with the trivial integer count. Consequently there are X^(1−θ−o(1)) distinct positions k where (Δ^P b)_k=1, where Δ=1+S is binary difference and Δ^P=1+S^P. Each witness uses a full prime cone from k to k+P in [X,3X].

## 2. Transfer each dyadic fault to a shallow bicolor boundary

Let y_t be the binary reduction of the depth-t normalized gap row. At every depth (including t=0) we have Δy_t=Δ^(t+2)b: the normalized gap is b_i+b_(i+1)+1 modulo two, and the extra Δ kills the constant. Set P to the next power of two at least t+2. If c is sufficiently small P lies in the previous range. Thus
    
    Δ^P b = Δ^(P−t−2)(Δ y_t).

Each nonzero dyadic fault forces at least one transition y_t(j)≠y_t(j+1) within its cone. Each transition can serve at most P fault positions, and every such transition has both a zero and a one endpoint. Each cell is used by at most two distinct transitions, so the number of cells of each color is at least the fault count divided by 2P. With θ chosen sufficiently close to 7/12, this gives the stated X^(5/12−epsilon) lower bound (decrease internal epsilon to absorb P and the o(1)).

## Three archived method transfers

- [Exact Rule 90 decimation](https://github.com/eliottcassidy2000/math/commit/033c2f27d7f1377bd5edf2ab517ed70c90e537c3): the dyadic power of a nearest-neighbor difference is a two-site observable. Here it transports a prime residue fault up from a growing-depth row.
- [Coherent Frobenius walks at every stride and phase](https://github.com/eliottcassidy2000/math/blob/9b24dfa38e0133e127743fb1f854046fa2759b9f/research/projective_frobenius_coherent_walk_all_divisible_strides_and_phases.md): a whole phased grid can be controlled by one stride check. Here a single monochromatic block of P endings fills every phase until a residue fault.
- [Crown completion thresholds and local-vs-global alignment](https://github.com/eliottcassidy2000/math/blob/75e0036ef1e8585593b146a45a2dffc820a3ae14/research/erdos600_crown_sharp_completion_threshold_all_caps_20261214.md): individual certificates are localized but their overlaps must be charged. Here charging by the largest possible prime-value interval yields the quantitative count rather than just finding one parity change.
