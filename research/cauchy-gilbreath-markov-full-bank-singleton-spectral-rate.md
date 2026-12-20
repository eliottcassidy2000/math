# The singleton mask is spectrally slowest in a full dyadic Markov parity bank

Start from the [exact two-state bridge transfer](https://github.com/eliottcassidy2000/math/blob/a67bce08e8241744c5b35d166566a29aa961723a/research/cauchy-gilbreath-markov-bridge-terminal-exact-law.md), which evaluates each character of the Gilbreath parity bank. Use a two-state positive Markov chain with nontrivial eigenvalue 0<λ<1 and stationary sign mean r. On a dyadic row with B terminal reads, B itself dyadic, the B-bit period of a character can be any mask. Among nonconstant masks, the largest block spectral radius is attained by a singleton or its complement.

Specifically put

    T = λ+λ^(B−1)+r²(1−λ)(1−λ^(B−1)),
    Λ = [T+sqrt(T²−4λ^B)]/2.

For fixed B≥2 and row length n=BL increasing dyadically, the **worst endpoint slice** has exponential rate Λ per repetition L. The upper bound holds on each endpoint slice. The result is for the dependent Markov residue proxy, not for actual prime mod-4 colors.

## Grouping argument

A positive binary Markov matrix is reversible. After the common stationary diagonal similarity, the two possible transfer factors are symmetric matrices A and C=DAD, where D flips the negative residue coordinate. With λ>0 both factors are positive definite. Write

    A=λ I+(1−λ) uuᵀ,   C=λ I+(1−λ) vvᵀ,   v=Du,

with unit u,v satisfying uᵀv=r. Expand the trace of a length-B word in A,C over retained rank-one factors. Every coefficient is nonnegative. The trace of a nonempty retained cycle is r^j, where j is the (even) number of switches between u and v around that subsequence. For subsequences seeing both letters this is at most r², and for one-letter subsequences it is 1. Grouping all A's and all C's in contiguous cyclic runs therefore maximizes every term simultaneously at fixed letter counts: whenever both letters survive there are exactly two switches.

With counts a and B−a, the grouped trace is

    λ^a+λ^(B−a)+r²(1−λ^a)(1−λ^(B−a)).

Its only count-dependent term after simplification is (1−r²)(λ^a+λ^(B−a)), a convex function of a. On 1≤a≤B−1 this is largest at the two extremes. Every word has determinant λ^B and trace at least 2 λ^(B/2): this last inequality also follows directly from the nonnegative rank-one expansion by keeping the all-identity term and the homogeneous contributions, giving at least λ^a+λ^(B−a). The larger eigenvalue is therefore an increasing function of its trace, proving the claimed spectral maximum.

## From a block radius to a slice rate

The endpoint-conditioned character is a block-matrix entry at power L divided by the corresponding P^n transition entry. For fixed B the denominator stays bounded away from zero at large n. All nonconstant characters are bounded by O(L Λ^L) (allowing a repeated eigenvalue in a nonmaximizing block); Parseval on the apex slice then bounds its TV by the same rate up to factors depending on B and P. For the maximizing grouped block, the two eigenvalues are positive and distinct unless B=2 and r=0. In the distinct case at least one entry of the leading projector is nonzero and its corresponding endpoint slice has a character of magnitude Θ(Λ^L). In the exceptional case the grouped block is λ I after similarity, so a same-sign slice again has that rate. This certifies a worst-slice rate, without asserting every fixed endpoint pair has the same lower bound.

For B=2 this recovers the preceding explicit two-read calculation. The grouping step is not valid as an optimization over a **partial** bank without checking membership of the maximizing mask. In a proper Pascal terminal row space singletons are absent; a different rank-one-word comparison is needed there.
