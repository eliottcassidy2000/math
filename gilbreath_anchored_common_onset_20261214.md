# The anchored prime array cannot hand off at a bounded common depth across nearby orders

This turns [the physical parity screen](https://github.com/eliottcassidy2000/math/commit/9fcb585b6c260352a0c11a5aeff6eccbcff4e4e4) and [Euler's Pascal padding criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/9efc5714bea0d06f9c358b56825a6bbd5bea7c4a) into an unconditional constraint on actual prime prefixes. The relevant closure is equality of the two boundary drivers at *every remaining depth*, not the value of the leading Gilbreath apex. This results in a restriction on a proof strategy, not a disproof of Gilbreath.

Let b_i be the parity of the consecutive prime half-gap tape beginning at any fixed odd prime (in particular 3). Write D for adjacent difference, reduced modulo 2 when applied to bits. Say a prefix of n gaps has common onset at most r if at every depth at least r in that finite triangle the two physical edge drivers are equal. This implies the same property mod 2; mod 2 it is equivalent to D^r of the prefix being a palindrome, by invertibility of the boundary Pascal transform.

## Exact neighboring-order obstruction

Suppose the prefixes of lengths n and n+d both have common onset at most r<n. The shorter and longer rows at depth r are palindromic mod 2, and the shorter is still a prefix of the longer. Two palindromic prefixes of lengths m and m+d make the longer one d-periodic: compose the two reversals to obtain x_i=x_(i+d) for 0≤i<m. Thus the finite mismatch tape

    c_i = b_i + b_(i+d) mod 2, for 0≤i<n

satisfies D^r c=0. For P the least power of 2 ≥max(1,r), D^P c=0 if n>P because D^P=(1+S)^P=1+S^P. Consequently c is P-periodic through its length (this is vacuous when P≥n, where the conclusions below hold directly).

Suppose c is not identically zero and the longer raw parity prefix has a constant run of length L>d. The run produces a block of L−d consecutive zeros in c. A P-periodic nonzero word cannot contain P consecutive zeros. Thus

    P > L−d;
    r > the largest power of 2 not exceeding L−d.

The same test uses either constant bit, not just zeros. This is a quantitative, deterministic lower bound in terms of a named witness in the original prime tape. It is a necessary condition; common onset can be later.

**For actual primes.** [Shiu's theorem](https://doi.org/10.1112/S0024610799007863) gives arbitrarily long consecutive prime strings in a residue class mod 4, hence arbitrary zero runs in b. There are also infinitely many ones, since both odd residue classes occur infinitely often, so the word is not eventually periodic. For each fixed d an initial mismatch c_i=1 is eventually included, and the maximum constant-run length L tends to infinity. The depth at which both n and n+d can have a common suffix therefore tends to infinity. For any fixed depth r, if the collection of eligible orders is infinite, its successive gaps tend to infinity, so it has density zero. This holds for true integer equality because that implies the parity test.

## Exact parity onset and anchored census

For one prefix of length n put H_i=b_i+b_(n−1−i). D commutes with reversal on bits, so the least depth at which palindrome symmetry starts is one past the last nonzero bit of the left-boundary Pascal transform of H (or zero if H is already zero). This follows by applying the invertible boundary transform to D^r H. The included [replay](https://github.com/eliottcassidy2000/math/commit/f2ca84b80f77554cb5e66dd3cb08dfac85480894) computes this transform via subset XOR in O(n log n). A separate prefix-function pass extracts every parity-palindromic prefix of the actual tape through the prime bound.

Among 1,270,605 half-gaps from 3 through primes ≤20,000,000, the *only* fully parity-common prefix lengths are 1,2,9 (last primes 5,7,31). Literal equality holds only for 1 and 2. For widths 1,000,000 and 1,000,001 the first parity-common depths are 999,999 and 1,000,000, respectively, so only the final single driver is eligible. At widths 1,048,576 and 1,048,577, the corresponding possible suffix lengths are 1 and 3. These are finite computations, not a statement that no larger fully common prefixes exist.

## What the fair clock can and cannot model

For n iid fair adjacent drivers as in the [two-rail fair law](https://github.com/eliottcassidy2000/math/commit/f66e711fc6eaa1d5b9d47f8f2aba102e0ed8e5ba), the parity screen has acceptance probability 2^(−floor(n/2)): the inverse Pascal transform is a bijection and there are 2^ceil(n/2) palindromic raw bit words. Conditional on this parity screen (not on physical integer lift), the first ceil(n/2) driver parities are still iid fair and the rest are determined by them. Indeed raw prefix bits of that length determine the whole palindrome, and the triangular Pascal transform is invertible on that prefix. Thus Shannon's fair clock keeps its exact law up to that horizon, but independence of the continuation and actual applicability to prime gaps do not follow.

**Archive transfers.** The [Zsigmondy marked clocks](https://github.com/eliottcassidy2000/math/commit/c56400831a61f1c0b3bd98d9996842f88302f24b) motivate extracting a true period from two transports rather than comparing single snapshots. The [weighted tournament Newton polygon](https://github.com/eliottcassidy2000/math/commit/e6926ed81c3a442c463b0f0a62ae85da5a754bfe) distinguishes a prime-power spacing from the total displacement; here the dyadic kernel sets the obstruction threshold. The [hypergeometric score-syndrome session](https://github.com/eliottcassidy2000/math/commit/fe2b9b250bb45008c7d9d2570e4f202f08493d8d) suggests keeping the full binary syndrome rather than a score; here the last nonzero Pascal read decides the exact parity onset.
