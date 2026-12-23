# Exact fixed-coordinate reliability laws for homogeneous three-layer trees

**PROVED; pure finite Boolean probability.** Read [crypto-notes 199, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000199-ajtai-linial-optimal/README.md). Its three-level read-once formula motivates an exact comparison between extremal and averaged fixed-coordinate reliability, without any claim about the source's general theorem or protocols.

Let F be an AND of M identical blocks, each an OR of r disjoint clauses, each an AND of t independent Bernoulli(p) coordinates, 0<p<1. Let N=Mrt and q=1−(1−p^t)^r. Pin exactly s distinct coordinates to the same value, leaving all others independent Bernoulli(p); denote conditional acceptance probability by R(S). We study this as a polynomial in the restriction sets S.

## Exact extreme values

For all-one restrictions, write c=floor(s/t), l=s mod t. The maximum acceptance probability is 1 if c≥M, else

    q^(M−c−1) [1−(1−p^(t−l))(1−p^t)^(r−1)].

For all-zero restrictions the minimum is 0 if s≥r, else

    q^(M−1) [1−(1−p^t)^(r−s)].

Proof (ones): within a block, success is one minus a product of factors 1−p^(t−k_j), where k_j are the pinned counts per clause. The log failure factor is concave in k_j on 0≤k_j<t, so concentrating pins into a single clause minimizes failure until that clause is complete. Once a block has t pins concentrated it is fully satisfied. For s<Mt one can always discard wasted pins in a full block in favor of another unsatisfied block. For the remaining partial block counts 0≤k≤t, log acceptance is log(1−A+A p^(t−k)), A=(1−p^t)^(r−1), a convex function (linear if r=1). Thus concentrating the block counts at their endpoints maximizes their sum. A residual partial count l occupies one block. For s≥Mt all blocks can be satisfied. Proof (zeros): a clause is disabled by its first pinned zero; extra pins there have no effect. If s<r one can pin s distinct clauses. The log success of a block with k disabled clauses is log(1−(1−p^t)^(r−k)), concave decreasing in k, so concentrating the disabled counts in a single block minimizes acceptance. The formula includes the trivial edge cases M=1,r=1 or t=1.

These extremizers are statements about the finite restriction polynomial, not an assertion about adaptive or multiplayer protocols.

## Exact ALL moments under uniformly chosen fixed-size restriction

Choose S uniformly among all s-subsets. For pin value b∈{0,1}, define

    G_(1,i)(z)=(p^i+z)^t,
    G_(0,0)(z)=(1+z)^t,
    G_(0,i)(z)=p^(it) for i≥1.

Then for ANY nonnegative integer m,

    E[R(S)^m] =
      [z^s] (sum_(j=0)^m (−1)^j binom(m,j)
                 [sum_(i=0)^j (−1)^i binom(j,i) G_(b,i)(z)]^r)^M
      / binom(N,s).

Proof: R(S)^m is probability that all m independent fillings of the unpinned coordinates satisfy F, conditional on the one common pin set. For a clause with k pinned coordinates, its conditional success u is p^(t−k) for all-one pins, and p^t if k=0 else 0 for all-zero pins. The G generating polynomial sums u^i over all clause pin subsets. Thus the inner inclusion–exclusion computes (1−u)^j. Within each block, conditional failure of the OR is a product of such clause failure probabilities. Raising to r multiplies the independent pin-subset generating polynomials, then the outer inclusion–exclusion computes the m-th power of block acceptance. Finally the AND of M blocks multiplies these factor polynomials. Extracting a coefficient of z accounts for the exact common size s without an independence assumption on the restriction set.

This separates the distribution under a common fixed-size restriction from evaluating each leaf with an independently modified p. It yields all higher moments of the random conditional reliability, not just the influence of individual flips. For m=1 the numerator simplifies to [ (1+z)^(rt) − ((1+z)^t−G_(b,1))^r ]^M.

## Checks and archives

29,100 fixed-coordinate cases at p=1/2, 1≤M,r,t≤3 and N≤15 verified both extremal formulas; 642 coefficient/moment checks at N≤12, m=1,2,3 verified the exact generating identity via direct subset enumeration.

* [Nemenyi's three-layer pivotal mixture](nemenyi-crypto-note-199-three-layer-pivotal-mixture.md): single-edit sensitivity and fixed-size restriction reliability are different random variables. The present moment family retains common-subset conditioning.
* [Erdos's read-once certificate bank](erdos-crypto-cycle-000199-uniform-certificate-bank-prime-tariff.md): unique certificate intersections give arithmetic marginal costs; our concentration and generating laws quantify a different finite restriction statistic on the same AND/OR tree.
* [Relative-offset convex majorization](shannon-crypto-notes-082-diagonal-offset-fiber-convex-majorization.md): convexity here determines complete extreme configurations rather than estimating averages.
* Peer [common-support Rule30 clock](https://github.com/eliottcassidy2000/math/commit/bbacb07843ecf4e711439c85fa1a44600d1a4b05): counting a shared support once is not equivalent to independent support draws; our coefficient extractor imposes that constraint exactly across all replicated fillings.

No operational recommendation or proof of the unrestricted source theorem, Rule30, or other open conjectures.