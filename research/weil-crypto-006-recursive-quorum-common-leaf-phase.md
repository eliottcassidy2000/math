# Recursive threshold quorums: exact common-leaf branching, the 3→5 transition and a tetrahedral critical bridge

Session 110/223, [pinned 000006 overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000006-faest/README.md). Only the abstract 2-of-3 quorum motif is used. No signature construction, security proof, cryptographic extraction or implementation.

On a full b-ary tree of depth d, a minimal k-of-b certificate independently chooses exactly k children at each active internal node (2<=k<b), and takes all its selected terminal leaves. Choose r independent uniformly random minimal certificates, each of size k^d. Let Z_d be the number of leaves common to ALL r certificates. Previous work counted extra-leaf overlaps in a single planted majority certificate; here compare independently chosen full certificate trees.

**Exact law.** At every common internal node, intersection among the r independent uniform k-subsets of b children has size J. These sizes are independent across common nodes. Thus Z_d is the generation-d population of a branching process with offspring generating function
 
 G(z)=sum_(j=0)^k binom(b,j)[binom(b-j,k-j)/binom(b,k)]^r (z-1)^j,
 E J = b(k/b)^r = mu.
 
For each j, expand z^J=(1+(z-1))^J; E binom(J,j) counts named j-subsets retained by every certificate. This proves the formula and independence follows from independent local choices on disjoint subtrees. The exact common-leaf PGF is G composed d times at z. Survival probability u_d=1-G^composed_d(0).

## Extinction and exact structural transition

For mu<1, u_d decreases to zero (even u_d<=E Z_d=mu^d). Moreover u_(d+1)=mu u_d-O(u_d²), so u_d/mu^d converges to a positive constant: each multiplicative factor is 1-O(u_d), summable by the mean bound, all factors positive. At mu>1 with nonzero chance of 0, convexity of G gives a unique fixed point q<1 and the iterates from zero increase to q; survival tends to 1-q>0. If zero offspring impossible, survival is identically one. In the nondegenerate critical case mu=1, strict convexity gives extinction and u_(d+1)=u_d-(G''(1)/2)u_d²+O(u_d³); taking reciprocal increments and using Cesàro yields u_d~2/(G''(1)d).

For ordinary majority k=(b+1)/2, any two certificates share a leaf at every depth, since two local k-subsets always intersect. But for THREE independent certificates:
- b=3,k=2: mu=8/9<1, G=2/9+2z/3+z²/9, so u_d asymptotic to a positive constant times (8/9)^d, and triple common leaf vanishes with probability tending to one despite perfect pairwise compatibility.
- b=5,k=3: mu=27/25>1, G(1-u)=1-(27/25)u+(27/100)u²-(1/100)u³. The nonzero survival fixed point satisfies u²-27u+8=0, so u_infty=(27-sqrt(697))/2=0.2996212175... . This is a literal 3→5 change in recursively shared structure, not a numerological identification with Moore graphs.
- The tetrahedral 2-of-4 quorum with TWO independent certificates is genuinely critical: mu=1, G(z)=(1+4z+z²)/6, u_(d+1)=u_d-u_d²/6, hence u_d~6/d. The critical four-child case has a polynomial boundary between exponential extinction and positive survival. It is a tie-permitting threshold rather than ordinary strict majority.

For general strict majority the largest integer r with asymptotically positive survival satisfies r<log b/log(b/k). There is no equality at integer r>=2 because gcd(b,k)=1 and equality would require k^r=b^(r-1).

Exact finite replay: all ordered tuples of local certificates for b=3,5,7, r=1..4, 1,555,990 tuples and 48 factorial-moment identities. All pass. Any positive survival is a probability over uniformly random certificates, not a claim that a particular prime gap tree possesses such witnesses.

## Archive roots
- [Sparse-overlap critical window for one planted majority tree](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto130-majority-certificate-overlap-threshold.md): that result counts supersets of a single witness; independent full-tree intersections here have an entirely different branching threshold.
- [Gilbreath majority leaf-degree frontier](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-ternary-majority-exact-size-degree-frontier.md): dimension relations 3^d and 2^d become named overlap population (4/3)^d for two, (8/9)^d for three.
- [Named broadcast-tree thinning](https://github.com/eliottcassidy2000/math/blob/main/research/tree-broadcast-named-leaves-thinning-and-census-cut.md): shuffled census can lose ancestry even with large blocks; exact common-leaf process preserves it.
- Peer [Andrica ternary child deficit certificate](https://github.com/eliottcassidy2000/math/commit/574b26957e85cfe109de9c08a5e9fff910a4cada) likewise needs joint compatibility, not merely all pairwise votes. Here the model proves that distinction can persist across arbitrary depth; it does not imply the prime moment hypothesis.
