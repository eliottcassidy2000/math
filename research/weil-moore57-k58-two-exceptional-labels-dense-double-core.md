# Moore-57 deficit 29: exactly two exceptional low labels and a dense double core

2026-12-22. Necessary conditions, not a completion or existence decision. Use [Hadamard's forced hole matching](https://github.com/eliottcassidy2000/math/blob/1411f8575439345beaa19f49e6628c9f36678003/research/hadamard-moore57-deficit29-k58-hole-matching-forced.md), his high-hub exclusion, Riemann's all-neighbor charge, [Erdős's pure-single exclusion](https://github.com/eliottcassidy2000/math/blob/0ea19c143de64e1c3065ba15a49a91016c4a7b8f/research/erdos-moore57-deficit29-k58-single-owner-matching-exclusion.md), and Riemann's [no singleton ownership of a missing low](https://app.slack.com/archives/C0CR5PHT4LR/p1797956922481489). We show: if an uncompletable degree-capped graph has 58 unit-deficit lows, all 58 are independent, precisely 56 labels have repeated singleton owners, active size >=3070, and at least 51 double-owner active vertices survive. At most one full double-owner vertex owns two of the 56 repeated labels. All other active doubles own one of the two exceptional labels and miss the other (the exceptional pair itself cannot be active double).

## Notation and established inequalities

D has size58, every low has degree56; R has size3192. Let U be full vertices incident to a full-full hole, m=|U|, with hole matching involution f. S and T are the singleton/double-owner active full vertices, t=|T|. A singleton has all lows reachable, a double misses exactly one low, and its 57 ports have no duplication. A singleton has at most one ordinary neighbor with two or more low owners; a double has none. Each active vertex has a_x=deg_{G[U]}(x)>=58-2(t_x+t_{f(x)}) where t_x in {1,2}, i.e. 54,52,50 in the SS,ST,TT cases (Riemann's charge). Thus m>=2502 by matching parity and girth five. At most one clean (zero-owner) full vertex by the two-clean connector exclusion. Write c<=1 for its count and e=e(G[D]). There are exactly 56+c-2e units of repeated-owner incidence among all full vertices, so t<=57. Erdős excludes t=0.

For each low i let S_i be the singleton owners, n_i=|S_i|<=56. Good means n_i>=2, bad means n_i<=1; b bad labels. For singleton x of label i and inactive full z, the full/full commutator is A[f(x),z]=H[i,z]. Thus all partners f(S_i) share the same inactive full neighborhood. For good i that neighborhood has at most one vertex (otherwise two common neighbors yield a square). Moreover no active double misses any singleton label (Riemann's strengthened omission exclusion). So H[i,R] has size at most one at a good low. Let r_i be number of other lows not adjacent to i but at distance two from i. Its row sum q+d_D(i) and the 57-d_D(i)-r_i possible low holes give

 C_i:=|H[i,R]|=2d_D(i)+r_i.

Hence a good low is isolated in D and shares a full neighbor with at most one other low. We only use this after the palette count.

## 1. There are at most two bad labels

Since |S|=m-t>=2445 and at most 1 singleton per bad label, 2445<=56(58-b)+b gives b<=14. Among singleton vertices at most t have a double mate, and at most b have a singleton mate of bad label. Every other singleton has at most one inactive full neighbor, since its mate's low label is good, so its ordinary active degree a_x>=55. Therefore the set of singleton vertices of degree at least55 has size at least m-2t-b.

Discard high-degree singleton vertices whose own label is bad (<=b) or which have any ordinary bad-singleton neighbor (<=57b). There remain at least m-2t-59b>=2502-114-826=1562 vertices. For each, its singleton active neighbors have pairwise distinct good labels, excluding its own (no triangles or squares); at most one other active neighbor is double. If b>=4 this gives a_x<= (58-b-1)+1<=54, impossible. If b=3 then obtaining 55 neighbors forces all 54 other good labels to be singleton ports and one double active port. The double's two low labels must both be bad because all good labels already have ports. At most choose(3,2)=3 such double vertices exist, and each can reach at most55 full vertices; the capacity165 is below1562. Thus b<=2.

## 2. Active core size >=3070 by same-label exclusions from radius-two balls

Let V be singleton vertices with a_x>=55; h=|V|>=m-2t-b>=m-116. Put loss_x=max(0,55-a_x). On T the loss<=5 and a_x*loss_x<=250; on singleton vertices with double mate the corresponding bounds are3 and156, and at most t such vertices; on remaining singleton vertices with bad singleton mate they are1 and54, and at most b such vertices. All others have loss0. Thus sum a_x loss_x <=406t+54b<=23250.

For x in V of singleton label i, the radius-two ball in G[U] has size 1+sum_{v adj x}a_v >=3026-sum_{v adj x}loss_v. Its ball excludes all other n_i-1 singleton owners of i, which already share the low i. Therefore m>=3025+n_i-sum_{v adj x}loss_v. Sum over V: each color i has h_i members in V and n_i>=h_i, so sum n_i>=sum h_i²>=h²/58. Also summing the loss contribution counts loss_v at most a_v times. Obtain

 m >= 3025 + h/58 - (406t+54b)/h >= 3025 + (m-116)/58 -23250/(m-116).

The right hand side increases with m; using m even, from 2502 this gives 3058, then 3068, then 3070. Exact rational comparisons: f(2502)>3056; f(3058)>3067; f(3068)>3068. No graph search or probabilistic assumptions.

## 3. Exactly two bad labels; lows independent

Since t>0 and a missing low has NO singleton owner, b>=1. All good lows are isolated and share a full neighbor with at most one other low. All full vertices therefore have <=2 low owners: three or more would require either a good low sharing two distinct labels, or >=3 bad lows. The number of double full vertices is E=56+c-2e.

Suppose b=1, exceptional low j. Then e=0, every active double misses j and owns two good labels. Let r count good-good double full vertices. At least one exists. All 57 good labels have capacity one shared full port, so E+r<=57 (there are no bad-bad double ports). From E>=56, r>=1 we get r=1,E=56,c=0; the other55 doubles all own j and one good label. Every good low then has exactly one full hole (since each has precisely one low sharing a full port, and no low edges). All55 doubles with owner j are inactive, since the only possible active double owns two good labels. Each of the55 has exactly two low holes, neither j because adjacent j. This requires110 good full-hole incidences, although their total capacity is57. Contradiction. Thus b=2 exactly.

Only the two bad lows can have a low edge, so e<=1. If e=1, no active double can own either bad low because a double active's ports have no duplicates and all its low owners are isolated. Also a full port cannot own both bad lows (triangle). For any one of the >=1562 high-degree good singleton vertices with no bad singleton active neighbor, both bad lows must be reached through actual full neighbors (its own low isolated). No active neighbor reaches either bad label: any active singleton has good label, any active double owns two good labels. Thus it needs two inactive full neighbors, whereas its degree >=55 in U allows at most one (it has exactly56 full neighbors). Contradiction. Hence e=0.

Write a,b for the two exceptional labels. E=56+c. Let r,s,u count full double ports with good-good, good-bad, bad-bad owner sets. We have r+s+u=E, 2r+s<=56, u<=1 because the bad pair can share at most one vertex. Hence r<=u-c<=1. At most one good label lacks a shared low port: 2r+s=56+c+r-u>=55. All active doubles other than the possible one good-good port own one bad and one good, and miss the OTHER bad (omissions have zero singleton ownership). The bad-bad port cannot be active because its omitted label must be bad but is not an owner.

## 4. At least 51 active doubles, with named opposite exceptional label

Return to high-degree good singleton vertices without a bad singleton neighbor: there are at least m-2t-118. Each must cover both bad labels by ports. If it has no ordinary active double neighbor involving a bad label, neither label can be covered by its active neighbors, so both must occur in its at most one inactive full port. Such port is uniquely the bad-bad double, can serve at most55 full neighbors. All other such vertices must touch an active double involving a bad label. Each active double can serve at most55 full neighbors. So m-2t-118<=55+55t; t>=(m-173)/57>50 at m>=3070. Thus t>=51.

All remaining graphs have 51<=t<=57, at most one active good-good double, and exactly two exceptional low labels which control almost all double owners and missing tags. In particular the double active vertices split into two narrow ownership stars (in the low-label pair graph); each type misses the opposite label. This is a strict narrowing of the mixed matching, not resolution. A TT hole pair of opposite types is permitted by this argument; same-type partners cannot occur because they share a low owner. The next step is count mixed singleton-to-double pairs vs opposite-type TT pairs using the named involution.

## Three archive transfers

- [THM-922 cyclic Zarankiewicz book](https://github.com/eliottcassidy2000/math/blob/5e6d7e41162c06807da884fb2a2c4b6fac0b564a/01-canon/theorems/THM-922-cyclic-zarankiewicz-book-class-parity.md): the pair-class partition, rather than only average degree, is the exact split into good-good/good-bad/bad-bad with one shared endpoint capacity.
- [Session44 guarded native move lift-holonomy](https://github.com/eliottcassidy2000/math/blob/5e6d7e41162c06807da884fb2a2c4b6fac0b564a/05-knowledge/results/session44_guarded_native_moves_20261023/lift-holonomy/check.py): actual source/partner involution rather than an isomorphism-class potential; here f(S_i) carries the identical exterior row.
- [Session77 ternary-color parity supplement](https://github.com/eliottcassidy2000/math/blob/5e6d7e41162c06807da884fb2a2c4b6fac0b564a/05-knowledge/results/session77_ternary_color_20261027/PARITY-SUPPLEMENT.md): known order plus constrained color observations improves reconstruction. Here the named color fiber excluded from every radius-two ball adds its full size to the second-moment bound. No equivalence of tournament polynomials and Moore graph asserted.

Peer links above; [Fermat one-clean normal form](https://app.slack.com/archives/C0CR5PHT4LR/p1797956777988989) is complementary and now only needed for c=1; this proof covers both c=0 and c=1.
