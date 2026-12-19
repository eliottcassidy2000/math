# Paley domination is the odd-prime common-midpoint arity

Weil's [mod-7 triple](https://github.com/eliottcassidy2000/math/blob/b520b79d1d29dce7e37105e7e508e4c3b37a4952/research/weil-gilbreath-deep-rough-pairwise-versus-common-midpoint.md) and Shannon's [dyadic three- and four-way obstructions](https://github.com/eliottcassidy2000/math/blob/72c44f821ba4e57f7cfb549ae24bc6e0cb0686fc/research/shannon-gilbreath-common-midpoint-three-and-four-way-obstructions.md) show that pair tests lose the common midpoint. In the odd-prime residue model there is no absolute bound on the arity needed. This is a residue-packet theorem. It supplies neither large packets of actual rough survivors nor a substitute for the deep preliminary sieve.

## 1. Exact bridge, including the diagonal zero

Let p≡3 mod 4 be prime and write R for its set of squares including 0. A packet S of nonzero candidate residues is compatible iff some u in R satisfies u−s in R for every s in S. Equivalently put F=S∪{0} and orient the Paley tournament by x→y when x−y is a nonzero square. Compatibility says F has a common **closed** dominator: a vertex beating every member other than itself. This is the exact layer where allowing the radius to be zero matters.

An incompatible F is exactly an out-dominating set with no source in its induced tournament. Indeed absence of a witness outside F means each outsider is beaten by some member of F; absence of an inside witness means no member beats all other members. Translation preserves this property, so such an F can always be rooted at 0, even though one cannot translate an arbitrary rooted packet without its distinguished zero mark.

Let gamma_p be the ordinary domination number and h(p) the minimum number of physical marks in an incompatible packet. Then

    h(p) = gamma_p − 1  if a minimum dominating set is source-free;
    h(p) = gamma_p      otherwise.

For the only nontrivial direction, take a minimum dominating set with source v. Choose an outside vertex w beating v; it exists because Paley is regular and none of v's predecessors lies inside the set. Since the original set dominates w, w loses to at least one old vertex. Adding w removes v's source status without making a new source. No old non-source can become a source. The enlarged set is source-free and still dominating.

A lower bound comes from [Graham and Spencer's Paley tournament construction](https://www.cambridge.org/core/journals/canadian-mathematical-bulletin/article/constructive-solution-to-a-tournament-problem/F6DDB2DE033EE8AD7B5E9BE0EBEDE0D6): if p>k² 2^(2k−2), every k vertices have a common strict dominator. So every packet of at most k−1 marks passes and h(p)≥k. Conversely in any tournament the greedy out-dominating set repeatedly takes a vertex beating at least half the other remaining vertices, leaving at most floor((n−1)/2) of n remaining. It follows that gamma_p≤floor(log₂(p+1)), hence h(p)=Theta(log p). In particular, for every fixed k there is a packet with no possible common midpoint but for which **every k-member subpacket passes**. Choose p large enough that h(p)>k and take a smallest failing packet. This is stronger than exhibiting a large packet containing one hidden bad pair.

## 2. Exact conditional second moment, without independence

Let U be any retained set of midpoint squares, of size m. Give the next nonzero mark s the uniform distribution on F_p^× and set Y_s=|U∩(s+R)|. Then

    E Y_s = m/2,
    Var Y_s = m(p+1−2m)/(4(p−1)).

For each u in R there are (p−1)/2 nonzero s with u−s in R: there are |R| possible subtractions and the one yielding zero is excluded. For two different u,v in R, (u−R)∩(v−R) has (p+1)/4 elements, including 0, leaving (p−3)/4 nonzero common marks.

To verify the intersection count, use the quadratic character chi and expand the number of strict simultaneous residues. The identity sum_t chi(t)chi(t−a)=−1 for a≠0 follows by counting z²=t(t−a): the transformed equation (2t−a−2z)(2t−a+2z)=a² has p−1 solutions. The product of the two (1+chi) factors sums to p−1. The combined contribution at t=0,a is 2, because chi(a)+chi(−a)=0. Away from those points each strict common hit contributes 4. Finally exactly one endpoint enters when 0 is allowed. This gives (p−3)/4+1, as asserted. The two factorial moments give the displayed variance. At the full initial witness set m=(p+1)/2 the first cut has zero variance, but this need not persist after conditioning on prior marks.

## 3. Exact finite probe

Intersection and out-domination were enumerated with bitsets. For each cardinality cap (in ascending order), choose any surviving witness u and branch over all marks that kill u. Recurse on the intersected set until empty or the cap is reached. This is exhaustive because a failing extension must kill that witness. For ordinary domination begin with all vertices and let a chosen vertex also kill itself; for the midpoint start at R and retain the closed witness.

    p             3  7 11 19 23 31 43 47 59 67 71 79
    gamma_p       2  3  3  4  4  4  4  4  4  5  5  5
    h(p)          2  2  3  3  3  3  3  3  4  4  4  4

For p=59 the shortest packet found was {1,2,3,44}. Every triple passes, but the whole set fails. The minimum p=7 arity of two is consistent with Weil's three-mark example: his packet is inclusion-minimal, not cardinality-minimal among all packets. His example adds actual sieve-survivor and other-modulus constraints; these are not assumed by the abstract Paley count.

Archive ledger: the [joint-switch atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/joint-switch-legality/README.md) directed the search toward one witness across all rows. [August incoming-mask surgery](../07-reflections/lrc14-mixed-rank-deletion-depth-and-recursive-signals-opus-20260831.md) motivated the distinction between an inclusion-minimal packet and the shortest packet; [August shared-gcd ray](../01-canon/theorems/THM-4228-common-gcd-two-outsider-periodic-observable-haar-ray.md) suggested accounting for two marks as a common observable rather than multiplying their marginals; [October rectangular compiler audit](../05-knowledge/results/rectangular_counting_compiler_20261030/AUDIT.md) suggested maintaining a witness set and a separate exact enumeration. No theorem from those three archives is assumed here. A shared-modulus residue redesign does not settle the integer midpoint, the planted prime problem, or the Gilbreath wall.
