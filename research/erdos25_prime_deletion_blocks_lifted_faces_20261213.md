# Erdős #25 on repeated prime-deletion blocks: the missing prime pays

**Restricted density theorem, not a resolution of Erdős #25.** The unrestricted problem asks for logarithmic density of the survivors of arbitrarily translated, size-activated congruences ([statement](https://www.erdosproblems.com/25), [formal version](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/25.lean)). Here is a board on which the [fractional compatible-gcd budget](https://github.com/eliottcassidy2000/math/blob/0f80b4d2bc7a0303b473a8183d5d6d41e272e94f/05-knowledge/results/erdos25_fractional_one_sided_gcd_charging_erdos_20261213.md) can be unbounded, even after discarding summable reciprocal mass, but an arithmetic lift gives natural as well as logarithmic density. The lift is a new restriction; no such density is claimed for arbitrary omitted-prime boards with unrestricted residue projections.

## Board and triangular phase condition

Fix a core modulus C. For each group j, choose a finite set of distinct body primes, disjoint from C and from all other groups, with product D_j. A rule of type a in group j has modulus C(D_j/p_a)r, where p_a is a body prime of j. Every rule has its own distinct prime tag r, outside C and all bodies. Arbitrary activation times at least the modulus are allowed. For distinct types b,a of the same group, let s_(b,a) be the number of distinct residue values mod p_a among the rules of type b. Assume one uniform bound B with

    Σ_{b: p_b<p_a} s_(b,a)/p_a ≤ B    for every group and type a.      (1)

Only this triangular half of the projection matrix is constrained. In particular the type omitting a group's largest prime has no constraint on any of its core residue projections. If each tested projection uses at most S residues, (1) holds with B=S/2, since there are at most (p_a−1)/2 smaller primes. Two rule types in different groups interact only through C.

Then the delayed survivor set has natural and logarithmic density equal to the Haar mass of the unactivated survivors.

## Enlarge the conditioning core, not the activated prefix

Choose any finite prefix of rules, and use a modulus P that includes C, every body prime of every group touched by the prefix, and its tag primes. P is fixed until after the limit in X. There is no need to activate other rules in the touched groups. Condition on a z mod P accepted by the unactivated prefix. Rules incompatible with z disappear. The remaining rules have quotient moduli q_i=m_i/gcd(P,m_i), and conditional cylinders C_i on the variable t in n=z+Pt.

In a touched group, every remaining q_i is just its own tag prime. Indeed that tag does not occur in the prefix. In an untouched group, q_i=(D_j/p_a)r. Different groups are now coprime, as are any two remaining rules from touched groups.

For each actual late hit in the class up to X assign just one witnessing rule (after any trimming described below). Its conditional cumulative load is c_i: multiply usual harmonic weights by P/H_X or normalize ordinary counts by P/X. Write α=Σc_i, and let β be conditional Haar mass of the entire tail union. Both α and the weighted capacity of any reduced residue class of modulus d obey the following bound. If that class contains assigned hits only at n≥d, then d times its normalized load is ≤K_X. For harmonic weights K_X=1+P/H_X: the first hit contributes at most P/H_X after multiplying by d, and the subsequent hits at spacing Pd contribute at most log X/H_X≤1 via the integral of 1/u. For ordinary counts on rules of modulus ≤X/ρ use K_X=1+P/ρ whenever d divides a witnessing quotient modulus, from the class count ≤X/(Pd)+1. In particular α≤K_X (take d=1) and q_i c_i≤K_X.

## Lift the shared face by the missing prime

On the conditional Haar space let Z=Σ c_i q_i 1_(C_i). The mean is α, and CRT gives for compatible distinct rules the contribution 2c_i c_h gcd(q_i,q_h) per unordered pair to the second moment. The diagonal is ≤K_X α. Pairs with coprime quotient moduli contribute at most α² altogether.

For two rules of the same omitted type a in an untouched group, compatible pairs share gcd g=D_j/p_a; their assigned hits seen by any fixed rule of that type lie in its one g-face. The ordered contribution for this part is therefore ≤K_X α.

For cross-type pairs in the same untouched group, charge the pair to the endpoint whose missing prime p_a is larger. Fix one paying rule of that type. Neighbors of type b share gcd g=D_j/(p_a p_b), and compatibility puts their hits on the paying rule's g-face. But every such neighbor also contains p_a in its modulus. Its hits therefore sit in at most s_(b,a) faces of the **larger** modulus gp_a. CRT combines the g-face and those p_a residues, which are independent of P here; all hits are at least gp_a. Hence

    g · Σ_{compatible type-b neighbors h} c_h ≤ K_X s_(b,a)/p_a.

This replacement is essential: charging one unit separately for each distinct gcd would lose the unbounded number of types. By (1) the sum paid is at most 2B K_X α after restoring the two in the second moment. Thus

    E Z² ≤ α² + (2+2B) K_X α.

Since Z is supported on β and α≤K_X, Cauchy gives α≤(3+2B)K_X β directly (or the bound α(1−β)≤(2+2B)K_X β). The coprime interactions are kept as α² rather than billed separately.

## Pass to densities; why this differs from finite label budgets

For logarithmic density K_X→1 at fixed P. For natural density, inject each rule into its tag prime r≤m_i, so the counting function N(X) is at most π(X)=o(X). Pick ρ→∞ slowly with (ρ+1)N(X)/X→0. Rules with m_i>X/ρ contribute at most (ρ+1)N(X)/X to the normalized count by spacing and activation; discard them before applying the count capacity above. Again K_X→1. Average the bound across the accepted classes: the average β, with zero assigned to rejected prefix classes, is exactly the Haar mass of the full union outside the unactivated prefix. It vanishes as the finite prefix increases. The accepted-class calculation accounts for the activated prefix as well up to finitely many small exceptions. In either averaging convention the actual union therefore tends to its Haar mass, and so does its complement.

For a separation from the uniform gcd-label hypothesis, take groups of arbitrarily many body primes, all residues zero, and each omitted type with a disjoint tag-prime pool of divergent reciprocal sum (reserve the countable body set with summable reciprocals and partition the remaining primes). One representative of each type in an untouched group gives the complete compatibility board of prime deletions, with a distinct incident gcd for each pair at either endpoint; its fractional label budget is at least (size−1)/2. Removing rules of summable reciprocal mass cannot empty a type. Our assumption (1) still holds with B≤1/2. All-zero residues here only witness the structural separation; the theorem permits translated residues, including arbitrary projections at the largest-omitted-prime type and arbitrary residues at tags. The board is not merely a finite set of moduli with summable reciprocal tails.

The dictionary with the old [marked face / Pascal debt card](https://github.com/eliottcassidy2000/abstract-structures/blob/c24c814e9a655394acca057af17fd2c543f6e23f/concepts/guarded-computation/gilbreath-uncapped-joint-pascal-debt.md) is that an overlap face can be priced at a *finer marked interface*, rather than by every coarse adjacency. The missing arithmetic step toward the full problem is a replacement for (1), not a better orientation alone.
