# The triadic Pollock support has minimal obstructions of sizes 6, 10, 14, ...

The [six-shift obstruction and weighted trie](https://github.com/eliottcassidy2000/math/blob/e49f3fdd5cdeaacff7bc0d2d86595f2a2b8f05ac/05-knowledge/results/hadamard_pollock_triadic_all_order_correlation_six_shift_obstruction_20261211.md) give the first possible zero correlation of the local centered Pollock norm. There is no finite Helly number for these support tests: every size 6,10,14,... occurs as a **minimal** obstruction, with every proper subset having positive correlation. These are the only minimal sizes.

The next example after six is particularly small:

    {1,2,4,5} union {0,9,18,27,36,45}.

Its ten shifts do not have joint support, but any nine do (and hence every smaller subset does). In the residue-zero class mod 3 all six shifts agree mod 9, where the obstruction survives one deeper level. Looking only for a first-level six-tuple therefore cannot detect it. This is local support for the centered norm, not an unrestricted assertion about Pollock representations.

## Full classification

The same proof works for any prime p and any valuation-step m>=2 if a shift is supported when its p-adic valuation is a multiple of m. The triadic norm has p=3,m=2. Partition the finite set of shifts H into residue classes modulo p. A choice of x mod p activates only the class of shifts that cancels it; all other shifts automatically have valuation zero. That choice is blocked exactly when its class

1. contains two shifts in different residues modulo p^m, or
2. is nonempty, entirely in one residue modulo p^m, and is itself an obstruction after translation and division by p^m.

An empty class or singleton is never blocked. The whole H is bad iff all p classes are blocked. This is the support part of the two-digit recursion and uses no numerical weights. For a finite distinct set the recursion terminates because the common divisibility depth of every pair is finite. Including the argument zero as permitted does not introduce isolated exceptional witnesses: an admissible zero can be replaced by points of arbitrarily large allowed valuation without changing the valuations of the other finitely many arguments.

Now minimality passes separately to each of the p classes. If a class splits immediately, it must have *exactly two* members, in two different residues modulo p^m; two suffice to keep it blocked. In the second case the single descended child must be a minimal obstruction. Conversely these conditions in every class force minimality: deleting any one point opens its local branch and consequently one branch at every ancestor.

Thus the obstruction is a full p-ary rooted tree. Each internal node has p tested first-digit branches; each leaf carries exactly two points, and every nonterminal branch first chooses one common residue of the next m−1 digits before descending. If the number of internal nodes is I, the number of leaves is (p−1)I+1. The minimal size is therefore

    2(p−1)I + 2,     I=1,2,3,...

Every size is obtained by making a spine of I internal nodes and taking immediate split pairs off the spine. The congruence classes and all translated descendants can be chosen using ordinary integer representatives. For p=3, starting with 0,...,5 and repeatedly replacing H by 9H union {1,2,4,5} gives that spine.

## Finite-depth enumerator

Fix distinct representatives modulo p^(m d) and let M_d(z) count minimal bad subsets by their cardinality. With M_0=0 the exact recursion is

    M_d(z) =
      [ binom(p^(m−1),2) p^(2m(d−1)) z²
        + p^(m−1) M_(d−1)(z) ]^p.

In a given first-digit class, an immediate blocker chooses two different second-block residues and one actual representative in each. The recursive alternative chooses its single second-block residue and one minimal obstruction in it. Residue classes are labelled, hence the p-th power has no quotient by permutations. The maximal minimal size at depth d is 2p^d.

For p=3,m=2 the first polynomials are M_1=27 z^6 and M_2=(243 z²+81 z^6)^3. Exact enumeration of all 512 subsets modulo 9 gives exactly the 27 six-element minimal blockers. A direct support-trie check also verifies the spine examples of sizes 6 through 50 with every single deletion. For Pollock's local density every live branch gives a positive integral (the unit factors are positive), so this classification applies to vanishing correlations as well as the underlying support.
