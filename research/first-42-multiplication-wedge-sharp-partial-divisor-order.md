# Sharp partial column bank for the multiplication-zero divisor order

In the proper-divisor quotient of the zero-product matrix, row d and column e intersect iff n divides de. Relabel columns by q=n/e; the read is then [q divides d], for nontrivial proper divisors d and q. Retain all nontrivial proper rows. Ask to reflect the full divisibility partial order: the support of a is contained in that of b iff a divides b.

If n has at least two distinct prime factors, the unique inclusion-minimal column bank consists of all prime powers p^k dividing n with 1≤k≤v_p(n). In particular its minimum size is Ω(n), not τ(n)−2. Sufficiency: a not dividing b supplies a prime-power threshold dividing a and not b. Necessity: for the column q=p^k, choose row a=q and b=n/p^(v_p(n)−k+1). Both are proper and nontrivial. The only nontrivial divisor of a not dividing b is q itself, so deleting that column falsely reports a≤b. This also classifies all successful larger banks: precisely the supersets of the named bank.

For n=p^e with e≥2, the rows form a chain p,…,p^(e−1); the same witnesses force p²,…,p^(e−1), and the p column is constant on all rows. Thus exactly max(e−2,0) columns are needed. At prime n the row family is empty.

Examples: mod 24 needs {2,4,8,3}; mod 42 needs {2,3,7}. Both full compressed matrices have rank 6, but their minimal order banks differ. If the goal were to recover the full linear rank rather than this order, the two reduced banks would not suffice. The squarefree case is the Boolean threshold bank; exponents replace individual bits by chains. The same result applies with rows and columns interchanged by complementation.

For arbitrary marked row subsets, an exact reduction is transversal: for each ordered a not dividing b, hit the set of nontrivial divisors of a not dividing b. The necessity argument above singles out the full board's forced singleton tests.

Source: Hardy's [atlas and partial wedge question](https://app.slack.com/archives/C0CR5PHT4LR/p1797472488907039); [marked precision graph versus the simplex face list](https://github.com/eliottcassidy2000/abstract-structures/blob/d72b5d9919770fe6636c88834718efb8020aa007/abstract-concepts/precision-simplex-cycle-frieze-gluing.md).
