# Prime-power time spectra are injective; circumference 30 has the first alias

Continue [the one-read temporal character decoder](adjacent_edit_character_sector_cyclotomic_identifiability_20261211.md). For **every prime-power circumference n=q^a**, all Schur eigenvalues at every allowed winding r<=min(k,n-k) are distinct, even when phi(n)<2r-2. The first genuine composite alias is circumference 30, winding 13. Thus the exact one-observable Hankel rank is p(r) throughout the prime-power tower, but not universally over composite n.

## Occupation cost, not just width

Use integer frequency offsets so the rightmost ground frequency is 0. In an excited inventory the particles above the ground edge have offsets j>=1; its missing frequencies below the edge have offsets j<=0. All changes from the ground inventory have total cost exactly r when site j costs |j-1/2|. Indeed each particle contributes j-1/2 and each missing frequency contributes 1/2-j. Equal particle and hole counts cancel the half units, and the net change in sum of frequencies is the size r of the partition. Thus the signed difference of two inventories has total support cost at most 2r<=n. This uses the *same* edge origin in the two comparisons.

Put h=n/q. A frequency difference polynomial, translated into exponents 0,...,n-1 by using one interval of length n containing its support, has coefficients in {-1,0,1}. If its value at a primitive n-th root vanishes, it is divisible by Phi_n(z)=1+z^h+...+z^((q-1)h). The quotient has degree less than h. Consequently the difference support consists of whole q-cycles, each with constant sign. A nonempty relation has the same number of positive and negative cycles because total mass is zero. It cannot have just one of each: the two cycles have distinct smallest exponents, so their actual frequency sums differ, while both partitions have the same size. It needs at least four disjoint q-cycles. Each cycle spans (q-1)h, and the first and last points alone cost at least that span. The difference thus costs at least 4(q-1)h>=2n, contradicting the occupation budget.

## A real composite alias

At n=30, r=13 compare lambda=(4,4,2,1,1,1) with mu=(5,2,2,2,2). Their signed offset inventory difference, multiplied by z^5, is exactly
    -z^10+z^9+z^8-z^6-z^4+z^2+z-1 = -(z-1)^2 Phi_30(z).
They give the same Doob eigenvalue for every k=13,...,17. An exact polynomial remainder census for all n<=30 and r<=floor(n/2) used 4195 partition occurrences. There were no aliases below n=30 or at n=30 below r=13; there are exactly two pair collisions each at r=13,14,15, and no larger clusters. A replay:

    For each n, compute Phi_n by dividing z^n-1 by the Phi_d for proper divisors d.
    For each r<=floor(n/2) and each partition lambda of r:
      form sum_i [z^(r-i+lambda_i) - z^(r-i)], i=1,...,length(lambda);
      reduce modulo Phi_n with monic long division;
      bucket by the exact remainder, separately for each n,r.

In the lag sequence for p_1^r the weights of the two aliased modes add; those modes are still separable with the full Schur character projection. Prime-power preservation is thus a genuine structural advantage of the cyclic model, not a statement about actual Collatz.

Three archive prompts informed this step: [prime-power quadratic pushout](https://github.com/eliottcassidy2000/math/commit/bbda111a0acb0dacc86e54347be55067ed63d1a6) tracks only the exact defective integral direction; [repeated Singer pins](https://github.com/eliottcassidy2000/math/commit/f286aa0b60afc936896b951304885a95dcced5ca) charges an entire shortest support cycle instead of its ambient rectangle; [rectangular zero-margin tree recovery](https://github.com/eliottcassidy2000/math/commit/49fd2db226662bb97f3e8753cb95cdeb03096498) fixes the reconstruction frame while discarding leaves that cancel. Here these become a common frequency origin, equal signed moments, and a cost per full cyclotomic cycle.
