# One set of marked returns preserves every precision at a prime, but not every prime

2026-12-12. [Weil's dual certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1797053805303439) bounds the number of return rows needed for an exact obstruction by rational rank. A rational basis can change *when* an obstruction appears. There is a stronger local compression: **r rows from the original tests preserve the full row lattice, and therefore every finite precision and every seed at once**, where r is their rational rank. Across primes the required rows can be disjoint, already for rank one.

## Local, all-depth compression

Let L be the finite free ℤ_p module of admissible local data (for instance already balanced and alternating), and let a_1,…,a_N∈L* be the rows of the return and transport equations. Set R=Σℤ_p a_i and r=rank R. The original generators span R/pR, an r-dimensional binary space for p=2, or an r-dimensional F_p space in general. Select r of the original rows giving a basis there. They form a ℤ_p basis of R by Nakayama (or a determinant unit test in any basis of R). Thus the chosen rows and all rows have identical vanishing conditions modulo p^h for every h, and exactly the same integral kernel. If actual input records contribute several rows, keep the records containing those selected rows; still at most r records. This compression is independent of the particular prescribed seed.

There is a coordinate criterion that avoids computing a basis of R first. For an independent r-row subset S, take the minimum valuation of its nonzero r-by-r minors, over column selections in any fixed ambient basis. Choose a subset minimizing that valuation. Its span is exactly R: in the saturated rational span of R the minimum minor valuation is the valuation of the lattice determinant. Relative to a basis of R it therefore adds the index valuation of the selected rows. A generating subset exists by the preceding argument, so the minimum occurs exactly at index one. Equivalently, repeatedly pivot on a remaining original row with a smallest-valuation entry, clear its coordinate in all other rows by integral multiples, and keep the original index of each pivot. This is the precision-preserving version of rational row selection.

For example the rows 2^N and 1 in rank one have the same rational kernel. Keeping the first delays discovery of failure for the odd seed from precision 1 to precision N+1. Keeping the minimum-valuation lattice basis preserves the discovery time. The exact kernel alone does not determine this time.

## Simultaneous primes: the optimal loss is multiplicative in the count of primes

For integral rows and a finite set S of primes, there is a subset of at most r|S| original rows retaining the full row lattice at every p∈S: take the union of a local basis at each prime. This bound is sharp, even if one only wants to preserve the first digit at each prime. With ambient rank r and standard rows e_i, use one row
```
          a_(p,i) = (∏_(q∈S, q≠p) q) e_i
```
for every (p,i). At prime p the r rows tagged p are precisely the ones supplying nonzero reads in their respective coordinates. Omitting any one changes the mod-p solution set. At the same time the full set spans the integral lattice because the integers ∏_(q≠p)q have gcd one. Taking |S| arbitrarily large shows there is no bound in terms of r alone for retaining all local precisions across all characteristics.

For any fixed finite integral bank, there are only finitely many primes that can force changes to a chosen rational basis: take any nonzero maximal minor of that basis. At primes not dividing it the selected rows already generate the saturated lattice in their rational span. Add local bases at the finitely many remaining primes if all-prime data are needed. In particular the local dual obstruction can be tiny, while a single common physical selection retaining every local read can be large. This is a finite marked-matrix transport statement; it does not assert a global geometric descent theorem.
