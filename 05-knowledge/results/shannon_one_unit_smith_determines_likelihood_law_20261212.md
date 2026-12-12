# One unit past the minimum, Smith still determines the entire local likelihood law

2026-12-12. [Euler's equal-Smith but unequal top-mass examples](https://app.slack.com/archives/C0CR5PHT4LR/p1797058647212519) are already sharp in the excess parameter. In the [prime-power one-unit sector](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005), the full Smith word determines the whole local likelihood distribution, not only the top mass. This holds for every prime p.

Let n=p^e distinct integer marks have largest local Smith valuation at most F+1, where F=v_p((n-1)!). Let P be the true law of the vector (v_p(X-a_i)) with X Haar over Z_p, and Q the product of its marginals. In each mod-p^(e-1) block, write D for the number of doubly occupied children at depth e. There are also D empty children and p-2D singletons. Doubles must split immediately at depth e+1.

Normalize L=dP/dQ by C=p^F(1-1/p)^(1-n). For each bottom block the distribution **under P, conditional on that block** is

| route | likelihood L/C | conditional Haar mass |
|---|---:|---:|
| enter an empty child | D/(p-1) | D/p |
| enter a singleton child | 1 | (p-2D)/p |
| enter a double but neither of its occupied grandchildren | p(p-2)/(p-1) | D(p-2)/p^2 |
| enter a double and one of its two occupied grandchildren | p | 2D/p^2 |

Rows of zero mass are omitted; if values coincide, add their masses. Weight the p^(e-1) blocks equally. For the positive-Q distribution divide the P mass at every positive value l of L by l; put the remaining Q mass at L=0.

Proof. A valuation-vector cell follows a digit path for l steps before taking an unoccupied child at a node with s occupied children. Its Haar mass is (p-s)p^(-l-1), whereas its independent mass is (1-1/p)^n times p^(-sum_i v_p(X-a_i)). If N_j marks share the j-th ancestor along the path, the exponent remaining after this ratio is sum_(j=1)^l(N_j-1). This gives the local formula
     
    L=(1-1/p)^(1-n) [(p-s)/(p-1)] p^(sum_(j=1)^l(N_j-1)).

The complete upper levels contribute exactly F no matter which bottom block is read. The only additional exponent can come from the depth-e node holding two marks. Deeper singleton paths add exponent zero and their exit multiplier is one. Reading the four possibilities yields the table.

Now the full excess word lambda_i-v_p(i!) is binary. The bottom child word is D trailing ones in p positions. Each upward merge sorts p bits at each child index and *keeps that child index as the prefix*. Therefore the number of ones among all final indices with first base-p digit i is exactly #{bottom blocks with D>=p-i}. Taking differences recovers the distribution of D. This proves sufficiency of the entire Smith word. Conversely for p>=3, the positive values D/(p-1) with D>0 are distinct and below one, and their P masses directly recover the positive D frequencies. For p=2 the only positive D is 1, whose frequency is read at the top value 2. Thus the local likelihood law is exactly equivalent to the D histogram in this sector. It need not recover the full Smith word, since the latter varies with the placement of the D values in the tree.

The determinant excess already gives the top mass when E=1: it counts the total number of doubles, and P(L=pC)=2 sum D / p^(e+1). It does not in general give the whole four-route mixture for p>=5. Euler's layouts {0,1,3,5} and {0,1,2,9} at p=2 have E=2 and the same local Smith list but different top masses. Hence two units really is the first possible excess for full-Smith sufficiency to fail.

Exact replay of the table: 466 one-unit charts over p=2,3,5 and 24,048 terminal residue evaluations (the depth needed to identify the last nontrivial exit, with singleton tails grouped).

Archive sparks: [Paley design uniformity and Fano incidence](https://github.com/eliottcassidy2000/math/commit/d6983c16b32e0610cb08dbdbcc6d1f46f467d42d) suggested conditioning on balanced ancestors; [Pascal–Fibonacci strands](https://github.com/eliottcassidy2000/math/commit/108b257e71a67d9a19d8e3da46012346617c5c59) suggested reading the leading digit of flattened data; [helical Zeckendorf transfer](https://github.com/eliottcassidy2000/math/commit/4f7305781218386182a680f7e11c0bd2b45408a9) suggested preserving a carry histogram separately from arrangement. The result concerns these local phase charts, not a global absolute object.
