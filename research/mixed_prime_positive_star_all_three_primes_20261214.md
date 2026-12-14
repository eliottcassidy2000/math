# Exact cheapest quarter in the positive three-shift star

For every three sheet primes p<q<r, a three-single-shift star has quarter cost
```
(r + (p+3q)/2 + 3/4) H.
```
This is an upper bound on the first quarter in the full bank and the exact minimum within the positive three-shift family defined below. For {2,3,r} it is r+25/4, reaching the [independent full optimum](https://github.com/eliottcassidy2000/math/blob/21895e383615a0e22fb53d60c89f25e84bf2d012/research/weil_first_quarter_mixed_prime_23r_20261214.md) for all prime r≥5. It also gives 67/4 for {3,5,7}. Unlike the negative-center grouped star, no products of sheet primes appear.

Write B for the unit checkerboard and T_sB for its one-step translate along s weighted by s. Use A=cB+T_pB+T_qB+T_rB, c a nonnegative integer. Reversing the total sign is immaterial. At a site outside the support of B only one shift can touch, and there is no padding correction relative to the sum of separate cube norms. At a site inside B, let I be the coordinates equal to one. Exactly the shifts indexed by I touch, and their local signs are opposite to the central cube.

Take any direction k in I. On its line, after making the sign of the B entry positive, the incoming prefix carries the k-shift and the outgoing prefix carries the central cube and all touching shifts other than k. The directional bill is p_k + |c−Σ_{i∈I minus k} p_i|. Directions outside I cannot separate any shift and give |c−Σ_{i∈I}p_i|, which cannot improve the maximum. Thus the sitewise-max bill loses exactly 2 min(c,Σ_{i∈I}p_i − max_{i∈I}p_i) from the sum of separate contributions. For empty or singleton I the loss is zero. The three pairs give minima with p,p,q; the triple gives the minimum with p+q. Hence the exact normalized degree is
```
c+p+q+r − [2 min(c,p)+min(c,q)+min(c,p+q)]/4.
```
The cost is nondecreasing as c increases. Through c=p the numerator of the correction is 4c; from p through q it is 2p+2c. Both are even. At c=q+1 it is 2p+2q+1, odd, so this is the first quarter, and beyond c=q the cost is strictly increasing. Substituting proves the formula.

The proof combines the atlas [missing interaction](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction) (keep the maximum inside the site sum), [cross-fold seam](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/cross-fold-seams) (read two prefixes in a common orientation), and the [negative-center star](https://github.com/eliottcassidy2000/math/blob/48a426be8ba2ff7a790c22ce1c4de387766b1ae7/research/mixed_prime_star_cube_linear_cost_full_denominator_20261214.md) (index local overlap by a subset). Positivity here describes cube coefficients, not signs of the individual cells. The upper bound does not exclude other three-axis footprints or settle Erdős #600.
