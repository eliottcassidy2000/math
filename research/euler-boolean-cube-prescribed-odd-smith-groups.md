# Boolean cube punctures can realize any prescribed finite odd Smith group

The [sharp single-prime puncture bound](https://github.com/eliottcassidy2000/math/blob/7195b568dcccd1482391fcaddf0eaa7846a56b23/research/boolean-cube-sharp-odd-only-rank-loss-after-puncturing.md) asks how many vertices can stay while a rank loss is invisible modulo two. A different exact construction controls **which odd primes fail, by how much in rank, and to what integral depth**, with no additional bad primes.

Given odd integers $s_1,\ldots,s_k\ge3$, put $d=\sum_j(s_j+1)$ and divide the Boolean coordinates into blocks of sizes $s_j+1$. Retain the common origin and, inside each block, each vector with all its coordinates 1 except for one zero, with all other blocks zero. The integer bank with rows $(1,x)$ is square of size $d+1$. Subtracting its origin row reduces it to the direct sum of one unit and the blocks $J_{s_j+1}-I_{s_j+1}$. The cokernel of a block is cyclic of order $s_j$: with generators $e_i$, the relations are $\sum_l e_l-e_i=0$, forcing all generators equal and then imposing exactly $s_j e_i=0$. Hence the bank has cokernel
$$
\bigoplus_{j=1}^k\mathbb Z/s_j\mathbb Z.
$$
It spans modulo two. At an odd prime $p$ it loses exactly as many ranks as there are $s_j$ divisible by $p$, and its positive local Smith exponents are exactly their nonzero valuations $v_p(s_j)$. Over all other primes it spans. Thus choosing the $s_j$ to be odd prime powers realizes any finite odd abelian group as the cokernel, rather than only the exponent-one ternary examples. One may freely append cube unit vertices in further separate coordinates without changing the cokernel.

For example sizes $s_j=3,9,5$ give rank losses two at 3 and one at 5, with ternary defect depths one and two and quinary depth one. The construction is not claimed to minimize cube dimension or maximize retained density. It addresses an independently prescribed primewise Smith profile, not an arithmetic descent theorem.
