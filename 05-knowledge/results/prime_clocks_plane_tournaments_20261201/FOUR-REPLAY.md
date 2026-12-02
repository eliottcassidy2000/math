# Four-parent moment certificates at the remaining primes

**FINITE-EXACT.** At each of $p=67,71,73,79,83,89$, a square-clock cover by $p+1$ unit speeds cannot use exactly four incomplete parents. This covers every four-parent tuple at these six primes, with no restriction on the sizes of its parents.

Work in $\mathbb F_p$ and suppose the four positive parent counts $d_i$ sum to $p+1$ and are all $<p$. Choose signed representatives $a_i$ for the parents. At a primitive base $y$ use the centered carry $v_i=-\operatorname{round}(a_i y/p)/(a_i y)$. Relative to $v_1$, put $P_y=(v_2-v_1,v_3-v_1,v_4-v_1)$. The child tokens are four translates of fixed subsets of the field, by $0,X,Y,Z$ respectively. These are the actual last-digit tokens from the [carry-moment proof](SQUARE-MOMENTS.md).

**Quadric condition.** In a cover, at every base one gets every field element and exactly one extra token, of value equal to the sum of all tokens. Consequently the sum of their squares equals the square of the sum. The affine part depends on the occupied children. The quadratic part has matrix
$$
         \operatorname{diag}(d_2,d_3,d_4)-d d^\mathsf T,\qquad
           d=(d_2,d_3,d_4)^\mathsf T .
$$
The determinant is $d_1d_2d_3d_4$, since $1-d_2-d_3-d_4=d_1$ in the field. Therefore a nonzero polynomial of degree at most two must vanish at every $P_y$. Full rank of the ten monomials $1,X,Y,Z,X^2,Y^2,Z^2,XY,XZ,YZ$ on any subset of the relative carry points excludes the parent tuple independent of the child counts.

**Affine-line condition.** On a line with direction $(u,v,w)$ the four parents have relative affine slopes $0,u,v,w$. Let $g$ be the number of distinct slopes. With at least $g+1$ distinct observed points on that line, the [leading moment identities](SQUARE-MOMENTS.md) force either one slope group, or two groups containing $p$ and 1 tokens. Thus any such line with $g\ge3$ excludes the tuple. When $g=2$, a split into two pairs of parents is also impossible because both groups contain at least two speeds. Both tests apply to arbitrary observed collinear points; they need not arise from consecutive times.

**Exact universe.** For each stated prime put $h=(p-1)/2$. Normalize a parent to $1$ and enumerate $1<a<b<c\le h$. Keep a tuple if its sorted signed representatives are lexicographically least among the four normalizations taking a parent to 1. This quotients exactly by common unit dilation, independent changes of signs, and reordering. For every retained tuple, the replay computes the distinct $P_y$ for all $1\le y\le h$. This half of the unit numerators is sufficient for both necessary tests. It evaluates the quadratic monomials by finite-field elimination, then counts collinear points by directions normalized at their first nonzero coordinate.

| Prime | Parent orbits | Admits a nonzero quadric | Passes the affine-line test as well |
|---:|---:|---:|---:|
| 67 | 1,240 | 53 | 0 |
| 71 | 1,496 | 62 | 0 |
| 73 | 1,641 | 58 | 0 |
| 79 | 2,109 | 61 | 0 |
| 83 | 2,470 | 65 | 0 |
| 89 | 3,091 | 67 | 0 |
| **Total** | **12,047** | **366** | **0** |

At the control prime 11 the unique four-parent orbit passes both necessary tests. Directly enumerating the children is unnecessary at the six stated primes. An independent Python implementation gives the same six rows. These computations establish the finite part of the four-parent exclusion; the reduction of the possible prime range is a separate argument.

From the repository root, compile and run the [exact replay](four_moments.cpp).

~~~sh
c++ -std=c++17 -O3 05-knowledge/results/prime_clocks_plane_tournaments_20261201/four_moments.cpp -o /tmp/four-moments
/tmp/four-moments
~~~
