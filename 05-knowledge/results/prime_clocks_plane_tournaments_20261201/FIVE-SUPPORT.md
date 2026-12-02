# Sixty five-parent supports survive the height and line tests

**FINITE-EXACT.** At the prime-square clock for every prime $73\le p\le317$, a primitive-time cover by $p+1$ unit speeds with exactly five incomplete signed parents must use one of 60 supports up to common unit dilation. They occur at $73,79,83,89,101,103$. The [child-count calculation](FIVE-COUNTS.md) excludes all sixty. Together with the [exhaustive smaller clocks](SQUARE.md) and the [bound on five-parent covers](FIVE-GRAM.md), this rules out exactly five incomplete parents for every prime $p\ge7$.

## Parent supports and their shifts

Put $m=(p-1)/2$. A signed parent is a member of $\mathbb F_p^*/\{\pm1\}$, a cyclic group of order $m$. In generator exponents, common dilation translates the five-element support. Choose a representative with exponents $0<a<b<c<d<m$ along with $0$. Require the closing gap $m-d$ to be maximal among the five circular gaps. Among ties take the lexicographically smallest circular gap sequence beginning after a maximal gap. This lists each translation orbit once, including equally spaced supports when $5\mid m$. Burnside's lemma gives the independent orbit count
$$
    \frac{\binom{m-1}{4}+4\,\mathbf 1_{5\mid m}}{5}.
$$
Indeed translations fixing a five-set have order one or five. Each nonidentity translation of order five fixes $m/5$ supports. The replay checks this count separately at every prime.

At least four parents must be heavy, meaning their multiplicities are at least two. Some four-member subset must therefore have at most 120 joint shift directions. After normalizing one of its parents to $1$, this height counts the primitive vectors $(y,[g_2y]_p,[g_3y]_p,[g_4y]_p)$ at $1\le y\le m$, with centered brackets. For each prime divisor $q$ of $y$, intersect the three masks recording $q\mid[g_i y]_p$. Their union over $q$ is exactly the set of nonprimitive vectors. Testing all five quartet choices retains every support consistent with the heavy bound. [Height and multiplicity proof](FIVE-GRAM.md)

For the remaining supports take positive signed representatives $1,g_2,g_3,g_4,g_5\le m$. At primitive base $y$ put
$$
      x_i(y)=-\frac{\operatorname{round}(g_i y/p)}{g_i y}\in\mathbb F_p,
      \qquad 1\le y\le m.
$$
The first-parent shift vanishes. Each observed point $(x_2,x_3,x_4,x_5)$ gives the four shifts of the moving child sets. Under a cover the translated child sets contain every field element and one repeated element. The sum of token squares must equal the square of the sum of tokens. The resulting quadratic polynomial in the four shifts has leading matrix $\mathrm{diag}(d)-dd^{\mathsf T}$ for the moving parent counts $d=(d_2,d_3,d_4,d_5)$. Its determinant is $\prod_{i=1}^5 d_i\ne0$ in $\mathbb F_p$. Full rank of the 15 monomials of degree at most two evaluated at the observed points excludes the support. [Carry and moment identities](SQUARE-MOMENTS.md)

On a line through two observed points let the five affine slopes be $0,u_2,u_3,u_4,u_5$, with $g$ distinct values. If the line contains at least $g+1$ distinct observations, the first $g$ moment identities hold identically in the line parameter. Taking the top coefficients gives the power sums of the slopes with token multiplicities equal to those of the single repeated-token slope, in degrees zero through $g$. The Vandermonde matrix on those slopes and the repeated-token slope has at most $g+1$ columns. Each slope's token multiplicity must thus equal zero modulo $p$ except for the repeated-token slope, where it equals one. Since there are $p+1$ tokens, a line with $g\ge3$ is impossible. A two-slope line forces a split of sizes $p$ and one. This requires the isolated slope to belong to one parent of multiplicity one. Two required singleton parents are impossible because at least four parents are heavy. The replay checks all lines through pairs of distinct observations by counting normalized directions from each origin. [Line interpolation](SQUARE-MOMENTS.md)

## Exact census

| Prime range | Primes | Dilation orbits | Passes quartet height | Admits a quadric | Also passes lines |
|---|---:|---:|---:|---:|---:|
| 73–103 | 7 | 192,304 | 192,304 | 14,218 | 60 |
| 107–241 | 26 | 15,251,790 | 15,251,790 | 200,439 | 0 |
| 251–293 | 9 | 23,660,859 | 6,511,942 | 126,261 | 0 |
| 307–317 | 4 | 18,279,309 | 831 | 831 | 0 |
| **Total** | **46** | **57,384,262** | **21,956,867** | **341,749** | **60** |

The survivor counts at $p=73,79,83,89,101,103$ are respectively $34,15,7,2,1,1$. The replay outputs each survivor in the lexicographically least sorted positive representatives obtainable by dilating a parent to $1$. Its output gives the four parents following $1$.

From this directory run both stages. The first-stage standard output has SHA-256 `729d0c4c60e7125275bd979c859688b655275f3e576ad254e83be4991cd5af71`. A prime argument runs just that prime. [Support replay](five_support_replay.cpp) · [Child-count replay](five_count_replay.py)

~~~sh
c++ -std=c++17 -O3 -march=native five_support_replay.cpp -o /tmp/five-support
/tmp/five-support all > /tmp/five-support.out
python3 -B five_count_replay.py --whole /tmp/five-support.out
~~~
