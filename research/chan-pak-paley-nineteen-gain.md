# Two identical rows, complementary rows and the Paley 19 switch

**PROVED.** For any ordinary tournament $D$ introduce two apices with either direction between them. Regard their Hamilton path count as a multilinear polynomial in common mask bits. Modulo four the following bounds hold.

* If the two rows are identical throughout $D$, the degree is at most **two**.
* If each site takes the same or opposite bits in the two rows, even with different choices at different sites, the degree is at most **three**. This bound still holds if extra vertices have arbitrary fixed contacts, as long as each variable occurs at exactly one site and changes both contacts there.

Consequently no switch of the [three-level orbit type](chan-pak-paley-interior.md) can ever give a gain of two. The exact gcd of all such gains is **four**, witnessed at ordinary order 19. The degree drop uses reversal at the two outer path endpoints.

## Path algebra over sets

Work in the commutative ring with variables $t_i$ and relations $t_i^2=0$. Give a path the product of its vertex variables. Multiplication of sums of paths now enforces disjointness. Write $U$ for the sum of all directed paths, including the empty path, and $V_i,W_i$ for paths starting and ending at $i$. Over the integers
$$
 V_i=t_i(1+\sum_{i\to j}V_j),\qquad
 W_i=t_i(1+\sum_{j\to i}W_j).
$$
Reducing coefficients modulo two gives
$$
                        W_i=UV_i,\qquad U^2=1.                    \tag{1}
$$
Indeed $UV_i=t_i(U+\sum_{i\to j}UV_j)$. Alternatively verify $UW_i=V_i$ by degree induction in the second recurrence, substituting $U=1+\sum_jV_j$. The inneighbors cancel, the term $t_iV_i$ vanishes and the outneighbors remain. Every nonconstant monomial squares to zero in characteristic two, giving $U^2=1$ and (1). This argument requires exactly one orientation per pair.

For a mask $z$ put $V=\sum z_iV_i$, $W=\sum z_iW_i$ and let $Z$ sum nonempty paths weighted by $z_{\rm first}z_{\rm last}$, with $z_i^2=z_i$. For identical rows, split at the two apices and extract the coefficient of the product of all ordinary variables from
$$
            (U-W)(1+V)+2(U-W)(V-Z)(1+V).                       \tag{2}
$$
The first term uses adjacent apices in their allowed order. Otherwise the middle path starts at a win and ends at a loss, and either order gives the same choices. The first term has mask degree at most two. Inside the doubled term work modulo two. By (1) the outer product is $U(1+V)^2=U$ since $V$ has no constant path term. What remains is $U(V+Z)$, again of mask degree at most two. This proves the first claim and works on every subset of $D$ as well.

## A local quartic cancellation

To retain four distinct mask variables a spanning path must have all four apex comparisons with those sites. There are three nonempty ordinary paths. Fix the directed middle path including its two marked endpoints. The other two marked sites $r,s$ must end the initial path and start the final path, in some order. They are the only marked sites of the four outside the middle.

For each order of $r,s$ the two apex orders give the same unsigned counts. Their leading signs either cancel or agree. More explicitly write $\rho_i=\pm1$ for the ratio of the two contact slopes at site $i$. Reversing the order of the apices multiplies the sign by the product of the **four** $\rho_i$, independent of the endpoint order. If they agree, the coefficient for this middle path is twice a signed sum of the two outer counts. These are equal modulo two by (1), since $W_r V_s=UV_r V_s=W_s V_r$ in that ring, extracting the coefficient on the complement of the middle. The result is a multiple of four. No higher degree is possible. This proves the second claim, including arbitrary fixed exterior contacts.

In particular if the masks have the same number of subsets in each orbit through size three for a group preserving the board and the mask convention, their difference is divisible by four. In the identical-row case without arbitrary asymmetric exterior contacts, agreement through size two already suffices. Indeed the coefficients modulo four are constant on the indicated orbits. The two bounds are different. The [guarded regular seven](chan-pak-two-apex-prefix-transport.md) with complementary masks has gain six, equal first and second levels by arc transitivity, and unequal third levels. Even at empty continuation the tied bits on the seven sites therefore have a cubic contribution modulo four.

## Sharpness at 19 and the obstruction to adding switches

Use the quadratic residues on $\mathbb Z/19$ to orient $i\to j$ when $j-i$ is a nonzero square. The difference becomes a nonsquare when negated, and the affine maps with square slope preserve the arcs. The only quadratic character fact needed is the sign under negation. Use both apices with the **same** mask, bit zero at residue zero. These pairs agree through the three subset levels for that affine group and disagree at level four.

| before | after | ordinary count before | ordinary count after | decrease |
|---:|---:|---:|---:|---:|
| 55 | 131111 | 64960996659749 | 64960978696385 | 17963364 |
| 65575 | 8455 | 64961264056285 | 64961225470805 | 38585480 |

The decreases have gcd four. In the second pair both counts avoid divisibility by three. By the [interior switch lemma](chan-pak-paley-interior.md#a-general-switch-from-three-matching-levels) these are the exact same decreases with arbitrary free transitive words to either side. The free letters at every site stay independent.

The second gain and six have arithmetic gcd two. **Concatenating their boards cannot realize that gcd.** Consider an ordinal sum of ordinary blocks with arbitrary forward gaps, the same two apices throughout. Perform independent three-level switches on some blocks, and optionally the guarded seven switch at the very start. If $g_i$ is a signed isolated change and $h_i$ the ordinary path count of block $i$ without the apices, then the total is
$$
                       \sum_i g_i\prod_{j\ne i}h_j .              \tag{3}
$$
Unchanged blocks have $g_i=0$. Telescope, using the interior lemma for each three-level step. For the guarded seven, the [two matrices](chan-pak-two-apex-prefix-transport.md#a-constant-contribution-that-survives-the-ternary-expansion) still cancel if the suffix is an arbitrary ordinary tournament. Indeed fix a path assignment of the suffix to slots. Both the middle and final slot have already started in the surviving difference. Using both initial slots cancels by the total, using just one cancels by exchanging those two slots with the apex order. Only placing all suffix vertices in the last slot survives, with multiplicity the ordinary path count of the suffix. This gives (3), counting the zero guard in the seven block.

With that seven present, $h_7=189$ and $3\mid g_7$, so all terms of (3) are divisible by three. Without it all gains are divisible by four by the quartic argument. Thus two is impossible either way. The multiplication by the other ordinary counts is exactly the information lost by treating the isolated gains as free additive generators.

**FINITE-EXACT.** The [certificate](../04-computation/experiments/chan_pak_paley_nineteen_gain.cpp) computes the affine subset histograms at levels one to four for these four masks. It counts Hamilton paths by subset and final vertex, checking additions for overflow. The ordinary counts for orders 7, 11 and 19 are $189,95095,1172695746915$.

```sh
c++ -std=c++17 -O3 04-computation/experiments/chan_pak_paley_nineteen_gain.cpp -o /tmp/chan-pak-paley19
/tmp/chan-pak-paley19
```

**OPEN.** Different contact variables for the two rows can break the sign pairing. Other exterior geometries need not obey (3). Neither this divisibility nor the [chain reconstruction theorem](chan-pak-contact-tetrahedron.md) excludes a general universal gain of two.
