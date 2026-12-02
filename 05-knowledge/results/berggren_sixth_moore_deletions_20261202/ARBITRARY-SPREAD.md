# The prescribed field chart has no next spread at seven

**FINITE-EXACT.** In $\mathrm{PG}(3,7)$, retain the root star and its prescribed neighboring field stars from the [projective construction](PROJECTIVE.md). No affine child can be assigned a compatible closed star. This holds for **arbitrary spreads**, including asymmetric and nonregular ones. It rules out the specified initial stars in a projective-space Moore construction. The existence of a degree-57 Moore graph with a different initial chart remains open.

## Exact-cover reduction

Write $K=\mathbb F_7[i]$ with $i^2=-1$, $\bar x=x^7$, and $U=\langle 2+2i\rangle$ for the eight elements of norm one. By the inherited bin conditions we may choose the child $y=\bar x$. Its star must contain the graphs $y=0$ and $y=\bar x$, one graph $y=ax+b_a\bar x$ with $b_a\ne0$ for each of the 40 slopes $a\in K^*\setminus U$, and eight lines meeting $x=0$. Any other child $y=ax+b\bar x$, $b\ne0$, reduces to this one by $(x,y)\mapsto(x,(y-ax)/b)$, which preserves the set of prescribed stars. Thus the exclusion applies to all $49\cdot48=2352$ children.

For $w=x/\bar x\in U$, use $z=y/\bar x$ as coordinate. One boundary line excludes a seven-element affine line $L_w=c_w+d_w\mathbb F_7$ in this slice. Its vertical direction is $\pi(w)=w d_w^6$. The eight directions must form a permutation. Any compatible spread satisfies the two necessary moments
\[
 \sum_{w\in U}w\pi(w)=0,\qquad
 \sum_{w\in U}w\big(\bar c_w-d_w^6c_w\big)=0 .
\]
The second expression is independent of the representative $c_w$ of its affine line. Each $L_w$ must avoid both 0 and 1. [Moment proofs and raw boundary census](MOMENTS.md)

Once the eight lines are selected, form a zero-one exact cover.

- There is one column for each of the 40 slopes. In each of the eight slices there is also one column for each of the $49-7-2=40$ remaining points $z\notin L_w\cup\{0,1\}$. This gives 360 columns.
- A row $(a,b)$ has nine entries. It covers slope $a$ and the point $aw+b$ in each slice, provided all eight points are allowed and $b\ne0$.
- Any solution uses precisely 40 rows. In each slice their images and the marked values 0 and 1 fill the complement of $L_w$ exactly once. The boundary lines cover the seven remaining points per slice and their distinct vertical directions cover $x=0$. Conversely, every qualifying spread supplies an exact cover in its own boundary profile.

Conjugating the direction permutation by a rotation or reflection of the eight directions preserves this decision problem. We choose its least dihedral representative and enumerate **every** qualifying offset tuple there, including all offsets for permutation types with nontrivial stabilizers. A solution need not itself have any symmetry.

## Exhaustive computation

| Census quantity | Count |
|---|---:|
| Direction permutations surviving the first moment | 1,320 |
| Direction orbits under the dihedral group | 109 |
| All labeled boundary profiles satisfying both moments | 12,966,509 |
| Boundary profiles at the 109 chosen representatives | 1,086,350 |
| Representative profiles with at least one candidate row per slope | 1,047,258 |
| Algorithm X recursive calls over these covers | 120,866,976 |
| Solutions | **0** |

The representative direction orbits have sizes $1,2,4,8,16$ with counts $2,7,6,28,66$ respectively. An independent additive count of offsets at each representative, before looking at slope domains, gives the full $12,966,509$ after weighting by orbit size. Weighting the nonempty-domain count gives $12,911,891$. The cover search always branches on a column of minimum size; an empty column rejects the current selection.

The replay first verifies that the ordinary field spread partitions all 400 projective points into 50 lines of eight. If its search finds a cover it constructs all 50 projective lines and verifies that same disjoint point partition directly. The identity direction, which has no quotient on the offsets, gives 34,296 moment-compatible tuples and 14,014 with nonempty slope domains. An independently implemented exact-cover solver also completed all 109 representatives. It matched the raw and nonempty-domain counts on the full census and found zero covers in 124,184,726 nodes using a different branching order.

The [standalone C++17 replay](spread_exact.cpp) prints one machine-readable row per orbit. The [complete reference table](spread_exact_counts.tsv) has SHA-256 digest
\[
\texttt{8cdb5e5e0e2b1cd5627839aa7efac9a4b598f7bf344aa48bedd9311cb66ac57e}.
\]
The exact counts were reproduced with the final source. To rerun from this directory:

~~~sh
c++ -O3 -std=c++17 spread_exact.cpp -o /tmp/moore-spread-exact
/tmp/moore-spread-exact > /tmp/moore-spread-exact.tsv
cmp /tmp/moore-spread-exact.tsv spread_exact_counts.tsv
~~~

Optional integer arguments select a starting orbit and an exclusive ending orbit. For example, arguments 0 and 1 select the identity permutation.
