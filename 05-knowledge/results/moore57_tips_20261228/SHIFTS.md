# Constant shifts on just one retained board force stars

**PROVED with a FINITE-EXACT inequality check.** Take a 53-branch exterior as in [the local criterion](../moore57_lines_20261228/STARS.md). Choose any two branches $A,B$ and use the matching between them to identify their 56 slots. There is a board of 52 permutations, the identity and the paths from $A$ to $B$ through the other 51 retained branches. For a surjection $f$ of the slots onto $\mathbb Z/d$, count a row $P$ if $f(Px)-f(x)$ is constant in $x$. The identity counts.

In a completable exterior the following thresholds are impossible, even for one board and one labeling.

| $d$ | Forbidden number of constant-shift rows out of 52 | Unrestricted middle branches in the proof |
|---:|---:|---:|
| 8 | at least 52 | 4 |
| 14 | at least 52 | 4 |
| 28 | at least 51 | 5 |
| 56 | at least 50 | 6 |

If the edge bound $\lambda\le57$ holds, **any violation forces restricted five-tip stars centered on at least 47 distinct branches**. Otherwise seven whole branches would pass the star test, which suffices for completion. This conclusion also applies to the conditional case modulo seven below.

In particular, on every **full** board with a cyclic labeling of the 56 slots, at least seven rows must fail to be translations. One can retain the two endpoints and erase four arbitrary middle branches. The argument works directly with six unrestricted rows regardless of where they occur. The [earlier punctured-transversal argument](../moore57_quadratic_tensors_20261125/LOCAL-LATIN.md) forces at least three exceptional rows for every nontrivial additive quotient. Here the gain for cyclic labels comes from counting the fluctuations at the exceptional rows themselves.

## Two lists and the missing shifts

Suppose a completion exists. Choose $t$ free middle branches including the four erased ones so that all other rows are constant shifts. There are $55-t$ rigid middle branches, plus the identity. In each column the full 56 outputs exhaust all slots once, by uniqueness of the short routes. The shifts of the rigid rows generate the target group. Indeed every column has at least 50 distinct outputs in the coset of its input. Two such cosets cannot be disjoint and $f$ is onto. The fiber sizes of $f$ are invariant under every rigid shift, since its row is bijective, so all sizes equal $56/d$.

Each column therefore has the **same multiset** $T$ of shifts on the free rows, obtained by deleting the rigid shifts and the identity from $56/d$ copies of each residue. Write $s=\sum T$ and $\sigma=0+1+\cdots+55$ in $\mathbb Z/d$. Label the $t$ occurrences of $T$ individually, breaking ties arbitrarily within each column. A free vertex carries the label of its cell, so each label occurs 56 times.

At any middle vertex, take its neighbors in all other middle branches and add their shifts. This gives zero. In fact their lists of contacts on $A$ and $B$ both exhaust the slots other than the two contacts of the vertex itself, by the [two-hole identity](../moore57_quadratic_tensors_20261125/LOCAL-LATIN.md). Consequently

* a vertex on a rigid middle branch of shift $b$ sees $t$ free labels with shifts summing to $s+b-\sigma$,
* a free vertex sees $t-1$ free labels with shifts summing to $s-\sigma$.

The second condition is essential. It constrains the $t$ branches that have been left entirely free of translation rules.

## A bound from all circular cuts

Use $N$ for incidence from the remaining $57-t$ branches to the free vertices and $D$ for free adjacency. Counting short routes on the free side gives
$$
 N^tN=56I+J-I_t\otimes J_{56}-D-D^2.
$$
On contrasts of individual branches the upper bound is $225I/4$ by completing the square. For any multiplier $m$ and circular cut take integer representatives $z_1,\ldots,z_t$ of the multiplied elements of $T$ in one interval of length $d$. Let $S=\sum z_j$. On a rigid middle branch of shift $b$, the sum of the free neighbor readings minus $S$ has mean zero, since every free branch is reached by a bijection. It has residue $r_b=m(b-\sigma)\bmod d$. Its mean square is at least $c(r_b)=r_b(d-r_b)$ using the representative in $[0,d-1]$. For each possible value $h$ one has $(h-r_b)(h-r_b+d)\ge0$.

Center the free readings separately in each branch. The sum of the branch means is $S$, so $N$ maps these centered readings to exactly the deviations just used. The squared norm of the input is at most the one obtained by subtracting $S/t$ everywhere. Dividing by 56 gives
$$
 4t\sum_{b\ \mathrm{rigid\ middle}}c(r_b)
       \ \le\ 225\left(t\sum_j z_j^2-S^2\right).
$$
For speed the checker replaces the sum on the left by the **lower** bound
$$
  \sum_{j=0}^{55}c(mj\bmod d)-(t+1)\max_{0\le j<56} c(mj\bmod d).
$$
The full shift list is invariant under subtraction of $\sigma$. The omitted terms consist of $T$ and the identity. This weaker test is invariant under translating $T$ and multiplying it by a unit. Multipliers through $\lfloor d/2\rfloor$ suffice by reflection. Sorting and moving the cut past each distinct residue gives all variances.

## Keeping the contribution of the free branches

Let $V$ be the $56t$ by $t$ matrix giving the label of each free vertex by a single one in its row. The raw Gram identity gives
$$
 \|NV\|_F^2+\|DV\|_F^2+\operatorname{tr}(V^tDV)
       =2\cdot56^2 t-\|(I_t\otimes\mathbf1_{56}^t)V\|_F^2.
$$
The last norm squared is at least $56^2$ by balancing each branch. The trace on the left is nonnegative, and the $A,B$ rows of $NV$ cost at least $2\cdot56t$ since each has $t$ integer counts summing to $t$.

Normalize the multiset as $a=(a_1,\ldots,a_t)$ containing zero. The actual shifts, after possibly multiplying all labels by a unit, are $a_j+k$ for some $k$. Multiplication by a unit preserves $\sigma$. For size $u$ and residue $r$ form the finite list
$$
 \mathcal H_u(r)=\{n\in\mathbb Z_{\ge0}^t:\ \sum n_j=u,\quad
                      \sum(n_j-1)a_j\equiv r\pmod d\}.
$$
Let $C_u(r)$ be any certified lower bound on the cost $\sum_n h_n\|n\|^2$ for nonnegative weights on this list with $\sum_n h_n n=\mathbf1$. For instance, any $w$ with $n\cdot w\le\|n\|^2$ for each listed $n$ gives the bound $\sum_j w_j$ just by summing.

On a rigid middle branch of shift $b$, the rows of $NV$ belong to $\mathcal H_t(b-\sigma)$. Their column totals are 56. On the free branches **together**, the rows of $DV$ belong to $\mathcal H_{t-1}(k-\sigma)$ and column totals are $56(t-1)$ by regularity of $D$. Dividing the Gram bound by 56 now requires
$$
 \boxed{\sum_b C_t(b-\sigma)+(t-1)C_{t-1}(k-\sigma)\le 110t-56.}
$$
Here $b$ runs over the rigid middle rows with multiplicity. The cut bound alone eliminates all indicated cases except $d=56,t=6$. For that case the 3,478,761 distinct six-sets containing zero leave 185,928 after the cut test. The 1,348 affine orbits all fail this last inequality, by at least $1.7121$ even after rounding the lower bounds down. The [output](check_shifts.out) includes unsuccessful tests on other parameters for comparison. Survival is only survival of necessary inequalities.

## The exceptional Fano pattern

For $d=7$ and all 52 supplied rows rigid, the surviving multiset is $k+u\{0,1,2,4\}$ with $u\ne0$. In fact **$k=0$**. Remove the translation and scale. Each internal neighbor triple has sum $k/u$ modulo seven, and over all such triples each of the four symbols has average multiplicity $3/4$. Scaling by two preserves the four symbols, so nonzero sums reduce to 1 and 3.

* For sum 1 the triples are $001,044,224$. Obtaining enough ones would put at least $3/2$ zeros in the mean triple.
* For sum 3 the triples are $012,111,244$. Zeros require proportion $3/4$ of the first and fours require $3/8$ of the last, exceeding one.

Thus each triple is $000$ or $124$. This is the Fano difference set since $\{1,2,4\}=1+\{0,1,3\}$, with the zero shift distinguished. The 56 zero-shift vertices form a union of even-walk classes in $D$. Every neighbor of a zero sees three zeros. A connected cubic graph would have either one even-walk class of size 224 or two of size 112, the latter by balancing the two sides of a bipartition. Hence $D$ is disconnected. In particular if $L+4I$ is nonsingular over the reals, [the component formula](../moore57_lines_20261228/FIELD.md#choosing-one-exchange-by-elimination) excludes this case and forces the same star conclusion under the edge bound.

There is an additional test on the retained side. Write $v_i$ for the indicators of the three nonzero labels $i\in\{1,2,4\}$ in this normalization. Then $D(v_i-v_j)=0$ by the triples. The differences have zero sum on each branch because $D$ acts invertibly on branch constants and preserves their orthogonal complement. Hence $N(v_1-v_2),N(v_1-v_4)$ are independent by $N^tN=56I$ on their span. Both are $-1$ eigenvectors of $L$ by $LN=J-N-ND$, zero on $A,B$. Indeed each $A$ column contains one of every free label and the inverse permutations on $B$ give the same property. Thus $L$ on branch contrasts must have a two-dimensional space of such vectors, an additional obstruction even when $L+4I$ is singular. The corresponding mod-71 changing coordinate $54L+62I$ has value 8 there, so these vectors lie outside the two root spaces.

## Reproduction

From this directory run

```sh
c++ -std=c++17 -O3 -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=all check_shifts.cpp -o /tmp/moore-check-shifts
/tmp/moore-check-shifts | diff -u check_shifts.out -
```

The [checker](check_shifts.cpp) uses integer arithmetic. It generates all sorted multisets containing zero with the multiplicity bound, keeps the lexicographically first affine representative after the cut test and restores **every** admissible translation before using the Gram bound. A rational tableau with extra unit columns of cost 10,000 finds the weights $w$. Only the separately checked inequalities on all original columns and the rounded-down dual sums enter the exclusion. Keep assertions enabled. No search over exteriors or assumption that an arbitrary table has a cyclic labeling is involved.
