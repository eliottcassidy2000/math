# How many squares can a binary contact trade remove?

**PROVED with finite-exact constants.** Keep the projection of the [778,680-square chart](../moore_square_trades_20261129/PRIMITIVE.md) onto 28 sheets per branch. Allow an independent exchange of the two lifts of every projected contact. Among these \(2^{44,688}\) possible sign assignments exactly **\(2^{29,792}\)** are triangle-free. Every one has at least **587,674 physical squares**. Even after dropping the projection restriction, any square-free, triangle-free board on these same rooted coordinates must send at least **24,761 individual contacts outside their prescribed two-element target blocks**, spread over at least **443 distinct interbranch matchings**. Both bounds apply when all within-block choices are free.

## Exact legal moves from three-step return

The 57 branches have 28 quotient sites each. A branch-pair permutation is a translation mod 28. Above each of its 28 contacts choose independently how to match two labeled sheets. Write its sign as a bit. A triangle of quotient contacts has two triangle lifts when its three bits sum to zero. If the sum is one it has a single six-cycle lift. Thus the full triangle restriction is a binary linear system with right-hand side one. A square uses four distinct branches and survives twice precisely when its four bits sum to zero. Root and head edges cannot lie in either kind of short cycle. [Earlier return formula and Hopf comparison](../moore_two_sheet_returns_and_collatz_20261129/README.md)

There are 14,896 projected triangles. Repeatedly choosing the first available variable belonging to a single remaining triangle eliminates all 14,896 equations on distinct pivots. The other 29,792 physical variables are free. Back substitution gives a basis for the allowable changes, each switching at most eight projected contacts. The inherited chart is a strict minimum on all these directions **and every sum of two**. A basis-coordinate flip increases the physical count by at least six. For disjoint lists of affected squares the gains add. For intersecting lists, the exact joint gain removes twice the signed contribution of the shared squares. The checker covers 5,887,084 interacting pairs; their least increase is 16. Thus there is no square-neutral move in this entire one- and two-coordinate neighborhood. The statement uses this specific basis. [Basis construction and exhaustive pair check](contact_lift.cpp)

## The two diagonals must agree

Group the 55 two-step routes on each pair of branches by their displacement mod 28. For one bin with \(r\) routes and one starting quotient site, each intermediate route selects a bit. Two such routes of equal bit give a surviving square. If the direct edge also lands in this bin, triangle-freeness forces every indirect bit to be opposite the direct bit. Otherwise the \(r\) routes may use both signs. The minimum collision count for this isolated bin is \(\binom{\lfloor r/2\rfloor}{2}+\binom{\lceil r/2\rceil}{2}\), or \(\binom r2\) in a direct bin. Multiplying by 28 starting sites and summing these minima gives 540,876 physical squares. The two lifts of each surviving square cancel the two appearances from its diagonals in this formula.

A square seen as a collision at one diagonal must be a collision at its other diagonal. There are 35,218 closed squares of branches and 28 translates of each on the quotient board. Give the two diagonals of each such branch square nonnegative integer weights adding to 512. For a branch bin \(b\), define \(L_b\) as the minimum total weight of its equal-bit pairs over all its partitions into the two signs. In a direct bin every pair has equal bit. The weights apply to every translated copy; the minimizing partitions may vary freely among copies. For every binary lift,
\[
                 Q\ \ge\ {28\over256}\sum_b L_b .
\]
Indeed, a surviving translated square has total price 512 and contributes two physical squares. Taking the minimum in each bin gives a lower bound. The proof retains the shared square even when the provisional minimizing choices at different diagonals disagree.

Begin with both weights 256. On one square, transfer integral price between its two diagonals. At either bin, tabulate the conditional minima for this pair receiving equal or opposite signs. This makes its minimum a piecewise-linear function of the transfer, so the sum of the two minima can be increased without changing the total price. One hundred sweeps in the [integer replay](diagonal_bound.cpp) give \(\sum L_b=5,373,015\). Rounding up to an even number gives 587,674. The final pass recomputes every local minimum from its actual admissible partitions and checks the price sum of every square. This bound is specific to the fixed quotient. It puts no limit on changes of quotient by the simultaneous trade search.

## How much of the quotient must a solution break?

Now include the direct route in its displacement bin. A bin with \(n>2\) routes has excess \(n-2\). In an exact board all 56 direct and two-step routes from a fixed physical source to a distinct target branch must reach different sheets. At most two can still land in a prescribed pair. At least \(n-2\) must therefore use a contact violating its original mod-28 displacement, even when every sign in every strip can change.

Give each excess bin a nonnegative integer weight \(w_b\). Charge every strip on every route of that bin with \(w_b\), giving strip loads \(\ell_e\); set \(D=\sum w_b(n_b-2)\). For a fixed bin and route, letting the starting sheet range over all 56 sites uses each contact on a strip of that route exactly once, by bijectivity in the *new* board. The property of violating the quotient is unchanged on reversing a contact. Summing all demands yields
\[
          56D\le\sum_e \ell_e\,d_e,
\]
where \(d_e\) counts the forward contacts of the new matching \(e\) that violate its prescribed displacement. The [certificate](quotient_weights.txt) gives \(D=442,143,097\), \(\max\ell_e=999,999\). Taking ceilings gives at least 24,761 such contacts and 443 strips. This measures changes of the quotient itself. The [earlier full-edge certificate](../moore_square_trades_20261129/ALGEBRA.md) concerned a different board and allowed any deleted edge to meet its demand.

The same counting argument gives a **trade-off before the final step**. Write \(E=\sum d_e\), and let a triangle-free board still have \(Q\) squares. Among routes faithful to the quotient, every route beyond the two available slots contributes at least one pair collision. Each physical square can pay for at most two such incidences, one at each diagonal, each weighted by at most \(w_{\max}=525,712\). Thus
\[
                 56D\ \le\ 999999\,E+1051424\,Q .
\]
In particular a board at 215 squares already needs at least 24,534 displaced contacts across 439 strips relative to this table. At the 110-square profile required by the [ordinary last switch](../moore_square_trades_20261129/LAST-SWITCH.md) it needs at least 24,645 across 441. These are distances to the inherited quotient on fixed coordinates; the [37-strip final-repair bound](../moore_two_sheet_returns_and_collatz_20261129/README.md) measures a different distance to a hypothetical Moore endpoint.

From this directory run the following. The final bound uses only Python's standard library; the optional creation of the weights uses SciPy.

~~~sh
c++ -O3 -std=c++17 contact_lift.cpp -o /tmp/moore-contact-lift
/tmp/moore-contact-lift ../moore_square_trades_20261129/shifts_778680.txt 1 /tmp/moore-signs.txt
c++ -O3 -std=c++17 diagonal_bound.cpp -o /tmp/moore-diagonal-bound
/tmp/moore-diagonal-bound ../moore_square_trades_20261129/shifts_778680.txt 100
python3 -B quotient_distance.py
~~~
