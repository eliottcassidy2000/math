# Exact coupled dyadic square-grid price at every square order

Shannon found the exact coupled valuation 70 for the five-by-five #885 grid. The same local problem has a closed answer for every order n≥3. For distinct \(x_i\in4\mathbb Z_2\) and distinct square nodes \(y_j\in\mathbb Z_2^2\), with every \(x_i+y_j\) a 2-adic square,
\[
 \min v_2(V_xV_y)=
 \begin{cases}
 17,&n=3,\\
 39,&n=4,\\
 6\binom n2+2\displaystyle\sum_{i=0}^{n-1}v_2(i!),&n\ge5.
 \end{cases}
\]
The all-odd rail attains the third line. This is a local theorem; it does not assert that the sums are integer squares.

Write \(C(n)=\binom n2\), \(F(n)=\sum_{i<n}v_2(i!)\), and \(G(n)=C(n)+F(n)-(n-1)\) for n≥1. The minimum for n free nodes in one 2-adic ball of step \(2^a\) is \(aC(n)+F(n)\). For a translated square rail of step \(2^a\) it is \(aC(n)+G(n)\), by the square factorial Vandermonde formula. Set G(0)=0 when a count is empty. Set \(A(n)=6C(n)+2F(n)\).

## Row constraints and all large orders

With all y odd, x is in 8Z₂, while all y are in 1+8Z₂; the two normalized packets are free and attain A(n). In a mixed parity grid, x is first forced into 16Z₂: odds give x divisible 8, and using any even y excludes x≡8 mod16. Call an even y low if its valuation is 2 and high if it is divisible by 16. Low even columns force x into 32Z₂; if a high column is also present they force x into 64Z₂, because x≡32 mod64 makes x+y_high either 32 or 48 mod64, neither square. With q odd columns and e=n−q even:

| mixed columns | lower bound |
|:--|:--|
| all even columns low | \(5C+F+3C(q)+F(q)+5C(e)+F(e)\) |
| all even columns high | \(4C+G+3C(q)+F(q)+4C(e)+G(e)\) |
| both low and high | \(6C+F+3C(q)+F(q)+2C(e)+G(e)\) |

Unindexed C,F,G use n. For the middle row, anchor at one high column and divide the x-sums by 16 to get a square rail. Cross-parity y differences have valuation zero.

A useful elementary identity is that \(S(n)=\sum_{i<n}s_2(i)\) is superadditive, and \(F=C-S\). For each digit separately, its number of ones on any interval of e integers is at least the number on [0,e): remove whole periods and minimize the remainder by placing it at the start of the zero block. Summing digits gives \(S(n)\ge S(q)+S(e)\). The middle mixed bound minus A(n) is therefore at least
\[
 n^2/5+5(e-2n/5)^2-2n-2e+2
 \ \ge\ (n^2-14n+9)/5 .
\]
It is positive for n≥14; the first mixed row is stronger. The last row minus A is at least \(n^2/2-5n/2+1\), positive for n≥5.

If all original y are even, divide the sums by four. If the new square columns have mixed parity, the new row is forced even (an odd row would be 1 or 5 mod8 by the even squares and then fail against an odd square), then forced into 16Z₂ as above. This gives at least \(9C+2F-(n-1)\). If the new square columns are all odd, their original y cost is \(5C+F\). The new rows are either 0 mod8 or 3 mod4; splitting r and n−r gives total at least \(7C+F+3C(r)+F(r)+2C(n-r)+F(n-r)\), no smaller than A by superadditivity of S. If the new square columns are all even, anchor one scaled square to bound rows by \(2C+G\); the columns cost \(4C+G\), so the total is \(8C+2F-2(n-1)\), also at least A for n≥2.

## The remaining finite rail cases, without a large residue search

For the all-high mixed row, divide by 16 on that subgrid. If its new square columns are mixed, rows are divisible by 16 in this scale, giving original row cost \(8C+F\). If they are all odd (case Hodd), split the new rows into r from 0 mod8 and n−r from 3 mod4. The bound is
\[
 4C+3C(r)+F(r)+2C(n-r)+F(n-r)
   +3C(q)+F(q)+7C(e)+F(e).
\]
If they are all even (case Heven), the lower bound instead is
\[
 4C+G+3C(q)+F(q)+6C(e)+G(e).
\]
Substitution of the displayed formulas for 7≤n≤13 shows no bound below A(n). For n=3 these rail bounds and the preceding cases are at least 17. At n=4 the only bound below 39 is Heven with q=e=2, giving 38. Its initial column spacing is six; valuation six forces all anchored scaled rows even, adding 2C(4), valuation seven is impossible, and valuation at least eight already adds two, by the Heven argument below. To verify the finite comparison, compute F from F(0)=0 and F(j+1)−F(j)=j−s₂(j); for n=7,...,13 the minimum differences from A in Hodd are (0,3,2,5,6,9,14) and in Heven they are (1,4,6,10,13,18,25). The all-low mixed differences are (3,7,8,10,14,18,21); the other cases have the analytic bounds above.

At n=5,6 the only bounds below A are q=n−2,e=2 in Hodd and Heven. In Hodd, already-divided columns are odd squares. Let h≥3 be their difference valuation in the /16 coordinates. If h=3, no odd row exists because division of its two even sums by four would give squares differing by valuation one. If h=4, those two squares must both be even (odd square differences cannot have valuation two); if h=5 they must both be odd (otherwise divide both by four and get valuation one). In either case all odd rows then lie in one fixed class mod8, not merely mod4, paying an extra C(n−r), as well as h−3 extra in the two columns. At h≥6 the two columns alone pay at least three extra. The sub-A starting bounds in Hodd are 67 at (n,r)=(5,2), 69 at (5,3), and 104 at (6,2),(6,3); the corrections just given bring each to at least A (70 or 106).

In Heven those same starting bounds are 67 and 104, with original two-column difference valuation at least six. At valuation six, the two scaled squares after /16 differ by valuation two, so all scaled rows anchored at one column must be even squares, adding \(2C(n)\). Valuation seven is impossible because square differences never have valuation one. Valuation at least nine already adds three. At valuation eight only n=5 still needs a check: the difference at /16 has valuation four, excluding anchored squares of valuation two (divide by four and compare odd squares mod8). The permitted anchored squares are 1 mod8 or 0 mod16, costing at least \(3C(a)+4C(5-a)\ge13\), versus G(5)=11. This supplies the remaining deficit. This last check is the same local obstruction that removes [Shannon's would-be 69 case](https://github.com/eliottcassidy2000/math/commit/50e6ffba22bbb2a034273d949f9a3a0150f859c9).

For n=3 take x=(48,128,240), y=(1,9,16); for n=4 append x=256 and y=25. Their /16 sums on the even column are odd square units or literal squares, and all the odd sums are 1 mod8. The valuations are 17 and 39 respectively. This proves attainment in every order.
