# High-altitude synchronized packets have a deadline-independent quota

2026-12-26. Followup to the [synchronized-pair signed occupation identity](https://github.com/eliottcassidy2000/each-problem/commit/4358d5efe00f9d64c45bebdcb3b49e57ebe9b722), using the [curved-ballot critical occupation bound](https://github.com/eliottcassidy2000/math/commit/3844263126c50542a1b0a797536f76738cc8e80b). The supplied paper's unrestricted large-deadline synchronization quota remains open. This proves a uniform quota for actual high-altitude, distinct presynchronization paths, even for unequal odd counts and arbitrary deadlines.

Use shortcut T. At a root x define F_x(j)=2^j/3^{k_x(j)}, E_x(j)=T^j(x)F_x(j), S_x(t)=sum_{j<t}F_x(j). We have the exact identity S_x(t)=4(E_x(t)-x)+F_x(t)-1. Let H=H_2(log_3 2) and for sufficiently large M put delta(M)=C M^(H−1)/(log M)^(3/2), the uniform carry taper. If a distinct trajectory prefix stays above M, the multiplicative odd-step product gives

    1 <= E_x(t)/x <= exp(delta(M)).

The endpoint need not be distinct from earlier states for this finite carry identity; distinctness of the premeeting states is enough for the reciprocal bound.

## 1. A common time, common endpoint, but possibly different clocks

Suppose actual positive roots x_1,...,x_r have T^t(x_i)=z at a common time t, and each premeeting path is distinct and stays above M. Write k_i=k_(x_i)(t) and W=z 2^t. Then exactly

    E_(x_i)(t)=W/3^k_i,
    W exp(−delta(M))/3^k_i <= x_i <= W/3^k_i.

Thus the packet is contained in disjoint narrow geometric bands if M is large enough that delta(M)<log 3. If two roots x<y have odd-count difference d=k_x−k_y, then

    | log(y/x) − d log 3 | <= delta(M).

In particular for x,y in [X,2X], delta(M)<log(3/2) forces d=0, even without a count-tie requirement in the definition of a common-time meeting. The packet then has diameter at most 2X(exp(delta(M))−1)=O(X delta(M)). This refines the area-based lower bound on count mismatches, with no finite bit-source transfer or deadline hypothesis.

For an arbitrary packet inside [X,Y], the possible counts occupy at most 2+floor(log_3(Y/X)) consecutive values once delta(M)<log 3. Each associated band has width <=C Y delta(M) times its geometric factor. Summing band widths and allowing one integer for every band gives

    r = O(1+log(Y/X)+Y M^(H−1)/(log M)^(3/2)).

This is a common-time packet quota, independent of t. In particular it covers the synchronized paper's stronger common-count definition. It cannot cover packets whose premeeting paths already repeated or entered low altitude.

## 2. Pair quota allowing different meeting deadlines

For any X>=1 restrict to distinct pairs x<y in [X,2X] that have *some* common-time join, with the two premeeting paths distinct and staying above M, regardless of the chosen deadline for each pair. If M is sufficiently large, the preceding two-root ratio test forces equal counts at each join, and the possible y for each x occupy at most C X delta(M) integer positions above x. Consequently

    # such ordered-by-size pairs <= O(X^2 M^(H−1)/(log M)^(3/2)).

The absolute constant is uniform in the time bank. If M is fixed this is just a restricted estimate; if M grows it is o(X²). In particular at a finite deadline t<=lambda log_2 X, lambda<1, the deterministic lower bound x_j>=x/2^t>=X^(1−lambda) gives a permissible high-altitude floor (if distinctness holds) and hence the corresponding explicit power saving. This is not necessarily an improvement over the short-deadline parity cylinder counts; its advantage is that the bound stays valid at arbitrarily long deadlines in the high-altitude nonrepeating subpopulation.

## 3. Scaled signed area for an unequal-count join

For a pair x<y and d=k_x(t)−k_y(t) let U=3^d, possibly a positive rational if d<0. At a common-time meeting F_y(t)=U F_x(t), E_y(t)=U E_x(t). The telescope gives the exact area target

    U S_x(t)−S_y(t) = 4(y−U x)+1−U.

Conversely at a count-defect d this signed area target is equivalent to equality of the endpoints, by subtracting their telescopes. The terminal correction 1−U is essential: it disappears at a count tie but not on a power-of-three offset. Every prefix position with k_x(j)−k_y(j)=d contributes zero to this scaled area. Define J_d={j<t:k_x(j)−k_y(j)!=d}, r_d=|J_d|. Combining the full-window floor with both the pointwise and critical reciprocal tails yields

    |4(y−U x)+1−U|
       <= C max(U x,y) min(r_d/M, M^(H−1)/(log M)^(3/2)).

The all-deadline part needs only the actual reciprocal taper applied to each positive distinct premeeting path. At d=0 it strengthens the earlier mismatch-position receipt, but a rare selected source can still evade all short-residue probability bounds. For general d this is a scaled area obstruction and explicitly distinguishes the reference level of the mismatch walk from its ordinary zero.

## 4. Least counterexample consequence (conditional on its existence)

Assume there is a least positive nonterminating seed n (ordinary Collatz or the hypothetical positive nontrivial periodic case interpreted carefully). In the escaping nonrepeating case, any root y whose trajectory meets that of n inherits its future; every state of either trajectory must then be nonterminating and at least n by minimality. At a first common-time meeting, if both premeeting paths are distinct, take M=n. For y in [n,2n], the clock tie is therefore automatic for sufficiently large n, and every possible partner satisfies

    0< y−n <= C n^H/(log n)^(3/2).

All such first synchronous mates across arbitrary deadlines lie in that one bounded-width interval, not a fresh packet for each deadline. If y or n had reached a smaller state it would terminate, contradicting the meeting with a nonterminating future. When the least counterexample lies on a nontrivial cycle, the no-repeat hypothesis may fail before a common-time hit; the above case distinction cannot be omitted.

This does not itself show that a synchronization bank always supplies a mate larger than the stated range or a smaller origin for n. That would be the missing extraction theorem, not a consequence of the mismatch clock's fair increments or the low-area rarity bound.

Archive links: [full-clock discrepancy](https://github.com/eliottcassidy2000/each-problem/commit/bbc1f7904992e3f324c549765ea4564e1c5ccc86), [critical moment and integrated drift](https://github.com/eliottcassidy2000/math/commit/3844263126c50542a1b0a797536f76738cc8e80b), [lateral first-hit compiler](https://github.com/eliottcassidy2000/math/blob/3844263126c50542a1b0a797536f76738cc8e80b/research/collatz-lateral-first-hit-joins-dyadic-ternary-compiler.md), [mismatch-walk area budget](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan-collatz-mismatch-walk-area-budget.md). Keep the exact count-defect mark and the literal positive trajectory floor; the formal residue-word area cannot replace either.

Ordinary Collatz and the unrestricted large-deadline synchronized-pair quota remain open.

## 5. Stronger one-leg signed shifted ray, including asynchronous meetings

For the shortcut clock, (4x_j+1)F_j increments by F_j at every step, even or odd. In particular V_x(t)=(4x_t+1)F_x(t)=4x+1+S_x(t). At an arbitrary common terminal reached after t_x,t_y shortcut steps, put U=F_y(t_y)/F_x(t_x)=2^(t_y-t_x)3^(k_x-k_y). Then the exact asynchronous area target is

    U S_x(t_x) - S_y(t_y)=4(y+1/4-U(x+1/4)).

The shifted ratio (y+1/4)/(x+1/4), not just y/x, decides the sign of the responsible occupation. If the right side is positive, charge only times on the smaller-scaled x leg with U F_x(j)>F_y(j) on the common prefix and its own unmatched tail (if t_x>t_y). The y leg can be arbitrary. Assume the x prefix is distinct and the charged x sites stay >=M; its carry normalization is bounded by Cx and the curved-ballot reciprocal taper gives

    y+1/4-U(x+1/4) <= C U x M^(H-1)/(log M)^(3/2).

If the right side is negative, exchange x and y and divide by U. The argument uses only the physically paying sites on the responsible leg, not a height bound for the other leg or even for its own nonpaying sites. On synchronous unequal-count meetings, the charged common window is precisely one strict side of k_x(j)-k_y(j)=k_x(t)-k_y(t). This is a one-sided extension of the equal-count area quota.

For the corresponding unshifted logarithmic ray, exact normalized carries give log(y/x)-log U=log(E_x/x)-log(E_y/y). Thus for a fixed positive rational ray a/b outside the multiplicative group generated by 2 and 3, if the responsible leg of the log difference is distinct and stays >=M, then |log(a/b)-u log2-v log3|<=delta(M), with u=t_y-t_x and v=k_x-k_y. As |v|=O_(a/b)(1+|u|) once the gap is small, the classical explicit linear-form bound of [Matveev, Izv. Math. 64 (2000)](https://doi.org/10.1070/im2000v064n06ABEH000314) supplies constants c_(a/b),K_(a/b)>0 for which the nonzero log difference is at least c_(a/b)(1+|u|)^(-K_(a/b)). Combine the two bounds to deduce

    1+|t_y-t_x| >= c'_(a/b) M^((1-H)/K_(a/b)) (log M)^(3/(2K_(a/b))).

This is a true positive-power lower bound on asynchronous lag at a FIXED nonsmooth rational ray; the exponent from a general linear-form theorem can be extremely small and the argument is not uniform in a growing rational height. Exact 2/3-unit ratios lie outside the nonzero-log-form hypothesis. No such power bound is claimed for arbitrary changing rays. The quantitative height and responsible-leg hypotheses, rather than mere parity compatibility, drive the exclusion.
