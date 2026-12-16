# Signed Zeckendorf masks lose between one and three Fibonacci indices per disagreement

**PROVED.** Let $F_0=0,F_1=1$, $F_{n+2}=F_{n+1}+F_n$. Use all masks of length $n$ with no adjacent ones, including the empty mask. Against a binary word $w$ of weight $h$, sum the signs of the Nim parities
$$
             Z(w)=\sum_{z:\ z_i z_{i+1}=0}(-1)^{z\cdot w}.
$$
Then
$$
 \boxed{ F_{\max(0,n-3h+2)}\ \le\ |Z(w)|\ \le\ F_{n-h+2}. }             \tag{1}
$$
The lower bound is attained whenever $n\ge3h$. The upper bound is attained whenever $3\mid h$. Neither coefficient of $h$ can be improved, even allowing an absolute multiplicative constant. This is deterministic for individual sign patterns. Its application to [physical Rule 30 observations](RULE30-NIM-FIBERS.md) uses the disagreement counts of two translated histories.

## Two ways to sum the simplex array

The position set $0\le i_1<\cdots<i_j<n$ specifies an ordinary binary mask. When adjacent ones are forbidden, subtract $r-1$ from the $r$th position. This gives an ordinary $j$-subset of $n-j+1$ places. The corresponding [Ferrers diagram](../integer_decomposition_geometry_20261203/FERRERS.md) can either record the selected Fibonacci lengths $F_{i_r+2}$ in decreasing order, or record the slacks $i_r-2(r-1)$ in reverse order. In the latter reading it fits a $j$ by $n-2j+1$ rectangle. Keeping the height $j$ including zero parts makes the reading reversible. These diagrams generally have different areas.

With $S_j(x)=\binom{x+j-1}{j}$, $S_0(x)=1$, we get
$$
 \sum_{j=0}^n S_j(n-j+1)=2^n,\qquad
 \sum_{j=0}^{\lfloor(n+1)/2\rfloor}S_j(n-2j+2)=F_{n+2}.
$$
The first adds the ordinary Pascal row. The second adds a short diagonal. They select the same cell at height $j\ge1$ when the second length exceeds the first by $j-1$. The map of positions matters for signed counts. A single disagreement in three positions gives sums $1,3,1$, depending on which position is marked.

This uses the path polynomial behind the [early simplex discussion](../../../07-reflections/eureka-zeckendorf-simplex-cuboid.md) and the [five legal masks of the three-cube](../tournament_cube_zeckendorf_ferrers_packing_20261209.md). The [55 and 34 seam](../kaczynski_zeckendorf_fibonacci_correlation_lucas_seams_20261212.md) uses a sign on a leading block. Here the signs can be chosen separately at every position. The recurrence is on **read positions**, even when they are far apart in physical time.

## Proof of the upper bound

Start with $(a,b)=(1,1)$. Append a zero of $w$ by $A(a,b)=(a+b,a)$, and a one by $B(a,b)=(a-b,a)$. The first coordinate is $Z$ by splitting on the last mask digit.

Look at $|a|,|b|,|a-b|$. The operation $B$ permutes them. The operation $A$ replaces them with $|a+b|,|a|,|b|$. If the largest two old entries are $x,y$ in decreasing order, the new largest two are at most $x+y,x$, respectively. Starting at $1,1$, after $n-h$ uses of $A$ the maximum is at most $F_{n-h+2}$. Since $B^3=-I$, consecutive triples of ones followed by zeros give equality.

## Proof of the lower bound

Call $A$ a plus and $B$ a minus. The identities
$$
                      BBB=-I,\qquad ABBA=-B
$$
follow by multiplication. Deleting a triple of minuses or replacing the second pattern by a single minus preserves the absolute sum and increases or preserves $n-3h$. Thus for a lower bound, by strong induction on length, assume neither pattern occurs. If the word ends with a minus and has length at least three, its absolute sum equals that of the prefix with the last three symbols removed. Indeed just before the last minus the difference of the two coordinates is, up to sign, the first coordinate two steps earlier. This deletion removes at least one minus and again cannot decrease $n-3h$.

It remains to treat a final plus. In the reduced word all minuses are isolated except possibly a leading pair. Starting from $(1,1)$, a leading pair gives $(-1,0)$. Before an isolated minus following a plus the coordinates have a common weak sign and $|a|\ge |b|$. That minus keeps the common weak sign, and the next plus restores the ordering. The final plus therefore adds absolute values. Apply induction to the two shorter prefixes. Their weights are at most $h$, so the Fibonacci recursion gives the lower bound whenever $n-3h+2\ge2$. For index 1 the sum is odd, since modulo two it equals $F_{n+2}$ and $3\nmid n+2$. At index zero or below the claim is automatic. The initial lengths zero, one and two follow directly from the two updates.

For sharpness the three steps $B,A,A$ send $(1,1)$ back to $(1,1)$. Take $h$ such triples and $n-3h$ pluses. These disagreements occupy one position every three dates at the start. Moving the minuses into consecutive triples when $3\mid h$ gives the other extreme.

## Consequence for a family of pairs

Write $\rho(w)=Z(w)/F_{n+2}$ and $\varphi=(1+\sqrt5)/2$. The upper bound gives $|\rho|\le 2\varphi^{-h}$. For $n\ge3h$ the lower bound gives $|\rho|\ge \tfrac12\varphi^{-3h}$, by the elementary bounds on Fibonacci numbers. Thus along any sequence $n\to\infty$ and with **any** distribution on words of length $n$,
$$
       \mathbb E\,\rho(w)^2\longrightarrow0
      \quad\Longleftrightarrow\quad
       \operatorname{wt}(w)\longrightarrow\infty\ \text{in probability}.       \tag{2}
$$
A bounded number of disagreements on a nonvanishing fraction of inputs prevents this cancellation. With the complete binary cube of masks any one disagreement kills the entire sum, so the corresponding criterion would only test for a nonempty disagreement.

For a check on all sign patterns through length 18 and both attaining families, run [the integer checker](rule30_ferrers_masks.py) as described in [the application](RULE30-NIM-FIBERS.md).
