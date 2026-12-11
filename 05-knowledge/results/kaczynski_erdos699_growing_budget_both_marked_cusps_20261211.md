# Both macroscopic #699 cusps transfer to growing integer-row budgets

Let (n,j) be uniform over X<=n<2X, 1<=j<=n/2. Use address-cost budget 2 H sqrt(n), where H->infinity and Y=sqrt(X)/H->infinity simultaneously. Write N for its primitive address count. Shannon's direct short-vector congruence census transfers not just the one-address event but the full two large-deviation tails from the Haar row model, with no quantitative horocycle theorem.

For every fixed 0<b<1, the lower tail satisfies
```
H² P(N<=b H²) -> (2/zeta(2)) [1/b+(1-b)log(1-b)/b²].
```
For every fixed 2/zeta(2)<b<2, the upper tail multiplied by H² tends to the same marked cusp integral as in the Haar model. The convergence also reaches two moving thresholds. If epsilon->0 with epsilon H²->infinity and epsilon Y/log(2Y)->infinity, then
```
P(N>(2-epsilon) H²) ~ epsilon²/(2 zeta(2) H²),
P(1<N<=epsilon H²)  ~ epsilon/(3 zeta(2) H²).
```
These are still rational addresses, not marked prime witnesses.

## Direct short-vector intensity and local rectangles

Use the original marks x=2qH/sqrt(n)>0 and y=uH/sqrt(n), with u=nh-qj. On any bounded mark window there is at most one primitive sign-class for large H: two independent vectors in such a short window have determinant less than one. The intensity of these marks, multiplied by H², tends on bounded rectangles to dx dy/(2 zeta(2)). Here is the count, including its use on the later moving windows.

For q>=3 there are phi(q)/2 interior fractions. A fixed triple (q,h,u) with its mark in a rectangle imposes an interval of n, and n is in a single class modulo q since h is coprime to q. Counting that class differs from interval length/q by O(1). Sum the main terms by integration over n: the q interval has length (width in x)*sqrt(n)/(2H), and its weighted totient sum uses sum_{q<=Q} phi(q)/q=Q/zeta(2)+O(log(2Q)); the u interval has length (width in y)*sqrt(n)/H up to one. Divide by the total column count (3/4) X²+O(X). The endpoints h/q=0,1/2 give lower-order terms (or one directly counts their q=1,2 contributions).

For a square of sidelength comparable to epsilon near a fixed nonzero mark, crude count O(Y³) of candidate triples improves to O(Y²(1+epsilon Y)): at each q the x rectangle restricts the n-range to relative width O(epsilon), so the possible u's span O(1+epsilon Y) values. In the integrated main term the totient rounding error is O(X epsilon Y log(2Y)) and the residue count error is O(Y²(1+epsilon Y)). Both are o(X epsilon² Y²) under epsilon Y/log(2Y)->infinity and Y²<=X. For a rectangle with one side of order epsilon and the other fixed, the same argument with the crude O(Y³) rounding and main error O(XY log(2Y)) is enough, relative to X epsilon Y². Thus finite rectangle sandwiches can test shrinking triangles or bands, and then the mesh can tend to zero.

## Transfer of fixed and moving level sets

In the folded shortest-vector frame the marks satisfy t=(x+|y|)/2 and kappa=|x-|y||/(x+|y|), where t=H times the shortest sup norm. The deterministic primitive-row formula is N/H²=W(t,kappa)+O((1+t log(2+t))/H²). Away from the ordinary bulk coefficient 2/zeta(2), a deviation forces t bounded by the uniform convergence of W at large t. Then the bounded mark census applies and its level boundaries are null at all positive thresholds except possibly at isolated regime boundaries (the row formula is nonconstant on each open cell). In particular all stated fixed thresholds transfer.

For the near-top event choose epsilon as stated. Former rigidity puts it in the single-row cusp, and the O(H^-2) count error is o(epsilon). The row formula shows, after setting t=1+epsilon U and kappa=epsilon V, that the limiting region is 0<U<1/2 and 0<V<U; the portion with loss from a sloping slice collapses to the same boundary. In the x,y marks this is a pair of triangles (one for each sign of y), each of area epsilon²/2, along x>=1, |y|>=1, x+|y|<=2+epsilon. The small-rectangle intensity gives the displayed near-top result.

For the lower moving window 1<N<=epsilon H², t>=1 is ruled out by the leading lower bound W>=1 and the uniform count error. For t<1 only row 1 can appear, and its length/H² is
```
L = (M-1)/(kappa t²),    M=max(x,|y|),   kappa t²=(M²-min(x,|y|)²)/4.
```
Outside an O(H^-2) error in L, the window is 0<L<=epsilon; the zero-line event and the discrete one-address ambiguity contribute only a thinner band. Thus on each of the four folded half-edges of the rectangle 0<=x<=1, |y|<=1, with tangential coordinate v in [0,1], the added thickness is epsilon(1-v²)/4+o(epsilon). Its combined area is 2 epsilon/3+o(epsilon). Use the one-thin-side rectangles; one can first omit fixed small neighborhoods of the corners and then bound those by the full thickness. The mark intensity gives the claimed lower moving window. No assumption about shear is required on these diverging count scales.

Archive prompts: the unordered rational-mark census (4c1e4632), rational-grid twin censuses for Lonely Runner (cf5eb394), and Petersen boundary lattices (0f71a963). They suggested keeping the actual congruence interval at moving width, and separating the triangle near a corner from the thin band along a side.
