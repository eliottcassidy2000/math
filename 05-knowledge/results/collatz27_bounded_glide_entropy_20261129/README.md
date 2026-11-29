# Bounded Collatz glides and exact narrow-band entropy near 27

This extends the [Collatz-27 density and delay note](../collatz27_delay_entropy_20261129/README.md). Inside the 58-bit cylinder, one can delay descent arbitrarily long while keeping the ratio to the start between 1 and 3 after the common prefix. Just above this minimum band, the extra freedom comes from independent two-bit swaps: an exact count, not an independence hypothesis about positive Collatz orbits.

## The lowest possible trajectory envelope

For n=27+2^58 q, use β=log_3 2 and b=37−58β, which lies strictly between 0 and 1. At suffix depth t let h_t=ceil(βt−b), with h_0=0. The increments e_t=h_t−h_(t−1) are 0 or 1, hence form a valid parity word. At every suffix prefix the odd count is exactly h_t. The multiplicative coefficient is 3^(b+h_t−βt) and lies in [1,3). This is the unique suffix word whose coefficient stays in [1,3) at every depth. The earlier parity coding gives a unique q residue modulo 2^t for each prescribed prefix.

For any fixed finite prefix these positive coefficients force T^(58+j)(n)≥n throughout. Actual iterates are below 3n for all sufficiently large positive lifts in its residue class. In the affine expression T^r(n)=(P_r n+C_r)/2^r, require n>C_r/(3·2^r−P_r) for each r=58,…,58+t. Every denominator is positive by the coefficient bound. This gives an infinite progression after discarding finitely many initial integers. The bounded-height claim starts at step 58. Earlier steps of the common prefix have different ratios.

At suffix step t, descent by the coefficient test requires h_t>h_(t−1). If the threshold does rise, take the above word through t−1 and append an even step. Its last coefficient falls below 1 for the first time. The earlier normalized-offset bound then guarantees actual first descent at that step on sufficiently large positive lifts. Thus the exact positive-relative-density first-descent times across the cylinder are
j=floor(o log_2 3)+1 for integers o≥37.
The first few are 59,61,62,64,65,67,69,70. Through step 4096 the earlier pointwise certificate rules out exceptional actual first descents at the other steps as well. Beyond that horizon the statement excludes them in relative density. The replay checks the threshold jumps through 1,200 suffix steps.

## A two-barrier estimate fixes the polynomial exponent of the surviving tail

The earlier parity-tree proof finds the exponential base but leaves a factor between t^(−3/2) and t^(−1/2). The exact order is
S(t)=Θ(t^(−3/2) exp(−Dt)),
where D=β log(2β)+(1−β)log(2(1−β)), as in the earlier note. Moreover the normalized factor t^(3/2) exp(Dt) S(t) cannot tend to a single constant. Its limsup divided by its liminf is at least exp(D).

For the upper bound, tilt the fair suffix bits to Bernoulli(β) and write Z_j=b+A_j−βj for height after j bits, where A_j is the number of ones. Under the tilted law the height increments have mean zero, bounded support, and nonzero variance. A specific word has fair-to-tilted likelihood ratio exp(−Dt) exp(−θ(Z_t−b)), where θ=log(β/(1−β))>0.

Fix an attainable endpoint y≥0. Divide the tilted walk into three blocks of comparable lengths. A surviving path must stay above zero on the first block started at b and on the reversed last block started at y. Their probabilities are at most C(1+b)/sqrt(t) and C(1+y)/sqrt(t), using the centered random-walk bound for staying above the barrier from a fixed starting height. These blocks are independent, and together fix the displacement needed in the middle. The required middle point has probability at most C/sqrt(t) by the maximum binomial atom. Thus the joint probability of survival and the endpoint y under the tilted law is at most C(1+b)(1+y)t^(−3/2). This is the three-block argument in the ballot literature. Apply it separately to the walk with negated increments for the reversed block. [Addario-Berry and Reed, Ballot theorems for random walks with finite variance, Lemma 3(iii) and upper-bound proof](https://arxiv.org/pdf/0802.2491)

The possible y are a unit-spaced shifted lattice at each t. Summing exp(−θy)(1+y) is uniformly bounded in its shift. This proves the matching upper bound. The earlier cyclic-rotation and Stirling argument supplies the lower bound. The same calculation gives a uniform exponential tail in terminal excess among surviving prefixes: the conditional probability of Z_t≥u is at most C(1+u)exp(−θu). In particular the dominant long-lived words end with bounded slack in probability.

At every plateau h_t=h_(t−1), every survivor has both continuations, so S(t)=S(t−1) exactly. Such plateaus are infinite because their frequency is 1−β. On them the ratio between consecutive normalized factors tends to exp(D)>1. The two-sided estimate bounds both factors away from zero and infinity, so this rules out a constant asymptotic prefactor. This oscillation is a consequence of the parity clock, with no assumption about positive-integer divergence.

## Every narrow-band choice is a disjoint 01-to-10 swap

For the suffix at depth $j$ write
$$
z_j=b+h_j-\beta j\in[0,1),\qquad h_j=\lceil\beta j-b\rceil .
$$
The coefficient of any surviving prefix is at least $3^{z_j}$ at that depth, because its odd count is at least $h_j$. The minimum word achieves all these bounds simultaneously. Moreover $\sup_j z_j=1$ by irrational rotation, so the constant 3 is sharp for arbitrarily long coefficient glides. For a fixed finite horizon the actual ratios along sufficiently large starts in the minimum word's progression approach this same envelope. For any smaller bound than 3, one cannot achieve arbitrarily long bounded glides **on arbitrarily large starts**: choose a finite depth where the minimum coefficient exceeds that bound, then use the earlier offset certificate through that depth. This assertion does not require settling any small starting value outside the resulting finite-horizon certificate.

Now prescribe a wider upper bound $B$ with $3\le B\le9/2$, and put $a=\log_3(B/3)\in[0,1-\beta]$. Keep the coefficient in $[1,B)$ at every suffix step, including depth zero. The allowed odd count at depth $j$ is always $h_j$, and it can also be $h_j+1$ exactly when $z_j<a$. No larger excess is possible.

The eligible depths $j\ge1$ are never adjacent. Indeed at $z_j<a$ the predecessor is $z_{j-1}=z_j+\beta$ and the successor is $z_{j+1}=z_j+1-\beta$, both in $[0,1)$, and neither lies in $[0,a)$. The entrance bit of the minimum word at $j$ is 0 and its exit bit at $j+1$ is 1. Taking the upper state at $j$ is therefore exactly the substitution $01\mapsto10$, or $0\mapsto1$ if the horizon ends there. Since eligible depths are separated, the choices are independent and these are all possibilities. Strict eligibility gives the same conclusion at the endpoint $B=9/2$.

At depth $t$, let $N_t(B)=|\{1\le j\le t:z_j<a\}|$. The exact number of length-$t$ suffix words staying in the band is
$$
2^{N_t(B)}.
$$
Every word corresponds to one residue out of $2^t$. At each fixed horizon the same count gives **relative density** $2^{N_t(B)-t}$ for the positive starts whose actual ratios stay in $[1,B)$ throughout the suffix. A successful coefficient word gives actual ratios in the band for all sufficiently large lifts, since there is a positive margin at every upper bound. A word with coefficient smaller than 1 eventually fails the lower bound on every sufficiently large lift. A coefficient at or above $B$ fails the strict upper bound even before allowing its nonnegative offset. Thus there is no reliance on a floating-point approximation to a boundary phase.

The irrational rotation has $N_t(B)/t\to a$. The 2-adic dimension of the infinite narrow-band coefficient tree is exactly $a$: the level-$t$ covers have $2^{N_t}$ cylinders, and independently assigning a fair choice to each eligible depth produces mass $2^{-N_t}$ per occupied cylinder. For example, at $B=3$ there is just one word at every depth, whereas at $B=4$ the dimension is $\log_3(4/3)\simeq0.26186$. At $B=9/2$ the dimension reaches $1-\beta\simeq0.36907$. This restricted tree is not the entire coefficient-survival tree of dimension approximately 0.950. Infinite 2-adic addresses here are not claims about divergent positive Collatz orbits.

Replay: `node replay.js` checks 1,200 threshold steps and compares the swap count against a direct two-state coefficient DP at upper bounds 3, 7/2, 4 and 9/2, using only exact powers and integer inequalities.
