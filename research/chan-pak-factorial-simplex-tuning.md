# Strong tournaments at the simplex scale, with prescribed low bits

**PROVED.** Fix $\rho>2$ and a compact interval $J\subset(0,\infty)$. There exists $\gamma>0$ such that for every sufficiently large $n$, every $c\in J$, and every prescribed odd residue $r$ modulo $2^{\lfloor\gamma n/\log n\rfloor}$, there are strong tournaments on **exactly** $n$ vertices, one approaching from each side, satisfying

$$
H(T)\equiv r\pmod {2^{\lfloor\gamma n/\log n\rfloor}},\qquad
\left|\frac{\rho^{n-2}}{(n-2)!}H(T)-c\right|
\le \exp(-\gamma n/\log n).
$$

In particular take $\rho=\pi$, $c=23$. Both scaled counts then lie strictly between $\pi^e$ and $e^\pi$. The distinction from the [uniform absolute gap theorem](chan-pak-uniform-three-tenths-window.md) is the prescribed size. The remaining absolute error here grows, so this proves no exact prescribed integer.

## Two path slots multiply, and a return arc adds the ordinary count

Let $d=n-2$. Given a tournament $B$ on $d$ vertices add $a,z$ with $a\to B\to z\to a$. This forces strength. Following the [two-slot construction](chan-pak-all-scale-two-public-vertex-overlap-decoder-padic-lattice-bridge.md), write

$$F(B)=\sum_{S\subseteq B} H(B[S])H(B-S),\qquad A(B)=2^{-|B|}F(B),\qquad H(\emptyset)=1.$$

A path using $z\to a$ has two ordered runs on $B$ (empties allowed). One avoiding it starts at $a$ and ends at $z$. Thus $H(T)=F(B)+H(B)$. All of $H,F,A$ multiply on ordered joins. In particular a singleton multiplies $F$ by 2 and leaves $A,H$ unchanged. A strong four-site block consisting of a transitive triple with an apex beating only the first vertex has $H=5,F=32,A=2$. This is an exact dyadic adjustment.

The factor $\rho^d/d!$ is the volume of $0<t_1<\cdots<t_d<\rho$, by the $d!$ orderings of a cube. Equivalently, integer staircase slices on a mesh of size $\rho/m$ have $\binom{m-1}{d}$ strictly interior choices, converging after rescaling to this volume. For each path the two chronological ends can be fixed at times $0,\rho$, independently of which vertices are the endpoints.

## A tunable block leaving the middle free

Take one apex over an ordered transitive word $b_1,\dots,b_m$, with bit one for an apex win. Denote this tournament by $C_b$. Each directed cycle must pass through the apex, so no two are disjoint. From [THM-002, the odd-cycle formula](../01-canon/theorems/THM-002-ocf.md) on the two randomly colored parts,

$$
A(C_b)=1+\frac14\sum_{i<j} b_i(1-b_j)
\left[(3/2)^{j-i-1}+(1/2)^{j-i-1}\right].
$$

Indeed a cycle has two endpoints on the word and an even subset of their intervening positions. With $t$ such positions selected, the probability that the $t+3$ vertices have a common color is $2^{-t-2}$. Its contribution is twice this probability. The even binomial sum gives the formula.

Let $\beta=3/2$, $u=2/3$, $m=3L$. Freeze the last $L$ bits to zero. Replacing the first exponential sum over $i<j$ by all pairs costs $O(m)$ since the wrong-order terms decay geometrically. The second exponential sum also costs $O(m)$. The full first sum factors as
$$
\frac{\beta^{m-2}}4
 \left(\sum_i b_i u^{i-1}\right)
 \left(\sum_j(1-b_j)u^{m-j}\right).
$$
The second parenthesis is $3+O(u^L)$. Consequently with $W=(3/4)\beta^{m-2}$ we have

$$A(C_b)/W=\sum_{i=1}^L b_i u^{i-1}+O(u^L)$$

uniformly in **all** middle $L$ bits. Any number in $[1,2]$ is approximated to this precision with $b_1=1$. Indeed possible infinite tails give the interval $[0,3]$ by the overlapping images $u[0,3]$ and $1+u[0,3]$. Choose the first bit one, then at each stage choose a covering interval and rescale. Truncation leaves at most $3u^L$.

By the [linear dyadic local law](../05-knowledge/results/tournament_one_apex_linear_dyadic_local_law_block_orthogonality_20261210.md), as used for [pinned ends](../05-knowledge/results/chanpak_joint_dyadic_local_magnitude_one_apex_20261210.md), the contiguous middle block alone realizes every odd residue of $H(C_b)$ modulo $2^{\lfloor L/8\rfloor}$ for all large $L$. To see the uniformity, for conductor $2^t$ on $(H-1)/2$ fit $\lfloor(L+1)/(2(t+1))\rfloor$ pairs of $t$-blocks with one spacer between consecutive blocks in this middle. Conditioning elsewhere leaves the same adjacent-block inner products. The cited orthogonality bound and its pointwise summation apply with $1/8<1/6$.

## Placing the blocks without using an extra vertex

Write $X=c\,d!/\rho^d$. Take $L=\lfloor\kappa d/\log d\rfloor$, with $0<5\kappa<\log(\rho/2)$. Reserve $5L$ vertices. On $s=d-5L$ vertices some tournament $B_0$ has $H(B_0)\ge s!/2^{s-1}$ by the expectation over independent fair edge directions. Hence $F(B_0)\ge (s+1)s!/2^{s-1}$ by cutting each Hamilton path at every position and recovering its cut. In particular $A(B_0)W\gg X/2^d$ for large $d$. Indeed the ratio is bounded below by a positive constant times $(\rho/2)^d d^{-5L}$ since $d!/s!\le d^{5L}$ and $W\ge1$ eventually.

From a nonempty $j$-vertex board $B'$ one can delete a vertex leaving $A$ at least $A(B')/j$. In each ordered two-run cover delete the first vertex of the first nonempty run and remember the run index. This gives $F(B')\le2\sum_v F(B'-v)$, proving the claim. Follow such deletions until the first $B_*$ with $A(B_*)W\le X/(n^2 2^d)$. This is reached since at the empty board $A=1$ and $X/2^d$ dominates $n^2W$. The crossing implies

$$n^2\le R=\frac X{2^d A(B_*)W}\le n^3 .$$

Use $b=\lfloor\log_2R\rfloor$ strong four-site blocks. Choose the first $L$ bits of the tunable block for $R/2^b$. The $3L+1$ vertices of this block and the $4b$ others fit with at least $L$ singleton slots remaining, since $4b=O(\log n)$. Fill exactly to $d$ by singletons. Take their ordered join with $B_*$ and the selected blocks to form $B$. Thus $F(B)=X(1+O(u^L))$ while $H(B)/F(B)\le2^{-L}$ by the singleton factors. Also $F(B)\equiv0\bmod 2^L$. The odd multiplier $H(B_*)5^b$ is invertible modulo powers of two. Use the free middle bits to set the residue of $H(B)=H(B_*)5^bH(C_b)$ before adjoining the two outside vertices.

This proves the approximation uniformly. To obtain strict inequalities on both sides, apply it to $c\pm(3/4)^L$ in a slightly larger compact interval. The displacement dominates $u^L$. Taking $\gamma$ sufficiently small gives the theorem. $\square$

## What Schanuel would change

The [conditional period independence argument](../05-knowledge/results/shannon_schanuel_joint_period_bank_tournament_pfaffians_20261212.md) concerns exact algebraic relations. Here $22.45<\pi^e<22.47<23<23.14<e^\pi<23.15$ follows already by rational series bounds. The normalized spectrum is dense in the limiting sense above throughout this interval, even with a prescribed growing dyadic modulus. No transcendence hypothesis is used. Under the linked independence assumption neither endpoint is itself a normalized value for $\rho=\pi$. Exact equality to 23 for any $d>0$ would already force $\pi$ algebraic.

**FINITE-EXACT checks.** Run `python3 04-computation/experiments/chan_pak_simplex_tuning.py` for the [checker](../04-computation/experiments/chan_pak_simplex_tuning.py). It compares the two-slot expression with direct paths for every binary word of lengths one through seven, checks dyadic scaling and the simplex constants by rational bounds, and exercises the free-middle approximation.
