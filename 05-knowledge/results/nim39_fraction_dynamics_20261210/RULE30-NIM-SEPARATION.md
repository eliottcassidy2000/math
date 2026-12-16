# Which rank could force four-read cancellation?

**PROVED.** The [four-read test](RULE30-NIM-HESSIAN.md) and unbounded rank of the original [collision triangle](RULE30-NIM-TABLE.md) are independent for abstract binary words. Even the optimal order of the fourth moment allows rank one on that triangle. But the four-read test does force unbounded ranks on the **same triangle with extra row addresses** specified below. It also forces the ranks of time shifts of individual pure collision columns to grow along a subsequence. None of these implications assumes independence of Rule 30 collisions.

## The missing addresses

Let $U_i(t)=c(t+2^i)\oplus c(t)$, $0\le t<2^i$. For Rule 30 these are exactly the nonlinear terms in the [Lean recurrence](Rule30NimCurrent.lean). At width $k$, make a cut after $b$ low bits. Write $t=x+2^b y$ with $0\le x<2^b$, $0\le y<2^{k-b}$. Define two binary matrices
$$
 D(x,y)=c(x+2^b y)\oplus c(x),\qquad
 L(x,y)=U_i(x+2^b y-2^i)\quad(y>0),
$$
where $i$ is the highest position set in $2^b y$, and take $L(x,0)=0$.
The arguments of $U_i$ lie inside its triangle. Then
$$
 \operatorname{rank}_{2}L=\operatorname{rank}_{2}D.
$$
Indeed each $L$ column is the XOR of its $D$ column and the one with the highest digit cleared. Conversely add along the path to zero. This is invertible on the nonzero columns. The original rectangle of the collision triangle keeps just the columns $y$ of weight one. Here each lower address preceding the highest set bit is retained.

Write $a,d$ for the sizes of the two disjoint test groups $I,J$. At a basepoint $t$ put $H_t(i,j)=(-1)^{c(t)\oplus c(t_i)\oplus c(t_j)\oplus c(t_{ij})}$, using subscripts for digit flips. Recall the normalized fourth moment
$$
 \eta_k=\mathbb E_t\|H_t H_t^\top\|_F^2/(ad)^2
 =1-(1-1/a)(1-1/d)(1-R_k)
$$
with $R_k$ the signed four-read average on distinct pairs. Choose the cut splitting $I$ as equally as possible. Use the side containing at least half of $J$ and the opposite side of $I$. Let $\gamma$ be the product of the two retained fractions, at least $\lfloor a/2\rfloor/(2a)$. If $r$ is the binary rank of $L$ at this cut, then
$$
                   \boxed{\eta_k\ge \gamma^2 2^{-r}.}                 \tag{1}
$$

For the proof, the full sign matrix $X(x,y)=(-1)^{c(x+2^b y)}$ has real rank at most $2^r$, since $D$ has at most $2^r$ distinct columns and the removed $c(x)$ merely flips rows. For **each** $t$ the retained corner submatrix of $H_t$ is a submatrix of $X$ or its transpose up to sign changes. Its squared Frobenius norm is $\gamma ad$, so its sum of fourth powers of singular values is at least $(\gamma ad)^2/2^r$ by Cauchy. Deleting rows and columns cannot increase this sum. For instance removing rows subtracts a positive semidefinite matrix from the column Gram, and removing columns can be treated by transposition. This proves (1). Keeping the cut in the argument matters even when $I,J$ interleave.

For separated low and high groups the [two Cauchy inequalities](RULE30-NIM-HESSIAN.md#from-two-bit-displacements-to-unrestricted-rectangles) give the stronger bound $\eta_k\ge P(X)$, with $P(X)=\|XX^\top\|_F^2/2^{2k}$. In the [signed cut convention](../../../research/rule30-rank-current.md), $1/P(X)$ is effective rank. It can be measured via [staircase tournaments](../../../research/rule30-rank-tiling.md) or [eight-way Collatz sampling](../../../research/rule30-rank-mergers.md). The [restart signs](../../../research/rule30-rank-wedge.md) give a sufficient condition. For a shell with a fixed leading one apply the cut argument to the restricted word $c'(t)=c(2^k+t)$ on its free digits. Effective rank is at most real rank, hence at most $2^r$ for the anchored binary rank $r$ of that word. Divergence forces those binary ranks to grow. The leading digit and the addresses preceding the highest free bit both matter. This does not give rank growth on the 17-by-17 sampling pattern.

### A single-column consequence

Let $P_i$ be the maximum binary rank of an ordinary Hankel matrix $(U_i(u+v))_{0\le u<m,0\le v<n}$ with $m+n-1\le 2^i$. Suppose $P_i\le q$ for all sufficiently large $i$. Then $U_i$ has a periodic continuation on
$$
                    q\le t<2^i-q
$$
with period dividing $M=\operatorname{lcm}(1,\ldots,2^q)$. Indeed take $q+1$ columns and $2^i-q$ rows and use a nonzero column relation with greatest index $e\le q$. The resulting order-$e$ word matches at least $2^i-q$ samples. Its shift orbit spans dimension at most $q$, so its transient has length at most $q$ (successive images of the linear shift stabilize) and its period at most $2^q$.

For $q\le x<2^b-q$, each address used for $L(x,y)$ is in the indicated interior. Thus the entire row of $L$ depends only on $x\bmod M$ there. For all sufficiently large cuts $b$ the number of distinct rows is at most $M+2q$. The same bound holds for $D$, so $X$ has real rank at most $M+2q$. The proof above gives $\eta_k\ge\gamma^2/(M+2q)$ for growing groups. In particular even a subsequence of four-read cancellation forces unbounded $P_i$. The converse is false.

## Sharp hostile examples

**Optimal-order four-read decay, yet rank one across exponents.** For an integer $t$ write $t_i$ here for its digit in position $i$. Define
$$
 g(t)=\bigoplus_{i<j} t_i t_j\langle i,j\rangle_2,\qquad
 c(0)=0,\qquad c(2^h+x)=g(x)\quad(0\le x<2^h),
$$
where the binary dot product is on the indices. This just removes the highest bit before evaluating $g$. Then $U_h(x)=g(x)\oplus c(x)$ independently of $h$. The triangle admits a completion of rank one, and it is nonzero, for instance at $x=10$.

For $g$ the mixed derivative sign matrix is a submatrix of a Walsh matrix of order $K=2^{\lceil\log_2 k\rceil}$. Thus $\eta_k(g)\le K/(ad)$. For a uniform $k$-bit word let $h$ be its highest occupied position, using $h=-1$ for zero. Unless one of the four sampled positions is at least $h$, deleting that highest bit makes no difference to the mixed four-read product. Indeed the removed quadratic terms are affine in the lower bits. The expected number $k-h$ is at most two. The probability of touching those positions is $\le4/a+4/d$. It follows that $\eta_k(c)=O(1/k)$ whenever both groups have linear size. This is optimal in order by the rank bound $\eta_k\ge1/\min(a,d)$. In particular $c$ is nonperiodic and balanced by the four-read theorem. So one cannot prove unbounded *original* rank just from four-read cancellation, even with this rate.

**Arbitrary thin rectangles with or without cancellation.** For any widths $w_i\le 2^i$ with $w_i/2^i\to0$ prescribe **all** the bits $U_i(x)$ for $x<w_i$, in any pattern. Starting with any reference word, work upwards in $i$ and set $c(2^i+x)=c(x)\oplus U_i(x)$ on this range. No later prescription changes an earlier one. At most $\sum_{i<k}w_i=o(2^k)$ bits change below $2^k$. Each corner in the four-read average is uniform. Thus the signed average changes by at most eight times the changed fraction.

For instance take $w_i=i+1$, prescribe $U_i(x)=[i=x]$, and start with the zero word. On exponents and row labels $n,\ldots,2n-1$, all addresses are legal for $n\ge1$. Unspecified values below the diagonal may be arbitrary, but the diagonal entries are one and the entries at $x<i$ vanish. The square is invertible for every $n$. Yet the sequence has density zero of ones and $R_k\to1$ for every choice of two groups. With the same prescriptions and $g$ as the reference word, the changed fraction is $O(k^2/2^k)$, and $\eta_k=O(1/k)$ for linear-sized groups. Prescribing all zeros works equally well for this latter conclusion.

Even the pure time-shift ranks $P_i$ can be large with no cancellation. Start with zero, choose $w_i=2i+1$ for $i\ge3$, and prescribe $U_i(x)=[x=i]$ on that interval. The Hankel matrix of size $i+1$ is the reverse identity. The resulting word still has zero density of ones.

**What this leaves to Rule 30.** The constructions exploit freedom to specify one new shell at a time. An arbitrary binary word is a center trace of Rule 30 if the left half of the initial row can be chosen freely, including choice of the center at time zero. With the right half fixed, the new input at $-n$ first reaches the center at time $n$ as a single XOR, so choose it inductively. Consequently even the actual nonlinear recurrence and the [four-read collision formula](RULE30-NIM-HESSIAN.md) cannot by themselves settle the seed problem. Equality with the pure current on the whole triangle uses finite propagation from the single seed. A proof for that seed must retain a restriction on how the initial zeros populate new shells.
