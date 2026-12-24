# The one-alphabet test at two inverse descents

**Further results.** The [positive graph criterion](DIAMOND.md) uses (2) below to give an all-size obstruction. [Insertion and finiteness](INHERIT.md) give a finite forbidden-subsequence characterization, with an explicit [six-pattern list for two returns](R2.md).

**PROVED using the cited formulas.** Each one-alphabet Schubert coefficient at exactly two inverse descents has the form $c q^b$ with $c$ a nonnegative integer. A signed recurrence on pairs of permutations computes all the $c$ directly from the rotation heights. This gives an algorithmic criterion in the exceptional stratum of [Defant, Question 6.2](https://arxiv.org/abs/2612.35056). It involves no expansion of the stationary weight in monomials, enumeration of Schubert structure constants, or bound on the trace degree. The number of pairs can be large.

Together with [the higher-descent construction](THREE.md) and [Long, Theorem 2](https://hexagonmath.org/pdf/2612.06708v1), we get two distinct conclusions for a cyclic representative starting at 1. Write $L=\operatorname{des}(w^{-1})$.

* **Single grade.** Every nonzero $c^w_{\sigma,\mathrm{id}}(q)$ occupies a single grade if and only if $L\le2$.
* **Multiplicity-free at $q=1$.** The reduced weight at $u=0$ is multiplicity-free if and only if $L\le1$, or $L=2$ and every surviving entry of the recurrence below is at most 1. For $L\ge3$ a single coefficient is at least $L-1$.

The two conclusions differ even on the eight-particle example in Defant. Its repeated coefficient is $2q^2$. For comparison the two-alphabet example $13524$ in Long has a repeated coefficient $1+q$ that disappears at $u=0$.

## Input and output

Use the heights $H_1,\ldots,H_m$ of Long §1.1, in nondecreasing order. They lie in $[2,n-1]$ with at most $h-1$ copies of $h$. Define
$$
 T_i=i+H_i,\quad \lambda_j=\#\{i:T_i\le j\},\quad
 p_j=H_j+\lambda_j,\quad f_j=p_j-j,\quad c_j=n-j+\lambda_j.
$$
Let $C$ have Lehmer code $(c_1,\ldots,c_m,0,\ldots)$. Assume $L=2$. Equivalently, for $a=H_1$ we have $a<m\le a+H_{a+1}$ by the return times of particle $n$. Set
$$
 r=\lambda_m,\quad b=H_r,\quad h=H_{a+1},\quad K=n+r-h,
 \qquad l_i=p_{T_i}-h\quad(1\le i\le r).
$$
Then $1\le r\le a$, $\lambda_r=0$, $b\le h$, and $1=l_1<\cdots<l_r<K$. Let $U\in S_b$ have code $(H_i-i)_{1\le i\le r}$ padded by zeros. Use right-to-left permutation composition throughout.

Maintain integer weights on pairs $(A,B)\in S_b\times S_K$ with $A$ increasing after position $r$. Start with weight one at $(U,\mathrm{id})$. For $i=1,\ldots,r$ in order, visit $j=K-1,K-2,\ldots,l_i$ in order. Use the previous table as the input for each visit.

1. Copy every entry, keeping its weight.
2. If $B_j<B_{j+1}$, also send weight from $(A,B)$ to $(A(s,t),Bs_j)$ for each **downward Bruhat cover** $A(s,t)$ with $s<t$, $i\in\{s,t\}$ and increasing tail after $r$. Use the same sign for $i=s$ and the opposite sign for $i=t$. The cover test is $A_s>A_t$ with no intermediate position carrying a value strictly between the two.
3. Sum at equal pairs and discard zero totals. Only test multiplicities after the final visit and the following filter.

**Filter and output.** Start with $\Omega=A\oplus\mathrm{id}_{h-b}\oplus B$. From $j=r+1$ through $m$, take the entry at $p_j$ to position $j$ by shifting the intervening entries right. Reject if the chosen value is smaller than any entry it crosses. At each increase of $\lambda_j$ also require a new maximum among the first $j$ entries. Finally require the tail after $m$ to be increasing. For the resulting permutation $\rho$ output
$$
 \sigma=\rho C^{-1},\qquad
 c^w_{\sigma,\mathrm{id}}(q)=\mathrm{weight}(A,B)\ q^{\ell(B)} .
$$
Different surviving pairs have different output indices. All unlisted coefficients are zero. In particular when $r=1$ the expansion is always multiplicity-free. In that case each subset of a single descending row produces a different $B$ (its support records the subset), and each allowed lowering at position 1 is unique since the remaining tail must stay sorted.

## Why the trace separates

Fix $\sigma$ and write $\rho=\sigma C$. By Long (4) we require $\operatorname{Inv}(\rho)\subseteq\operatorname{Inv}(C)$, with inversions by position. This forces support in $[n+r]$ and an increasing tail after $m$. Indeed $C$ fixes all later positions and has sorted tail. Its first $m$ choices form an interval, with a new maximum at 1 and each increase of $\lambda$, and a new minimum otherwise. All entries of that interval invert every one of the $n+r-m$ remaining positions in $[n+r]$. Thus the new-maximum and final-tail tests above are exactly inversion containment, as in Long Lemma 7.

Apply Long's Lemmas 5–6 in the **monomial** trace basis. The factor $y^\alpha$ used to take the trace involves only $y_1,\ldots,y_r$. All divided differences for $j=m,\ldots,r+1$ pass through it. They either kill $\mathfrak S_\rho$ or give a single $\mathfrak S_\Omega$ by moving entry $j$ to $p_j$ using only descents. These operations invert the crossing tests of the filter. Moreover $\Omega$ is increasing on positions $r+1,\ldots,p_{r+1}$, since at each step the sorted block to the right is preserved and extended (equivalently use the block symmetry of Long Lemma 5).

The remaining operator $P$ applies $\partial_j,\ldots,\partial_{H_j-1}$ in order for $j=r,\ldots,1$. It uses just the first $b$ slots. Long's alphabet word starts with those $b$ ordinary letters. Its extra letters $v_i$ occur at positions $h+l_i$, strictly beyond $b$. At $u=0$ all ordinary slots after $b$ are zero. Summing $q^{|\alpha|}y^\alpha[v^\alpha]$ places $q y_i$ in slot $h+l_i$ **before** applying $P$. Hence
$$
 c^w_{\sigma,\mathrm{id}}(q)=
 \left.P\,\mathfrak S_\Omega(y_1,\ldots,y_b,0,\ldots,
      q y_1,\ldots,q y_r,\ldots)\right|_{y=0},                 \tag{1}
$$
where the repeated letters occupy exactly the indicated slots, with zeros elsewhere after $b$. This is the partial trace mechanism of Long Lemma 8 applied at the last returned index $r$. On polynomials in the first $b$ variables $P|_{y=0}$ extracts $[\mathfrak S_U]$. Indeed only an index sent to the identity survives evaluation. Undoing the swaps from the identity selects the entry at $H_j$ in the then sorted suffix, giving code $H_j-j$.

### Separation of the simple generators

Use the nilCoxeter formula of [Fomin and Stanley, (2.2), (2.4) and Theorem 2.2](https://www-math.mit.edu/~rstan/pubs/pubfiles/94.pdf). The row for slot $i$ in ambient size $N$ is
$$
 (1+y_i u_{N-1})\cdots(1+y_i u_i).
$$
Here $u_j$ is a nilCoxeter generator, unrelated to the second alphabet. It acts on the right by $s_j$ if length increases, and by zero otherwise. Multiplying rows in increasing order of slot gives $\mathfrak S_\Omega$ as the coefficient at $\Omega$.

Split after slot $b$ in (1). Each length-additive factorization $\Omega=A'B'$ contributes a first factor $\mathfrak S_{A'}(y_1,\ldots,y_b,0,\ldots)$ and a polynomial in $y_1,\ldots,y_r$ from the later rows. The latter uses only generators indexed **strictly above $h$**. We may restore the trailing variables in the first factor before applying $P$ and evaluating all variables at zero, because $P$ does not touch them.

For a contribution to survive, $A'$ must belong to $S_b$. Indeed multiply $\mathfrak S_{A'}$ by each monomial of the later polynomial and use Monk's rule, expressing $y_i$ as the difference of consecutive initial sums. All chains to $U$ are upward Bruhat chains. Reading them backwards from $U$, a downward swap cannot leave $S_b$ since every inversion lies within the first $b$ positions. This also proves the assertion for signed intermediate terms. Thus the two factors act on disjoint blocks, leaving just one possible split $\Omega=A\oplus\mathrm{id}_{h-b}\oplus B$. The initial sorted block of $\Omega$ implies $A$ increases after $r$ because $p_{r+1}\ge b$.

Define $Z$ of length $K$ by $Z_{l_i}=y_i$ and zeros elsewhere. The separated formula is
$$
 \boxed{\displaystyle c^w_{\sigma,\mathrm{id}}(q)=q^{\ell(B)}
   [\mathfrak S_U]\ \mathfrak S_A(y)\mathfrak S_B(Z).}        \tag{2}
$$
This proves the single-grade assertion. The index $\Omega$ and hence the pair are recovered uniquely from $\rho$. Conversely a pair passing the filter inverts the tail moves and satisfies all the input tests. The degree condition is automatic for a nonzero entry.

Finally the adjoint of multiplication by $y_i$ in the Schubert coefficient pairing is precisely the signed downward rule above, by subtracting the Monk rules at cuts $i$ and $i-1$. Restriction to indices increasing after $r$ is valid at every step because polynomials in the first $r$ variables form a subring with exactly that Schubert basis. These adjoints commute because the multiplications commute. Applying them to $U$ along the selected factors of the nilCoxeter rows of $\mathfrak S_B(Z)$ gives exactly the table recurrence, proving the criterion. The sign cannot be replaced with an unsigned path count.

## A binomial family through the first exception

For $k\ge2$, $2\le a\le k+1$, $n=4k$, set $b=k+2$, $h=2k+1$ and take
$$
 H=(a,b,\underbrace{h,\ldots,h}_{b},h+2,h+4,\ldots,h+2(k-1)).
$$
Then $m=2k+3$, $T_2=b+2$, $T_3=m+1$, $r=2$ and $(l_1,l_2)=(1,2)$. All heights meet their capacities. Let $A$ start with $1,a+1$ and finish with the unused elements of $[b]$ in order. Take $B=s_2s_4\cdots s_{2k}$ in $S_{2k+1}$.

The filter passes. Before $T_1$ the insertions take the largest unused entry in the initially sorted segment from position 3 through $h$. At $T_1$ the new maximum is $h+1$ and then the largest remaining small entries are used until $T_2$. From $T_2$ on, $p_j$ runs over $h+2,h+4,\ldots,h+2k$. Each position supplies its value plus one, a new maximum. Removing these entries leaves an increasing tail.

We have $\mathfrak S_A=h_{a-1}(y_1,y_2)$, the complete symmetric polynomial, by the Grassmannian formula. The commuting generators of $B$ give $\mathfrak S_B(Z)=(y_1+y_2)^k$. For any homogeneous polynomial $g$ of degree $a+b-3$ the prefix functional is
$$
 [\mathfrak S_U]g=[y_1^{a-1}y_2^{b-2}]\,(1-y_1/y_2)g
$$
by the two-slot version of Long Lemma 5 at zero. As $(1-y_1/y_2)h_{a-1}=y_2^{a-1}-y_1^a/y_2$, (2) gives exactly
$$
 c^w_{\sigma,\mathrm{id}}(q)=\binom{k}{a-1}q^k .
$$
In particular **every integer $k\ge2$ occurs at one alphabet**, by taking $a=2$. With $k=a=2$ this is Defant's $14237568$ and code $(1,5,6,6,2,2,1,0,0,0)$. With $a-1$ near $k/2$ it grows exponentially despite only two returned letters. Thus $r=1$ is the last uniform multiplicity-free guarantee of the form $r\le R$ in this stratum.

## Every Littlewood–Richardson coefficient in one alphabet

**PROVED.** For any $r,D\ge1$, let $\lambda,\mu,\theta$ be partitions inside $D^r$ with $|\theta|=|\lambda|+|\mu|$. For every $n\ge 5r+3D$ there is a single state with exactly two inverse descents, depending only on $n,r,D$, and explicit indices for which
$$
 c^w_{\sigma,\mathrm{id}}(q)=q^{|\theta|}c_{\lambda\mu}^{\theta}.       \tag{3}
$$
Use the [Schubert formulas of Macdonald, (4.6)–(4.8)](https://math.soimeme.org/~arunram/Resources/NOSPC4SchubertPolynomials1.html) and the ordinary Schur multiplication rule as in [the two-alphabet calculation](GRAM.md).

Put $a=r+D$, $h=a+2r$. Take the following four successive groups of heights.
$$
 \underbrace{a,\ldots,a}_{r},\qquad
 \underbrace{h,\ldots,h}_{a},\qquad
 h+1,\ldots,h+r,\qquad
 h+r+D+1,\ldots,h+2r+D .
$$
The largest height is at most $n-1$, and the repetition caps hold. We have $m=a+3r=T_{r+1}-1$, $T_i=a+i$ for $1\le i\le r$, $b=a$ and $l_i=i$. Thus this really has two moves of $n$. Write $\delta=(r-1,r-2,\ldots,0)$ and $N_i=D-\theta_{r+1-i}$. Let $A$ have dominant code $\delta+N$, padded by zeros, in $S_a$. Let $G_\lambda$ in $S_{r+D}$ have code $(\lambda_r,\ldots,\lambda_1)$ padded by zeros, and define $G_\mu$ likewise. Take
$$
 B=\mathrm{id}_r\oplus G_\lambda\oplus G_\mu
$$
with trailing fixed points as needed.

Before the returns, the insertions take the last unused entries in the sorted segment $r+1,\ldots,h$ of $\Omega$. At the returns they take $h+1,\ldots,h+r$, which are new maxima. Next they take the first $r$ entries of the shifted $G_\lambda$ and then the first $r$ entries of the shifted $G_\mu$. Indeed $p_j=H_j+r$ for those last two groups, and earlier insertions never move positions beyond their source slot. Within each shifted block the selected entries increase and are larger than everything to the left. All unused parts of the blocks are sorted and occur in increasing block order. Thus the filter passes for every choice of shapes.

By the Grassmannian and direct sum formulas,
$\mathfrak S_B(Z)=s_\lambda(y_1,\ldots,y_r)s_\mu(y_1,\ldots,y_r)$.
The first factor in (2) is $y^{\delta+N}$ and $U$ has code $\delta+(D^r)$. Apply the longest divided difference on the first $r$ slots to the Schubert expansion in (2). It acts injectively on surviving indices and sends the two staircase-shifted monomials to $s_N$ and $s_{D^r}$ respectively, by the alternant formula. The symmetric factors pull out. Thus (2) takes the coefficient of $s_{D^r}$ in $s_Ns_\lambda s_\mu$. The complementary partition identity makes this $c_{\lambda\mu}^{\theta}$. Explicitly $s_N(y)=(y_1\cdots y_r)^D s_\theta(y^{-1})$ by reversing alternant columns. The constant term inner product with density $\prod_{i\ne j}(1-y_i/y_j)/r!$ makes Schur functions orthonormal by expanding the two alternants, so pairing against the rectangle cancels the determinant factor and pairs $s_\lambda s_\mu$ against $s_\theta$. This proves (3).

### Size and scope

In the tableau construction of [GRAM](GRAM.md#many-tableaux-in-a-single-grade), set $D=5r-4$ and $(\lambda,\mu,\theta)=(\alpha,\beta,L)$. Formula (3) gives a single grade of size at least $3^{\binom{\lfloor r/2\rfloor}{2}}$ for every $n\ge20r-12$. Conversely Defant (22) gives
$$
 F_w(1)\big|_{x=\mathbf1,u=0}=\#\operatorname{MLQ}(w)
 \le\prod_{j=1}^{n-1}\binom nj\le 2^{n(n-1)}.
$$
The denominator $\eta_w(\mathbf1,0)$ equals 1. Long's positivity and the positive integral evaluations of Schubert polynomials bound each grade and each multiplicity by this total. Hence the **one-alphabet maximum is $2^{\Theta(n^2)}$**, both at exactly two inverse descents and without a descent restriction.

The same scale holds at every fixed $L\ge2$. For $L>2$ and $n\ge5r+3D+L-2$, append the heights $5r+3D,\ldots,5r+3D+L-3$ with each new height $H$ repeated $H-1$ times. Each block moves $n$ exactly once since the enlarged suffix starts with an untouched letter and all but that letter move. Use the original $\rho$ supported on $[5r+3D+r]$ and insert each further entry from position $p_j$ to $j$ in increasing order of $j$. The remaining tail stays sorted. At every new return $p_j$ strictly exceeds the original support bound and all previous source slots, so it supplies a new maximum. Recompute $C$ and $\sigma$. As in Long Lemma 7 the last code at each peeling step equals $f_j$, so the leading term is the only one contributing and exactly undoes the insertion. This preserves the whole coefficient, including its grade. The upper bound applies without any restriction on $L$.

## Holding the number of returned letters fixed

For **each fixed $r\ge2$** the maximum among two-descent states with $\lambda_m=r$ is $2^{\Theta_r(n)}$. For the upper bound there are at most $rK$ table visits. At a visit each path can stay, use one of at most $r-1$ swaps internal to the first $r$ positions, or use one crossing into the sorted tail. There is at most one crossing choice since the outgoing value must occupy its unique sorted position. Hence even the total absolute path count is at most $(r+1)^{rK}$.

For the lower bound take $k=\lfloor(n-1)/4\rfloor$ in the binomial family, $a=1+\lfloor k/2\rfloor$, and assume $k$ large enough that $r\le a$. Start from the index at size $4k$. Append $r-2$ moves of height $4k$, keeping the new size $n$. The new move numbers are exactly $T_3,\ldots,T_r$ since the original $H_i$ equal $2k+1$ for $3\le i\le r$. Thus $\lambda_m=r\le a$ and the number of inverse descents is still two. Insert the new entries as in the preceding proof. Their positions $4k+3,\ldots,4k+r$ exceed the original support $4k+2$. The preserved coefficient is $\binom{k}{\lfloor k/2\rfloor}q^k$. This proves the lower bound and distinguishes fixed $r$ from unrestricted $r$ at the same descent count.
