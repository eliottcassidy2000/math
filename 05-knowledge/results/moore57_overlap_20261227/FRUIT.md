# A Moore graph from unsigned differences on the 17-table

## No orientation or prescribed positions required

**PROVED.** A degree-57 diameter-two Moore graph exists if and only if there are 3,250 words in $(\mathbb Z/17)^{3250}$ with the following property. In the difference of every two words, **two coordinates belong to $\{\pm1\}$, 112 belong to $\{\pm2\}$, and all others vanish**. The signs, the two distinguished positions and the association of words to coordinates are all free. The same equivalence holds at any modulus $m\ge7$. Existence remains **OPEN**.

For the forward direction use the columns of $2A+I$ for the adjacency matrix $A$. At the two named vertices the difference has size one. Adjacent vertices have 56 further neighbors apiece and none shared. Nonadjacent vertices have one common neighbor and 56 exclusive neighbors apiece. This gives the profile.

**Recover the positions.** At a single coordinate, all values lie in three consecutive residues. Indeed, after translating one value to zero the lifts to $[-2,2]$ must have span at most two, since differences 3 and 4 cannot occur for $m\ge7$. Use one bit to indicate the middle residue. Two words disagree in this bit exactly at differences $\pm1$. Thus the binary words have mutual Hamming distance two. Translate the first binary word to zero. The other 3,249 supports are distinct pairwise intersecting two-sets, hence a star (two intersecting edges and an edge missing their common point force a triangle of at most three edges). The star uses every position. Undoing a common binary translation leaves the unit vectors.

At each coordinate exactly one word has exceptional bit. Permute coordinates so that word $i$ is exceptional at $i$. Subtract the exceptional value from that entire coordinate. This yields an **integer** matrix $K$ with words as columns, zero diagonal and all other entries $\pm1$. The lifts preserve the difference sizes.

**Recover the signs.** Write $n=3250$, $J=\mathbf1\mathbf1^\top$, $r=K\mathbf1$. The two diagonal positions contribute zero to the inner product of distinct columns, and the 112 opposite signs each reduce the score by two. Hence
$$
 K^\top K=225I+3024J,\qquad 225+3024n=3135^2.
$$
It follows that $KK^\top$ has eigenvalue $3135^2$ along $r$ and 225 on its orthogonal complement. Since $\|r\|^2=n\cdot3135^2$,
$$
 KK^\top=225I+3024\,rr^\top/3135^2 .
$$
Its diagonal is 3249, so every $|r_i|=3135$. Negate rows to make all row sums $-3135$. Multiplying by $K^\top$ shows all column sums are $-3135$ as well. Every column difference now sums to zero. Its 112 entries $\pm2$ sum to zero modulo four, forcing its two entries $\pm1$ to be opposite. Those entries are $-K_{ij}$ and $K_{ji}$, so $K$ is symmetric.

**Recover the graph.** Write $K=2A+I-J$. Then $A$ is symmetric, zero-diagonal and binary with row sums 57. Squaring gives $A^2+A=56I+J$. Thus adjacent vertices have no common neighbor and nonadjacent vertices have exactly one. This finishes the converse. The construction makes the [matching restrictions](../moore57_eleven_20261227/HOLONOMY.md) necessary for any such word set.

## Real and imaginary copies of the two signed maps

Use the [ghost convention](../simplex_tournament_mod18_20261205/GHOST-COLLATZ-TWIN-RAILS.md) on $\mathbb Z\cup i\mathbb Z$, fixing zero. Write $z=e n$ with $n>0$ and $e\in\{1,-1,i,-i\}$. Send $z$ to $z/2$ for even $n$, and to $(3z+\bar e)/2$ for odd $n$. On the real rays this is positive Collatz and negative $3x-1$. Reading the signed coefficient of $i$ on the imaginary rays gives positive $3x-1$ and negative Collatz. The two magnitude maps are the shortcuts $T_\pm$ with odd rule $(3n\pm1)/2$. This is a choice of axes with only the origin shared.

The [two odd tables](../../../research/collatz-two-sided-odd-tables-one-bit-seam-eighth-density.md) and [prime-power return tests](../odd_euler_product_collatz_returns_20261204/README.md) distinguish an arrow from a closed path. In a multiplication table mod odd $m$, halving is a permutation. A prescribed word of $k$ shortcuts with $s$ odd inputs has affine form $(3^s x+b)/2^k$. It has exactly $g=\gcd(2^k-3^s,m)$ fixed residues if $g\mid b$, otherwise none, by one linear congruence. Conjugating all signs by negation changes $b$ to $-b$ and preserves the count. In the old example with $2^{11}-3^5=5\cdot19^2$ and $b=5\cdot19\cdot56$, all prime tables admit closure and the composite table $19^2$ rejects it. The parity word still needs its own input bits.

**When can doubling represent the imaginary unit?** For odd $m>1$ there is a power $u=2^a$ with $u^2=-1\bmod m$ exactly when all primes $p\mid m$ have the same $v_2(\operatorname{ord}_p2)=b\ge2$. Passing from a prime to a prime power only multiplies the order by a power of that prime, by binomial expansion. If the local order is $2^b t$ with $t$ odd, then $2^{2a}=-1$ requires $2a$ to be an odd multiple of $2^{b-1}t$ since the unique element of order two locally is $-1$. Conversely choose $a=2^{b-2}$ times the least common multiple of the odd parts of the local orders.

If one also demands power-of-two doubling period, this is precisely $m\mid F_j=2^{2^j}+1$ for one $j\ge1$. Then $u=2^{2^{j-1}}$ works. Every nonzero residue has period $2^{j+1}$, since the half-period negates it. A Fermat prime gives a field, but the rotation works even for a composite divisor. The coprime tables 5 and 17 each work, while 85 fails the common-exponent test. A scalar projection $a+ib\mapsto a+ub$ loses the ray label. Keeping both $a\pm ub$ recovers both components by division by 2 and $2u$.

**Graph consequence.** On the sum-zero module of any candidate, the [Moore recurrence](../moore57_eleven_20261227/DIGITS.md) gives $(2A+I)^2=225I$. For $m=F_j$, $j\ge2$, the matrix
$$
 R=(u/15)(2A+I)
$$
squares to $-I$, commutes with $A$ and negates the dot product. Here $F_j\equiv2\bmod 3,5$. Thus the word differences above, scaled by $u/15$, are the images of the elementary differences under a quarter-turn. In contrast, for $m=11,55,57$ no polynomial in $A$ squares to $-I$ on that module. Indeed $I,A$ are independent there by applying them to $e_x-e_y$ at a third vertex adjacent only to $x$. Reduce the polynomial identity modulo $X^2+X-56$ and evaluate the zero remainder at 7. This would give a scalar square root of $-1$, impossible modulo 11 or 3 respectively. This restriction concerns polynomial actions only.

## The signed graft and the missing ternary test

In the [one-arc construction](../../../research/chan-pak-figurate-operations-and-moore-transition.md#a-physical-arithmetic-operation), $H$ counts Hamiltonian paths of a tournament and $Q$ its ordered two-path covers with empty parts allowed. For at least two vertices $4\mid Q$. Indeed every induced subtournament has odd path count (the [odd cycle expansion](https://arxiv.org/abs/2307.05569) gives the parity), so pairing complementary subsets gives twice a sum of an even number of odd terms. Thus $6Q\pm H\equiv\pm H\bmod24$.

For $s=\pm1$ and $x\equiv s\bmod8$, the quotient $(x-s)/6$ is integral exactly if $x\equiv s\bmod3$, and then it is a multiple of four. Also $v_2(3x+s)=2$. These are the [two different gates](../../../research/fermat-collatz-eight-phase-and-exact-dyadic-offset-gate.md). At $x=57,55$ the named quotients both equal $56/6$. For the graft, the two residues are $1,7$ in some order with both named quotients integral exactly when $H\equiv\pm1\bmod24$.

There is a stronger dynamical reading. For an even center $c>H>0$, run $c+H$ under $T_\epsilon$ and $c-H$ under $T_{-\epsilon}$. Their parity sequences agree for **exactly** $v_2(2c)$ entries, counting the inputs first. Negating the lower input makes both maps $T_\epsilon$. Their difference starts at $2c$ and, until the first opposite parity, is multiplied by $1/2$ or $3/2$. This proves the assertion. For $k\le v_2(c)$ the two outputs are
$$
 c\,3^{s_k}/2^k\ \pm\ T_\epsilon^k(H),
$$
where $s_k$ counts odd inputs in the first $k$ steps of $H$. This follows by induction since each earlier midpoint is even. The graft takes $c=6Q$, hence agreement length $v_2(12Q)$. For $55,57$ take $c=56,H=1,\epsilon=-1$. The successive centers $56,84,126,189$ retain radius one, then the even pair $188,190$ halves to $94,95$ and the parities split.

## The unit-rise ramp and a fruit test for smoothing

Use the specified slope $1/n$ on $[n,2n]$ for $n=4^j$ and slope zero on $[2n,4n]$. The vertical increment per block is **one**. The [earlier homogeneous normalization](../dyadic_zeckendorf_ternary_smoothing_20261207/README.md) used a different slope. Set $P(n)=j$, giving $P(4x)=P(x)+1$ and no finite continuous extension to zero if all integer $j$ are retained.

Here is one smooth family. For $0<c<1$ divide the ramp into fractional widths $(c/2,1-c,c/2)$. Let $B$ be the normalized integral on $[0,1]$ of $\exp(-1/[t(1-t)])$, as in the [smooth ramp construction](../flat_ramp_zeckendorf_tetrahedron_20261207/README.md). On the first part let the derivative rise from zero to $M$ as $M B$ in rescaled local time, keep it $M$ on the middle part and reflect on the last. Symmetry gives $\int_0^1 B=1/2$, so $M=1/[n(1-c/2)]$ gives unit rise. All joins are smooth.

Following the [fruit triangle criterion](../fruit_tetrahedron_smith_20261206/TETRAHEDRON.md), read the widths as resistances, so their reciprocal side lengths are $2/c,1/(1-c),2/c$. Positive fruit exists exactly for $c<4/5$. The series return is always $-1$. The score is $2/c+1/[2(1-c)]-3$, so score four picks just $c=(17-\sqrt{65})/28$ on the positive branch. The Fibonacci split $(21,13,21)/55$ passes with $c=42/55$.

For a concrete choice of $c$, compare the unique fixed points on $[0,1]$ of $\cos x$ and $\cos(\pi x/180)$. Each function decreases and crosses the diagonal. At $x=4/5$ the former is below the diagonal by the upper bound $1-x^2/2+x^4/24$, the latter above it by $1-(\pi x/180)^2/2$. Thus the radian Dottie parameter admits positive fruit and the degree parameter does not. Both smooth the ramp. The choice of these widths is explicit, and neither fixed point is forced by a Moore graph.

## Finite checks

**FINITE-EXACT.** Run [the checker](check_fruit.py) with `python3 -B check_fruit.py`. It decodes scrambled profiles for the Petersen and Hoffman–Singleton graphs over seven moduli using $2(d-1)$ entries of size two, tests both signs for every even center through 512 and every positive smaller radius, and checks the scalar rotation constants for Fermat indices 2 through 9. It performs no order-3,250 search.
