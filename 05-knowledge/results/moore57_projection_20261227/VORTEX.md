# A vortex lift and a projective test that forces all binary matchings

**PROVED.** In the [four-branch completion problem](../moore57_six_20261227/PROJECTOR.md), it suffices to work over $\mathbb F_{71}$ on branch contrasts. Require symmetry, the quadratic Moore equation and zero diagonal blocks, keeping the given matchings incident to the four branches. For each unknown directed block, require only that **every difference of two slots goes to a nonzero vector supported on two slots**. The scalar, sign and endpoints may all depend on the difference. Then every block is the restriction of a genuine permutation, with scalar **one**, and these permutations give an actual integer Moore completion. Conversely a completion passes these tests. **One** fully marked branch plus **one** further calibrated edge suffices. With just the branch there is a precise false positive consisting of two classes of 28.

The difference test is an extra condition. The proof below identifies it on the first nontrivial return of a determinant-one plane map. It explains what information the local geometry has to retain in addition to $J=1$. It does not produce a solution of the remaining finite system.

## A lift of the three vortex operations

Write each class modulo nine as $a+3b$ with balanced digits $a,b\in\{-1,0,1\}$. In the digit plane over $\mathbb F_3$ the multipliers act by
$$
 4:(a,b)\mapsto(a,b+a),\qquad
 7:(a,b)\mapsto(a,b-a),\qquad
 2:(a,b)\mapsto(-a,a-b).
$$
Indeed $2a=-a+3a$ as integers. On the two unit sheets the first map advances the second digit in opposite directions, as in the [signed mod-nine calculation](../mod9_vortex_solfeggio_marked_carry_20261208/README.md). These are coordinates of a set. The digit bijection does not turn addition modulo nine into vector addition.

Let $X$ act on the orthogonal direct sum of the 57 branch contrast spaces, each defined by zero coordinate sum. The known and unknown blocks act here in their natural directions. Set $H=2X+I$. Then
$$
 X^2+X=56I\quad\Longleftrightarrow\quad H^2=225I.
$$
The alternate triangle $8^2+15^2=17^2$ for the spectral gap 15 gives
$$
 S=\frac18\begin{pmatrix}17&-225\\-1&17\end{pmatrix}.
$$
Compare the [other integral triangle for the same gap](../moore57_eleven_20261227/SWITCHES.md#two-legs-the-hypotenuse-and-constructibility) with legs $15,112$. Here the denominator is a power of two. In particular $S$ acts over every odd modulus, with determinant one. Modulo nine $S$ is the lower unit shear. Reducing the three maps $S,S^{-1},-S^{-1}$ modulo three gives exactly the three digit operations above.

Apply $S$ to pairs of contrast vectors, acting by the same plane matrix in every coordinate. Then the graph
$$
 \mathcal G_H=\{(Hf,f)\}
$$
is invariant exactly when $H^2=225I$, by comparing the upper output with $H$ times the lower output. Symmetry of $H$ is exactly the vanishing on this graph of the alternating pairing $\langle a,b'\rangle-\langle b,a'\rangle$. The lower output is
$$
 Rf=\frac{17I-H}{8}f=\frac{8I-X}{4}f.
$$
On the $7$ and $-8$ eigenspaces the multipliers are $1/4$ and $4$. In particular, on the free space $Z$ of the [projector formula](../moore57_six_20261227/PROJECTOR.md#a-fixed-part-and-a-free-part),
$$
 R|_Z=4I-\frac{15}4Q.
$$

### Where 63 keeps a third digit

One has
$$
 S^3=\frac1{128}\begin{pmatrix}4097&-61425\\-273&4097\end{pmatrix}
 \equiv \begin{pmatrix}1&0\\21&1\end{pmatrix}\pmod{63}.
$$
Thus $S^3$ retains a shear of order three even though $4^3=64\equiv1$. The two eigenlines need not be complementary when 15 is a nonunit. In particular the period of $S$ modulo 63 is nine. The integral matrix $128(S^3-I)$ has entry gcd 21 and determinant of absolute value $256\cdot63^2$. Removing powers of two, its two Smith factors are **21 and 189**. The ternary Ferrers lengths are therefore $1,3$ in the sense of the [two-row kernel calculation](../zeckendorf_ferrers_ternary_double_carry_20261208/README.md#1-ferrers-kernel-strips-not-just-a-multiplicity-slogan). Its cokernel at 3 has $3^{\min(k,1)+\min(k,3)}$ elements killed by $3^k$.

In primitive-divisor language $2^6-1=63$ has no fresh prime, since 3 and 7 first occur at exponents two and three. For $4^3-1$ the same 7 is fresh. Specifying the base matters in this exception. In contrast 71 is a primitive prime divisor for **both** $2^{35}-1$ and $4^{35}-1$, as the orders below show.

## A change of Fibonacci coordinates exact at 71

For degree two the contrast equation is $X_2^2+X_2=I$, so $H_2^2=5I$ for $H_2=2X_2+I$. Using $2^2+5=3^2$ gives the determinant-one plane map
$$
 S_2=\frac12\begin{pmatrix}3&-5\\-1&3\end{pmatrix}
    =CF^2C^{-1},\qquad
 C=\begin{pmatrix}1&-2\\1&0\end{pmatrix},\qquad
 F=\begin{pmatrix}0&1\\1&1\end{pmatrix}.
$$
The two widths of a [Zeckendorf row](../zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md#2-the-golden-norm-partitions-the-shift-rails) in companion-first order undergo $F$ on shifting every index up by one. Squaring retains orientation. This refers to a shift of the entire representation, with no addition carry.

Use the seventh root $r=2/3$ from the [two consecutive multiplicative readings](../moore57_six_20261227/DIGITS.md#the-fibonacci-action-changes-its-modulus) and put $D_r=\operatorname{diag}(r^{-1},r)$. The exact change is
$$
 \boxed{S^3=D_r S_2 D_r^{-1}=(D_r C)F^2(D_r C)^{-1}\quad\bmod71.}
$$
Indeed $r=48,\ r^2=32$, and both sides have rows $(37,21),(55,37)$. Moreover **71 is the only prime away from 2 and 3 permitting this equality with this scaling**. Equality of traces requires divisibility of $4097-3\cdot64=3905=55\cdot71$. Equality of lower left entries requires divisibility of $273\cdot9-4\cdot64=2201=31\cdot71$. Their gcd is 71. The first numerator is also $\det(64I-F^2)=\det(8I-F)\det(8I+F)$, giving the [two consecutive Fibonacci factors](../catalan_moore_fibonacci_20261227/ORBIT.md).

On contrast vectors this means
$$
 Y=\frac{I-32H}{2},\qquad Y^2=Y+I,\qquad R^3=Y^2\pmod{71}.
$$
Indeed $32^2\cdot225=5\bmod71$. Under $(D_rC)^{-1}$ the graph of $H$ in the displayed ordering becomes $\{(g,Yg)\}$. The eigenvalues of $Y$ on the $7,-8$ spaces are $9,-8$ respectively. Thus the change of coordinates also identifies which of the two golden roots goes with which Moore eigenspace.

### What the first return measures

The order of 4 modulo 71 is 35 since $4^5=30$, $4^7=54$, $4^{35}=1$. The order of 2 is also 35 by $2^{35}=1$. Consequently $S$ has order 35, and inverting three modulo 35 gives $S=(D_r C)F^{24}(D_r C)^{-1}$ there. One further digit gives $4^{35}=1+2\cdot71\bmod71^2$. Define the first return on the lower coordinate by
$$
 \mathcal B f=\pi_2\left(\frac{S^{35}-I}{71}\right)(Hf,f)\pmod{71}.
$$
The division is made on the fixed two-by-two matrix before reduction. A lift of $X$ satisfying any higher congruence is unnecessary. The two eigenvectors $(15,1),(-15,1)$ of $S$ have determinant 30, a unit at 71, and multipliers $1/4,4$. The return has lower values $-2,2$ on them. Hence
$$
 \mathcal B=-\frac{2}{15}H=-38H,\qquad
 \mathcal B_{ij}=66X_{ij}\quad(i\ne j)\pmod{71}. \tag{1}
$$
On $Z$ this becomes $2I-4Q$ whenever the free-space split is defined modulo 71. The formula on all contrasts works even if the internal Gram matrix is singular there. In particular the return's two-slot test on different branches is exactly the test stated at the start.

## Why even the unknown scalars disappear

Work on $V_i=\{u\in\mathbb F_{71}^{56}:\sum u_k=0\}$ for each branch $i$. Let $X$ on $\bigoplus V_i$ be symmetric, with zero diagonal blocks and $X^2+X=56I$. Initially mark at least two branches and require each block incident to any marked branch to be the restriction of a prescribed matching. A slot difference means $e_u-e_v$ with $u\ne v$. Require that $\mathcal B_{ij}(e_u-e_v)$ have exactly two nonzero entries for all distinct external branches $i,j$, in both directions. Equivalently the sum of the 70th powers of those entries over the 56 coordinates is 2 in the field, since the weight is less than 71.

**Step 1. The directions give one common scalar per block.** By (1) this condition applies to $T=X_{ij}$ and $T^\top=X_{ji}$. Every nonzero two-slot output on contrasts is a scalar times a slot difference. The 55 vectors $w_k=T(e_k-e_0)$ are distinct, and $w_k-w_l$ always has weight two. Rank one is impossible. In that case the image would lie on one difference line and $T^\top$ would kill every difference outside its two endpoints.

The supports of the $w_k$ must intersect pairwise, or a difference would have weight four. Two with the same support must coincide, since comparison with a third having a different support forces the same coefficient at the shared endpoint. Thus all supports are distinct. Pairwise intersecting two-sets are either a star or contained in a triangle. Indeed after $\{a,b\},\{a,c\}$ the only set missing $a$ is $\{b,c\}$, which allows no fourth distinct set. Hence the 55 supports form a full star, and taking differences forces a common coefficient at its center. This proves
$$
 X_{ij}=b_{ij}P_{ij}|_{V_j}
$$
for a permutation $P_{ij}$ and one nonzero scalar $b_{ij}$. The representation is unique by the star description. By symmetry $b_{ij}=b_{ji}$ and the reverse permutation is inverse. Use $b_{ij}=1$ for known blocks.

**Step 2. The scalar matrix detects absent route sums.** Put $B=(b_{ij})$ on the 57 branches, setting $b_{ii}=1$ for this calculation only. On diagonal blocks the equation gives $\sum_{j\ne i}b_{ij}^2=56$. For $i\ne j$ the weighted list of 56 routes is
$$
 M_{ij}= b_{ij}P_{ij}+\sum_{k\ne i,j}b_{ik}b_{kj}P_{ik}P_{kj}.
$$
This matrix kills contrasts, so each of its rows is constant. All have the same row sum and 56 is a unit, so $M_{ij}=c_{ij}J_{56}$. If $c_{ij}\ne0$, each of the 56 targets must receive at least one route. There are exactly 56 routes, so every target receives one, each of weight $c_{ij}$. At least one weight equals one. The direct weight works if either branch is marked, and otherwise a path through a marked branch works. Thus $c_{ij}=1$ in this case. Conversely if every weight is one then row sums force $c_{ij}=1$.

It follows that
$$
 C_0=(B^2-B)/56
$$
has unit diagonal and off-diagonal entries $c_{ij}\in\{0,1\}$. In fact $C_{0,ij}=1$ for $i\ne j$ exactly when rows $i,j$ of $B$ are entrywise reciprocal. This includes $b_{ij}=1$ at the two diagonal positions.

**Step 3. Reciprocal rows have to be sign rows.** Let $m$ count the all-ones rows of $B$, so $m\ge2$. For a marked branch $t$, $Be_t=\mathbf1$ and $C_0e_t$ indicates exactly these $m$ rows. Since $C_0$ commutes with $B$,
$$
 C_0\mathbf1=BC_0e_t=m\mathbf1.
$$
The row counts are genuine integers at most 57, so every row contains exactly $m$ ones. The case $m=2$ would give a perfect matching on 57 branches from the single off-diagonal one per row. This is impossible, hence $m\ge3$. If a row $v$ of $B$ differs from its entrywise reciprocal, it has exactly $m-1$ reciprocal rows. Choose two of them. They are identical rows of $B$ and hence identical columns of $B$. Their columns in $C_0$ must agree as well. But their mutual entry in $C_0$ is zero, whereas the diagonal is one. This contradiction proves $b_{ij}\in\{1,-1\}$.

**Step 4. The parity obstruction eliminates every negative edge.** Each route list either has all signs positive or has 28 negative signs. Indeed a zero row sum in the field is then zero as an integer, since it lies between $-56$ and 56. Let $d_i$ count negative incident edges. Pairing $i$ with a marked branch shows $d_i\in\{0,28\}$. If $ij$ were negative, the number of negative routes between them would be
$$
 d_i+d_j-1-2\,|\{k:b_{ik}=b_{jk}=-1\}|,
$$
an odd number. Both permitted counts are even. This finishes the proof.

All remaining weights are one. Every pair of slots on different branches therefore has exactly one direct or two-step route, by Step 2. Inserting the root and the parents gives the Moore graph. The permutation restrictions extend uniquely by fixing branch constants, so the conclusion is an actual lift of the finite-field solution.

## One marked branch and one more measurement

With one marked branch the same argument works unless $m=1$. In that case $C_0=I$, so $B^2-B=56I$ over $\mathbb F_{71}$. If the multiplicity of 8 is $u$, the other eigenvalue is $-7$ and the trace condition gives
$$
 8u-7(57-u)=57\pmod{71}.
$$
This forces $u=2$ since $0\le u\le57$. Thus $B+7I$ has rank two. The Schur complement of the marked diagonal entry 8 has rank one, with constant diagonal $8-1/8=63/8$. Every such symmetric rank-one matrix is $(63/8)ss^t$ for a vector of signs $s$, by comparing its columns with one fixed column. It follows that on distinct unmarked branches $b_{ij}$ is $1/8+63/8=8$ within a sign class and $1/8-63/8=10$ between classes, in the field. If $n$ of the 55 other unmarked branches have the same sign as an unmarked branch $i$, the weighted route sum to the marked branch gives $1+8n+10(55-n)=0\bmod71$, forcing $n=27$.

Thus with one marked branch it suffices to know that on **one** block between unmarked branches, **one** slot difference retains squared norm two under $X_{ij}$. Indeed $8^2$ and $10^2$ are both different from one in the field. A single prescribed matching there certainly suffices.

Without the additional measurement the exceptional scalar pattern actually passes the tests with one marked branch. Split the 56 unmarked branches into two sets of 28, take the scalars above and let every permutation be the identity. Then $B^2-B=56I$ by direct multiplication. Consequently $X=(B-I)\otimes I$ on contrasts satisfies the equation and all the difference tests, while the underlying permutations give repeated routes. This proves the need for extra information beyond one complete marked branch for this finite-field criterion. It does not claim that every one-branch chart has only this particular choice of permutations.

## What the real contraction can certify

The conclusion above produces a binary solution from a suitable finite-field point. A separate issue is whether a particular rational point of the real relaxation is itself binary. Suppose its entries are integral at 71 and its reduction passes the theorem, giving binary entries $p_{ij}$. If reduced denominators are at most 71, then the real point is already binary. Indeed no rational strictly between zero and one with such denominator can reduce to zero or one. For each row the real equations and block sums give $\sum_j x_{ij}^2=\sum_j x_{ij}=56$, so each nonnegative summand $x_{ij}(x_{ij}-1)$ must vanish. This denominator argument alone stops at 72, since $1/72$ reduces to 1.

There is also an entrywise test for larger denominator bounds. On the exterior contrast space the fixed part of the [real projector](../moore57_six_20261227/PROJECTOR.md#exact-remaining-condition) simplifies to
$$
 L_U-8\Pi=-8I+N(7I-D)K^{-1}N^t
         =-8I+N(8I+D)^{-1}N^t .
$$
Here $D$ is the internal cubic adjacency and $K=56I-D-D^2$. Keep the known branch-constant action exact. After $j$ terms of the Neumann series for $K^{-1}$, the error in this fixed part is
$$
 N(8I+D)^{-1}\left((D+D^2)/56\right)^j N^t
$$
on contrasts. A row of $N$ after subtracting the four branch means has squared norm $4\cdot55/56$. Also $\|(8I+D)^{-1}\|\le1/5$. Thus the error on **each entry** is at most $(11/14)(3/14)^j$.

Let $\widehat x$ use that truncated fixed part and an estimate of $Q$ with entry error at most $\eta$. If the actual entry has reduced denominator at most $b$ and the finite-field lift is $p$, the sufficient condition
$$
 \boxed{|\widehat x-p|+15\eta+\frac{11}{14}(3/14)^j<\frac{71}{b}}
$$
forces $x=p$. Indeed any nonzero $x-p$ has numerator divisible by 71. The bound requires control of the free projection or its denominators. The contraction alone does not supply this information.

**FINITE-EXACT controls.** Run `python3 -B check_vortex.py` with assertions enabled. The [checker](check_vortex.py) verifies the scalar calculations and tests the six-slot branches in an explicit 50-vertex graph. Rescaling a single pair of blocks preserves all local direction tests and breaks the matrix equation. An orthogonal change inside one branch preserves the equation and breaks the direction test. These last two examples separate the two conditions in a small graph. [Recorded output](check_vortex.out).
