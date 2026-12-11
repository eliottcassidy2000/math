# Exactly which Nim phase weights survive an odd affine fraction

**PROVED.** Let $n=2^h$, $h\ge2$. In the ordinary $n\times n$ square label cell $(i,j)$ by
$$
              k=((u i+s)\bmod n)\ \oplus\ ((j+t)\bmod n),
$$
where $u$ is an odd integer or a dyadic unit given by a fraction of odd integers, and $s,t$ are arbitrary offsets. On every nonnegative integer population of cells, the observer reads all integer row, column, sum-diagonal, and difference-diagonal totals, with their ordinary unwrapped line indices. Put
$$
              d=\min\{h,\max(v_2(u-1),v_2(u+1))\},
$$
taking $v_2(0)=\infty$. For weights valued in the reals, the integers, or any abelian group with no elements of order two, a weighted sum of the phase histogram is determined exactly when its weight depends only on $k\bmod 2^d$ and is constant on that smaller board’s trailing-bit classes. There are exactly **$2d$** independent weights over every field of characteristic different from two. The integral histogram quotient has free rank $2d$ and only 2-primary torsion. For even residues the classes use the number of trailing zeroes; for odd residues they use the number of trailing ones, with the two maximal runs giving singleton classes modulo $2^d$.

For the two-register update with $H=\mathrm{id}$ and $K(i)=ui+s$, an arc $(i,j)$ has this phase with $t=0$. At slopes **3 and 19**, the observable integer weights are exactly the arbitrary functions of $k\bmod4$ at every size $n\ge4$. This includes the unhalved $K(i)=3i+1$ choice. A unit translation instead retains $2h$ weights. The result distinguishes changing the phase of a row multiplier from observing repeated time samples of a single evolving heap. [Register cycles and their ordered pairs](BERGGREN-GAME.md#a-reversible-two-register-system-and-its-ordered-pair-decomposition) · [Integral signed-shift classification](GAMES.md#independent-cyclic-shifts-retain-exactly-the-same-observable-weights)

### Why the physical seams do not create new real weights

Write $W(i,j)=f(k)$ and view $W$ periodically on the size-$n$ torus for the proof. Every readable weight is orthogonal to all physical translates of $D=(x-1)(y-1)(x-y)(xy-1)$, since its positive and negative cells have the same four integer scans. Let $P(i,j)$ be the pairing with the translate starting at $(i,j)$, now using periodic wrap if needed. We have $W(i+n/2,j+n/2)=W(i,j)$ because both effective inputs toggle their high bits, so $P$ has the same symmetry.

For $n\ge8$, put $U=\{n-3,n-2,n-1\}$ and $V=U+n/2$ modulo $n$. An origin with both coordinates outside $U$ already has zero pairing, and its simultaneous half-shift also has zero pairing. Thus $P$ is supported in just $U\times V$ and $V\times U$. Its cyclic totals in all four line directions vanish by the four factors of $D$. The two patches are identical under the half-shift. A row or column meets at most one patch. On a cyclic diagonal the totals of the two patches are equal, so the total of each is zero over a field of characteristic different from two. Within one three-by-three patch there is no diagonal aliasing because its range of sums or differences has length five. A three-by-three array with four zero line scans vanishes: its four extreme diagonals first kill its corners, then its rows and columns kill the remaining entries. Therefore $P=0$ on the entire torus. The deduction that a diagonal patch total is zero from twice that total is where this argument uses the coefficient characteristic.

### A Walsh layer can survive only at slope $1$ or $-1$

Work first over the reals. Expand $f$ in the Walsh characters $w_v(x)=(-1)^{\langle v,x\rangle}$ of the binary digits. In effective coordinates the payoff matrix is symmetric and Walsh diagonal:
$$
       M(x,y)=f(x\oplus y)=\sum_v \widehat f_v w_v(x)w_v(y).
$$
A character whose highest occupied bit is $r-1$ is periodic modulo $q=2^r$ and antiperiodic at $q/2$. Its cyclic Fourier spectrum therefore consists only of primitive frequencies modulo $q$. These layers have disjoint frequency orders, and the odd multiplier $u$ preserves the orders. The physical torus ghost equation permits a Fourier pair $(\alpha,\beta)$ with both frequencies nonzero only on $\alpha=\pm\beta$: these are the zeroes of its last two factors. Offsets multiply Fourier coefficients by phases and do not alter their support.

Accordingly, in the effective $q\times q$ layer a nonzero coefficient at primitive $(k,l)$ must have $l=\pm uk\pmod q$. Symmetry also gives $k=\pm ul\pmod q$. Thus $u^2=\pm1\pmod q$. For $q\ge8$ the minus sign is impossible modulo four. If $u^2=1$ but $u\ne\pm1\pmod q$, one of $u-1,u+1$ is divisible by $q/2$ and the other has valuation one. Necessarily $u=q/2\pm1\pmod q$.

This last candidate fails for an independent reason. Let $A$ be the adjacency matrix of the $q$-cycle, with cyclic Fourier eigenvalue $2\cos(2\pi k/q)$ at frequency $k$. For odd $k$ and $l=\pm uk$ with $u=q/2\pm1$, the eigenvalues at $k,l$ are negatives. The entire effective layer matrix $M_q$ consequently satisfies $AM_q+M_qA=0$. Each Walsh character $w_v$ in this layer is an eigenvector of $M_q$ with eigenvalue $q\widehat f_v$. Taking its diagonal matrix element yields
$$
             2q\widehat f_v\,\langle w_v,A w_v\rangle=0 .
$$
Antiperiodicity makes the number of sign changes of $w_v$ on the first half of the cycle odd, and repeats them in the second half. The total number is $2\pmod4$, whereas $q/2$ is divisible by four. Thus the neighbor correlation $\langle w_v,A w_v\rangle$ is nonzero, and $\widehat f_v=0$. Every layer with $u\ne\pm1\pmod q$ vanishes.

All surviving weights are therefore periodic modulo $2^d$. On that smaller torus the affine multiplier is a signed translation. The ghost equation there implies that the restricted array is readable by the four physical scans: in cyclic Fourier coordinates the only allowed lines are the two axes and $\alpha=\pm\beta$, whose characters are each functions of one physical line index. The [signed-shift theorem](GAMES.md#independent-cyclic-shifts-retain-exactly-the-same-observable-weights) now gives exactly the stated trailing-bit classes. At $n=4$ every multiplier is already $\pm1$ and the same conclusion holds directly. Conversely each of these classes is read by cyclic congruences in the two ordinary diagonal directions; the signs of the multiplier only interchange the directions. Taking successive differences uses integer coefficients, so the criterion applies to integer weights without extracting fractions from the scans. [Exact ghost ranks for odd slopes](check_games.py)

### The odd-step autocorrelation gcd is four

**PROVED.** Let $q=2^r\ge8$, and let $w(x)=(-1)^{\langle v,x\rangle}$ be any Walsh word whose highest occupied bit is $r-1$. Write $C(t)=\sum_{x\bmod q}w(x)w(x+t)$. Then
$$
                        \gcd\{C(t):t\text{ odd}\}=4.
$$
In particular the preceding rank and weight classification holds over every odd-characteristic field. To see the power of two in the gcd, traverse the cycle in steps of odd $t$. Its half-cycle displacement is $q/2$, so the two half-cycles have identical sign changes and each has an odd number. Writing $N$ for their total gives $N=2\pmod4$ and $C(t)=q-2N=4\pmod8$ for every odd $t$.

To rule out any common odd prime $p$, take a primitive $q$-th root $z$ in an algebraic closure of $\mathbb F_p$. The Fourier polynomial of the Walsh word factors as
$$
       W(z)=\sum_{x=0}^{q-1}w(x)z^x
            =\prod_{j=0}^{r-1}(1+\epsilon_j z^{2^j}),\qquad
       \epsilon_j=(-1)^{v_j},\quad\epsilon_{r-1}=-1.
$$
The Fourier value of $C$ is $W(z)W(z^{-1})$. If every odd coefficient of $C$ vanished modulo $p$, this value would equal $W(-z)W(-z^{-1})$. Only the $j=0$ factors change; subtracting the two expressions gives
$$
  2\epsilon_0(z+z^{-1})\prod_{j=1}^{r-1}
           (1+\epsilon_j z^{2^j})(1+\epsilon_j z^{-2^j}).
$$
This is nonzero: $z+z^{-1}=0$ would give $q=4$, the top-bit factors are 2, and the other powers of $z$ have orders at least four. This proves the gcd.

Over an odd-characteristic field the torus proof and the Walsh decomposition work after adjoining a primitive root. In the case $u=q/2\pm1$, not only the unit-step cycle adjacency but every odd-step adjacency $A_t$ anticommutes with $M_q$. Indeed the eigenvalues $z^{kt}+z^{-kt}$ at the paired primitive frequencies change sign for odd $t$. Its Walsh diagonal element is $2C(t)$. The gcd supplies some odd $t$ for which this is nonzero in the given characteristic, so all the forbidden layer coefficients again vanish. The signed shifts on the retained layers have no order-two coefficients over such a field.

Finally the invisible integer lattice is generated by the histograms of the physical ghost translates, as shown below. Equal rational and modulo-$p$ ranks for every odd prime show via integer Smith normal form that the quotient has no odd torsion. The map from the quotient to the $2d$ class totals is surjective (each class contains a unit histogram) and is an isomorphism after tensoring with $\mathbb Q$. Its kernel is consequently a finite 2-group. A weight in any abelian group with no elements of order two vanishes on this kernel, proving the asserted generality.

### Exactly how much time observation recovers

**PROVED.** At each time read all the determined integer phase-class totals above, while every token address $k$ evolves by the unhalved permutation $k\mapsto3k+1\pmod{2^h}$. Exactly $2^{d-2}$ consecutive frames, including the initial frame, recover the full histogram **pushed forward modulo $2^d$** for every initial population. No number of frames distinguishes two single-token inputs congruent modulo $2^d$. The lower-level histograms follow the same affine update, so both reconstruction and sharpness are the [ordinary two-mark recovery theorem](GAMES.md#when-time-recovers-the-missing-histogram) at dimension $d$. Any compatible dyadic evolution preserves congruence modulo $2^d$, which gives the impossibility claim even for a sequence of different compatible updates. In particular, on a size-32 board the addresses 3 and 19 are eventually separated by the original unshifted class observer. With the slope-3 or slope-19 phase observer they agree at every time. The comparison uses the stated linear phase totals at each frame.

### The eight-bit phase histogram has the same single binary ambiguity at every odd slope

**PROVED by finite-exact signed generators.** At size eight, put $e_j$ for a unit histogram and $v_j=e_j-e_{j+4}$ for $0\le j<4$. For $u=3,5\pmod8$ and *every* pair of offsets the full invisible integer histogram lattice is
$$
             \langle 2v_0,\ v_1+v_2,\ v_1-v_2,\ 2v_3\rangle_{\mathbb Z}.
$$
The quotient is $\mathbb Z^4\oplus(\mathbb Z/2)^3$. Each of the four lattice generators, up to its sign, comes directly from a single physical chess ghost, so its positive and negative boards can be padded identically to weight **39**. For $u=1,7\pmod8$ the [signed-shift quotient](GAMES.md#independent-cyclic-shifts-retain-exactly-the-same-observable-weights) is $\mathbb Z^6\oplus\mathbb Z/2$. Under **line parities** the only nonzero invisible binary phase-histogram vector is supported on $\{1,2,5,6\}$ for all four slopes and all offsets.

For completeness the native ghosts span every four-line kernel over $\mathbb Z$ or $\mathbb F_2$. Encode a signed board as $B(x,y)$. Its row and column conditions force $y-1$ and $x-1$ as factors. Vanishing on sum and difference diagonals gives $B(x,x)=B(x,x^{-1})=0$, forcing $x-y$ and $xy-1$. These four distinct irreducible factors in the polynomial ring divide $B$ simultaneously. The quotient by their product $D$ has degree at most four in each variable on an $8\times8$ board, so the 25 ordinary translates suffice. For each of the $4\cdot8\cdot8=256$ slope-and-offset triples, the replay computes the histogram of each translate from its eight signed cells. For slopes 3 and 5 its four lower coefficients $(a,b,c,d)$ have $a,d$ even and $b\equiv c\pmod2$, and its four upper coefficients are their negatives. All four generators displayed above appear. For every slope the set of nonzero changes modulo two consists of the stated one direction. This proves the assertions for arbitrary populations and exhibits physical weight-39 board obstructions for the new integer lattice. [Complete 256-case signed replay](check_games.py)

At any larger dyadic size, **exactly seven** independent parity readings of the phase reduced modulo eight survive. Indeed the low-three-bit weight is periodic in both board coordinates. The calculation across all offsets also covers every possible positioning of a translated ghost modulo eight, including positions across a periodic seam. The larger physical line kernel is generated by translates of the same polynomial $D$. Conversely each fixed offset already exhibits the nonzero obstruction on its first $8\times8$ subboard. Thus a parity weight $f(k\bmod8)$ is readable precisely when $f(1)+f(2)+f(5)+f(6)=0$ in $\mathbb F_2$. For example, for slopes 3 and 19 the parity of the mass in residue zero modulo eight survives although its unrestricted integer mass cannot be read.

### An exact signed-graph test for any compatible nonlinear function

**PROVED.** Replace $ui+s$ by an arbitrary compatible permutation $K$ modulo $n=2^h$, $h\ge2$, and label an arc by $K(i)\oplus j$. Over any field of characteristic different from two, the following finite signed graph gives the entire space of observable weights. Its rank is always even and lies between $4$ and $2h$; **every even rank in that interval is attained**. In the register phase $H^{-1}(K(i)\oplus j)$ an additional output permutation $H^{-1}$ merely relabels the weight arguments.

Let $A$ be the adjacency matrix of the cycle in ordinary order, and $A_K$ the adjacency of the cycle in the order $K(0),K(1),\ldots,K(n-1)$. Write $B,C$ for these two adjacencies in the Walsh basis, respectively. The seam argument applies to $W(i,j)=f(K(i)\oplus j)$ because $K(i+n/2)=K(i)\oplus n/2$. Its row and column totals are constant. Thus the torus ghost equation is equivalent to the wave equation $AW=WA$: cyclic Fourier modes on the constant axes vanish except at the origin, and the two cycle eigenvalues $z+z^{-1}$ and $w+w^{-1}$ agree exactly when $z=w$ or $zw=1$. Either condition also suffices for measurability by line sums, including at size four where the ordinary scan can already recover all four phase totals. Changing the row names to $K(i)$ gives $A_KM=MA$ for $M(x,y)=f(x\oplus y)$. In the Walsh basis $M$ is diagonal with entries $\lambda_v=n\widehat f_v$.

Use the following rules on the vertices $v=0,\ldots,n-1$ indexing the Walsh modes.

* A differing diagonal entry $B_{vv}\ne C_{vv}$ forces $\lambda_v=0$.
* For $v\ne w$, two zero entries impose no condition. If exactly one of $B_{vw},C_{vw}$ is zero, or if $C_{vw}\ne\pm B_{vw}$, force both coefficients to zero.
* Otherwise $C_{vw}=\sigma B_{vw}\ne0$ with $\sigma=\pm1$. Add the signed edge $vw$ with $\lambda_v=\sigma\lambda_w$.

The rules are just the two symmetric entries of $C\operatorname{diag}(\lambda)=\operatorname{diag}(\lambda)B$. A connected signed component contributes one free coefficient precisely when it contains no forced zero and the product of signs around every cycle is $+1$. Propagating from any chosen vertex gives its basis vector. This constructs every permitted weight via inverse Walsh expansion.

To count the possibilities, first take $K=\mathrm{id}$. The unsigned support graph of $B$ has exactly $2h$ components, by the unshifted classification. Their vertices can be specified explicitly. The constant and parity characters are singletons. For highest bit $r-1$, $2\le r\le h$, there are precisely two components, separated by parity of the number of occupied bits in $v$. Indeed $A$ preserves each primitive frequency order and commutes with the reflection $x\mapsto-1-x$, which acts on $w_v$ by $(-1)^{\operatorname{popcount}(v)}$. This already separates $2h$ nonempty sets and hence accounts for every component. For general $K$, the rules either kill an entire such component or retain it with one signed degree of freedom: any pair with $B_{vw}=0$ can only force zeroes, and every nonzero $B_{vw}$ either kills both endpoints or still connects them.

Multiplication by the ordinary site-parity character sends $v$ to $v\oplus1$. Both cycles join vertices of opposite site parity, because $K$ preserves or interchanges the two parity classes. Therefore $B_{v\oplus1,w\oplus1}=-B_{vw}$ and likewise for $C$. This maps surviving components to surviving components and has no fixed component: it interchanges the two singletons and swaps the two Walsh-popcount parities at every higher level. Hence the rank is even. The first four weights are always available because every compatible permutation modulo four is a signed cyclic shift; its low-two-bit fibers are readable. The upper bound is $2h$. The affine result above realizes every intermediate rank, for example with $u=1+2^d$ for $2\le d<h$ and with $u=1$ for $d=h$.

**FINITE-EXACT at eight.** Of the 128 compatible permutations, exactly 32 have rank six and 96 have rank four. The 32 maximizers are precisely $K(i)=((\pm i+s)\bmod8)\oplus c$. All such maps attain six by a signed shift followed by a relabeling of the phase. The replay generates every compatible permutation by lifting each lower-level output and independently deciding how to swap each pair of upper lifts. It verifies both the signed-graph criterion and the physical ghost rank on all 128 maps. [Nonlinear rank census](check_games.py)

### The full nonlinear resolution and its exact rank distribution

**PROVED in characteristic zero.** For every compatible row permutation $K$ modulo $2^h$, define $d(K)$ as the largest $2\le r\le h$ for which
$$
          K(i)\bmod 2^r=((i+s)\bmod 2^r)\oplus c
$$
for some $s,c$ modulo $2^r$. A reflected cyclic shift is already included, since negation followed by a translation is also a translation followed by XOR with the all-ones word. Every compatible map modulo four has the displayed form. The exact dimension at size $2^h$ is **$2d(K)$**. The readable weights are exactly the periodic lifts of those at size $2^{d(K)}$: after relabeling the phase by XOR with $c$ they are constant on the usual trailing-bit classes there. This gives the full real and integer weight spaces for **every** compatible nonlinear function.

For a uniformly chosen compatible permutation the resolution has the exact tail
$$
                 \mathbb P(d(K)\ge r)=2^{2r-2^r},
                 \qquad 2\le r\le h.
$$
In particular $n^2/2$ of the $2^{n-1}$ compatible maps maximize the observer at $n=2^h$. At size 16 the numbers of maps of ranks $4,6,8$ are $24576,8064,128$. At larger sizes the expected rank is $4+2\sum_{r=3}^h 2^{2r-2^r}$.

**Why one primitive layer forces the whole lower map.** At order $q=2m\ge8$, the two primitive Walsh components survive or die together by the signed-graph pairing. If they survive, choose signed coefficients $\pm1$ on every mode in these two components, giving an involution $D$ diagonal in the primitive Walsh basis. The relabeled primitive adjacency is $D A_q D$, where $A_q$ is the ordinary primitive adjacency. In particular the two diagonal entries for the top-bit mode $w_m$ agree. In ordinary cycle order its sign word has exactly two sign changes, the largest possible neighbor correlation for an antiperiodic sign word. In the $K$ order it must again have exactly two changes. Rotating the input cycle and optionally complementing the high output bit, arrange that the high output bit equals the high input bit at every site. Both changes preserve the order-$q$ rank. By compatibility the normalized map is now $(x,b)\mapsto(\pi(x),b)$, with $0\le x<m$ the lower residue and $b$ the high bit.

Identify antiperiodic functions with their first $m$ entries. The ordinary primitive adjacency becomes the signed cycle adjacency $A^-$ on $0,\ldots,m-1$, with the wrap edge $m-1,0$ of sign $-1$ and the other edges positive. The new adjacency is $P A^- P^{-1}$ for the site permutation $P$ induced by $\pi$. The primitive Walsh words become the full lower Walsh basis. Thus $P A^-P^{-1}=D A^- D$, so $Q=P^{-1}D$ commutes with $A^-$. The constant vector $\mathbf1$ is a lower Walsh word and $P$ fixes it, giving $Q\mathbf1=\eta\mathbf1$ for a sign $\eta$.

The iterates of $A^-$ on $\mathbf1$ span every function invariant under $x\mapsto m-1-x$. Indeed set $s_j=e_j+e_{m-1-j}$. Applying $A^-$ to $\mathbf1$ gives $2\mathbf1-2s_0$. Then $A^-s_0=-s_0+s_1$, and $A^-s_j=s_{j-1}+s_{j+1}$ for $1\le j<m/2-1$. All the successive boundary pairs are obtained. Hence $Q$ acts by the same sign $\eta$ on this whole reflection-even space. Every lower Walsh word of even popcount is reflection-even. Since $D$ acts on it by a sign, $P$ does too. It follows that $w_a(\pi(x)\oplus\pi(0))=w_a(x)$ for every even-popcount $a$. These characters distinguish $x$ from everything except its bitwise complement: their annihilator is $\{0,m-1\}$. Finally $\pi(x)\oplus\pi(0)$ has the same least bit as $x$ by compatibility modulo two. It must equal $x$. Undoing normalization shows the original map at order $q$ is a cyclic shift followed by one fixed XOR.

Conversely each such map retains all the layers through its resolution, by the shifted linear observer and relabeling. A surviving layer forces this form at that level, and reducing a map of this form preserves the form at every lower level. Therefore the surviving layers are precisely the initial ones, proving both the dimension and the weight classification.

**Counting the maps.** At size $q\ge4$ each map of the form $i\mapsto(i+s)\oplus c$ has exactly two representations by $(s,c)$. Indeed the equality of two such representations says that translation by $s'-s$ equals XOR with one constant on all residues. Evaluating at zero gives that constant as $a=s'-s$. Evaluating at $a$ forces $2a=0$, leaving only $a=0$ and $a=q/2$, and both work. Thus there are $q^2/2$ distinct maps of the required form out of the $2^{q-1}$ compatible permutations. The latter count permits an independent swap at each of the $q-1$ internal nodes of the binary tree. A uniform compatible permutation reduces uniformly at each lower resolution, since each map has exactly $2^q$ lifts from size $q$ to size $2q$. This proves the tail formula.
