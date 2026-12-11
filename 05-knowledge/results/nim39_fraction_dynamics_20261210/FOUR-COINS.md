# Which distinct-heap Nim games survive Collatz coding?

A Welter position is a set of distinct nonnegative integers. A move lowers one coin to an unoccupied address. Write $s(X)=\bigoplus_{x\in X}x$ for the ordinary heap XOR, and $g(X)$ for the normal-play Grundy value with the occupancy rule. The binary index begins at the least significant bit. Positions of value zero are losing for the player to move.

## A four-coin formula

**PROVED.** For four distinct coins put $r=1+\max_{x\ne y}v_2(x-y)$. Leave every bit of $s$ in position $r$ and higher unchanged. Replace its lowest $r$ bits by the residue of $-s$ modulo $2^r$. The resulting integer is $g(X)$. In particular, for four coins on *any* finite initial segment, $g(X)=0$ exactly when $s(X)=0$.

**CITED input.** Welter's formula XORs $s$ with one mask $2^{1+v_2(x-y)}-1$ for each unordered coin pair. Thus bit $j$ of the correction is the parity of the number of pairs agreeing modulo $2^j$. For $j\ge r$ all residues are distinct. For $j<r$ their multiplicity pattern is one of $4,31,22,211$. The number of equal pairs is respectively $6,3,2,1$. Precisely in the two odd cases there are two distinct odd-multiplicity residues, equivalently $s\bmod 2^j\ne0$. These are exactly the bits changed by negation in the lowest $r$ bits. [Irie, equation $1.1$, with Welter's original rule](https://arxiv.org/pdf/1604.07214)

There is a direct strategy proof of the zero criterion. In ordinary Nim at nonzero XOR, a winning move replaces $x$ by the smaller $x\mathbin\oplus s$. If that address were occupied by $y$, the other two coins would have XOR zero and hence coincide. Therefore every ordinary winning move remains legal. A move from zero changes the XOR.

**PROVED, sharp in the number of coins.** The only cardinalities for which raw XOR detects *all* losing positions on the infinite strip are $0,1,4$. For $k\not\equiv0\pmod4$, $k>1$, the terminal set $0,\ldots,k-1$ has nonzero XOR by the four-term XOR law. For eight coins, $X=\{0,1,2,3,4,8,16,28\}$ has $s=0$ and $g=16$ by the displayed pair mask. To extend a witness by four, take a power of two $H$ sufficiently large that some residue $b\bmod H$ is absent from all old coins. Adjoin $b,b+H,b+2H,b+3H$, with $0\le b<H$. Their XOR is zero, their internal correction vanishes (each of the three nonzero XOR differences occurs twice), and the four cross valuations at each old coin agree. This proves failure for every multiple of four from eight onward.

**PROVED.** On $0,\ldots,7$ the formula simplifies to $g=(-s)\bmod8$. If $r=3$ this is immediate. If $r=2$, the four residues modulo 4 are distinct, so $s=0$ or 4. A smaller $r$ is impossible. On $0,\ldots,15$, the set $0,1,2,4$ has $s=7,g=1$, so negation on the *entire* board no longer works.

## Detecting the permutations that preserve defeat

**PROVED.** For $h\ge2$, a permutation of the $2^h$ addresses preserves all losing four-coin positions iff it belongs to the binary affine group. Indeed the losing sets are precisely the four distinct points of an affine plane. Translate the image of zero to zero. For distinct nonzero $u,v$, plane completion forces $\pi(u\oplus v)=\pi(u)\oplus\pi(v)$. The cases involving zero or repeated inputs follow directly. The converse is additivity plus cancellation of four translations.

For any dyadic isometry $Q$ of the $2^h$ addresses, the valuation of every difference is preserved, so
$$
 g(QX)\mathbin\oplus g(X)=\bigoplus_{x\in X}(Q(x)\mathbin\oplus x).
$$
This applies at every coin count. For $1\le k<2^h$, the isometries preserving every $k$-coin *value* have constant displacement when $k$ is even and zero displacement when $k$ is odd. Necessity follows by swapping one element between two $k$-sets with a common $(k-1)$-set. Constant displacement is sufficient by cancellation. Preservation of the losing predicate admits more maps than preservation of the value.

## All odd affine branches, at every precision

Fix odd integer $a$ and integer $c$. Use the guarded map
$$
 T(2x)=x,\qquad T(2x+1)=a x+c .
$$
Let $Q_h(n)=\sum_{j<h}2^j(T^j(n)\bmod2)$, the first $h$ parity bits. It is a permutation of residues mod $2^h$, and preserves their dyadic distances. Indeed two inputs of the same parity go to outputs whose difference is half the old difference times the odd unit $1$ or $a$; opposite parities separate at the first bit. Equivalently
$$
 Q_h(2x)=2Q_{h-1}(x),\qquad Q_h(2x+1)=1+2Q_{h-1}(ax+c).
$$
The usual Collatz code is $a=3,c=2$. [Bernstein and Lagarias, *The 3x+1 Conjugacy Map*](https://websites.umich.edu/~lagarias/doc/bernstein.pdf)

**PROVED.** For $h\ge2$ put $L=h-1$. The parity code preserves all losing four-coin positions on the $h$-bit strip iff at least one row holds:
$$
\begin{array}{c|c}
a\bmod 2^L & c\bmod 2^{L-1}\\\hline
 1 &0\\
 -1 &-1
\end{array}
$$
In particular the only integer parameter pairs preserving them at **every** depth are $(1,0)$ and $(-1,-1)$.

To prove this, $Q_h(0)=0$, so the plane theorem requires linearity. A linear $Q_h$ has linear reduction $Q_{h-1}$. Compare the codes for $2x+1,2x,1$, cancel their low bits, then use injectivity and linearity of $Q_{h-1}$. This gives
$$
 ax+c\equiv x\mathbin\oplus c\pmod{2^L}\quad\hbox{for every }x .
$$
Conversely this condition descends to all lower moduli. Induction in the recurrence gives linear action on the upper $h-1$ input bits and adds the same XOR column $Q_h(1)$ for the low input bit. To classify the congruence, write $c_j$ for bit $j$ of the residue of $c$. Test the single bits $x=2^j$: one must have $a\equiv1-2c_j\pmod {2^{L-j}}$. These tests are sufficient, since $x\oplus c=c+\sum_j x_j2^j(1-2c_j)$ as an integer congruence. The $j=0$ test fixes the sign of $a$, and all bits $j<L-1$ of $c$ must agree when $L\ge2$. This gives the table; at $L=1$ both rows hold for every odd $a$. At unbounded precision the sign is fixed by $a\bmod4$, giving the two integer pairs. The first code is the identity. The second code is $x\mapsto x\oplus(2x)\bmod 2^h$, as the recurrence verifies.

For classical Collatz, $Q_3=(1\ 5)$ in cycle notation. It takes the losing plane $\{0,1,2,3\}$ to $\{0,5,2,3\}$ with XOR 4. The same four integers witness failure at every greater precision by reduction. Exactly eight of the fourteen planes become nonplanes at three bits: the transposition affects precisely the planes containing one of 1 and 5. Each point lies on seven planes and the pair on three. The eight-site result speaks about finite parity prefixes; its consequence for ordinary Collatz is a statement about game positions encoded by prefixes.

Reproduce the finite examples, the direct mex comparison and all small parameter residues with `python3 cube_coins.py` in this directory.
