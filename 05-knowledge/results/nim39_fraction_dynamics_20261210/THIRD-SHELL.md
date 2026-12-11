# Three signed counts determine the third valuation shell from the top

**PROVED.** Use the native ordered-triple count $T_v(h)$ and the signed prefix sum $S_v$ of [the penultimate-shell calculation](PENULTIMATE.md). For $h=v+3$ and $N=2^h$,
$$
 T_v(h)-N^2=64\big(S_v^2+R_1^2+R_3^2\big).
$$
For each canonical prefix $a<2^v$, put $m=m_v(a)$, $A=3^m\bmod8$, $b=T^v(a)\bmod8$, $s=(m+b)\bmod2$, and $F(z)=Q_3(Az+b\bmod8)$. Define
$$
 R_u=\sum_{a:\,s=1}(-1)^{\operatorname{bit}_2(F(0)\oplus F(u))},\qquad u=1,3 .
$$
Here bit 0 is the least significant bit. For every $v\ge2$ the excess is $384\bmod512$, hence has exact 2-adic valuation seven. At the penultimate shell the valuation is six.

### Why only two more signs survive

On the low two bits the section permutes an odd mask $u\bmod4$ by keeping its bit 1 when $s=0$ and toggling it when $s=1$. This follows from the affine modulo-four calculation in the penultimate proof. On three bits write $z=i+2j+4w$. The highest output bit of $F(z)$ is $w+f(i,j)$ over $\mathbf F_2$. The coefficient of $ij$ in $f$ is $1+s$.

Indeed, toggling $j$ adds $2A\bmod8$ to the arithmetic input $Az+b$ when $j$ passes from 0 to 1. Its bit 2 changes by $(A-1)/2+\operatorname{bit}_1(b+Ai)$ modulo 2. The latter bit has coefficient $(A-1)/2+(b\bmod2)=s$ in $i$. Composing with $Q_3$ adds the term $u_0(1+u_1)$ to bit 2 of an arithmetic input with low bits $u_0,u_1$, since $Q_3$ exchanges 1 and 5 and fixes the other six residues. The coefficient of $ij$ in $u_0u_1$ is 1 because $u_0=i+\text{constant}$ and $u_1=j+s i+\text{constant}$. These two contributions give $1+s$.

For each $u=1,3$, the relative input representatives are $z=0,2$. Toggling $z$ between them changes the top derivative bit by $1+s$, since the odd mask flips $i$. When $s=0$ the two representatives cancel in the signed top-bit difference. When $s=1$ they have the same sign, read at $z=0$, and feed the *opposite* low label. Adding 4 to the input mask adds 4 to the output mask. Thus on functions that depend only on the mask modulo 4 the four-state shell matrix acts by the two-state matrix with eigenvalues $1,S_v/2^v$. In the orthonormal basis of differences between the masks $u$ and $u+4$ for $u=1,3$, it acts by an off-diagonal matrix with entries $R_1/2^v,R_3/2^v$. These two invariant subspaces are orthogonal, and the squared Frobenius norm is $T_v(h)/N^2$. This proves the formula. The denominator result gives $S_v\equiv2\bmod4$ for $v\ge2$, so $(2^v-S_v)/2$ eligible prefixes is odd. Each $R_u$ is odd, and the three squares sum to $6\bmod8$. [Two-state denominator](SECTION-LIMIT.md#every-two-state-shell-contributes-a-distinct-eigenvalue-tending-to-zero)

| Width $h$ | $S_v$ | $R_1$ | $R_3$ | $T_v(h)$ |
|---:|---:|---:|---:|---:|
| 22 | 34 | 395 | 853 | 17,592,242,670,976 |
| 23 | 50 | 521 | 1,043 | 70,368,831,332,224 |
| 24 | 706 | 1,241 | 1,157 | 281,475,192,849,280 |

**FINITE-EXACT.** The width-23 entry preceded completion of its full Metal census. The width-24 entry uses only a parity table. To reproduce using the parity-table loop in [the penultimate note](PENULTIMATE.md), run it through $j=24$ and apply the following function to the table $q=Q_h$ at the desired width. The high three parity bits encode $Q_3(b)$ and $Q_3$ is its own inverse.

```python
def third_shell(q, h):
    v = h - 3
    size = 1 << v
    q3 = (0, 5, 2, 3, 4, 1, 6, 7)
    signed = r1 = r3 = 0
    for a in range(size):
        word = q[a]
        odd = (word & (size - 1)).bit_count() & 1
        b = q3[word >> v]
        slope = 1 + 2*odd
        swap = (b + odd) & 1
        signed += 1 - 2*swap
        if swap:
            r1 += 1 - 2*((q3[b] ^ q3[(b + slope) % 8]) >> 2)
            r3 += 1 - 2*((q3[b] ^ q3[(b + 3*slope) % 8]) >> 2)
    return signed, r1, r3, 2**(2*h) + 64*(signed**2 + r1**2 + r3**2)
```

### Every deeper shell has an extra factor of two for every dyadic isometry

**PROVED.** For any tree isometry $F$ on $h$ binary digits, $T_v(F;h)\equiv0\bmod256$ whenever $t=h-v\ge4$. The same congruence holds for its excess over $N^2$. Thus for the native map, moving inward from the top gives excess zero, then exact valuations six and seven when $v\ge2$, then at least eight throughout the rest of the table. The bound eight is sharp for the native $h=10,v=6$ stratum, whose excess is $79{,}104=256\cdot309$.

Write $M=2^{t-2}\ge4$. For each common low prefix $a<2^v$, the two subtrees at the first differing bit define dyadic permutations $A_a,B_a$ on $2M$ suffixes. Choose one input at the even relative child, and restrict the remaining suffix $x$ to $0\le x<M$ by the commuting top-bit flip. An input direction has relative odd label $1+2u$; take $u<M$ as representative of its top-bit pair. The two suffixes above the differing bit are $x$ and $x\oplus u$. Put
$$
 H_a(u,s)=\#\{x<M:A_a(x)\oplus B_a(x\oplus u)=s\},\qquad 0\le s<2M .
$$
Each represented input contributes four equal derivatives, and the partner direction contributes the same score. Hence $T_v=32\sum_{u,s}(\sum_a H_a(u,s))^2$. It suffices to show that each diagonal inner product $\langle H_a,H_a\rangle$ is a multiple of eight and each mixed inner product $\langle H_a,H_b\rangle$ is a multiple of four.

A mixed product counts $x,y,z,w<M$ with $x\oplus y\oplus z\oplus w=0$ and
$A_a(x)\oplus B_a(y)\oplus A_b(z)\oplus B_b(w)=0$. Fix their bits below $M/2$, respecting the first equation. The bits of weight $M/2$ in $x,y,z$ are three free booleans, and their sum determines the one in $w$. The output equation modulo $M$ is independent of all three because a dyadic permutation passes its current bit through with a toggle depending only on lower bits. Its last bit, of weight $M$, gives one affine equation in the three free bits: each output term depends on just its argument's single free bit. There are zero, four or eight solutions, proving the mixed divisibility.

For a diagonal product write $A=A_a,B=B_a$. The solutions with $x=z$ and $y=w$ contribute $M^2$. Each other solution corresponds to two unordered pairs, $\{x,z\}$ and $\{y,w\}$, with the same nonzero input difference $e$ and the same respective $A$- and $B$-output differences. Each matching pair of pairs gives four ordered solutions. For $e\ne M/2$, select each representative with its least changed bit clear. The bits of weight $M/2$ of the two representatives are both free. The output equality modulo $M$ ignores both; at weight $M$ it gives one affine constraint on two bits. This contributes an even number for each set of lower bits. For $e=M/2$ every output difference is $M/2\bmod M$, with two possible top bits. If $a_i,b_i$ count the pairs in these bins, then $a_0+a_1=b_0+b_1=M/2$ is even and $a_0b_0+a_1b_1$ is even. The total number of matching unordered pairs of pairs is even. Since $8\mid M^2$, the diagonal divisibility follows.
