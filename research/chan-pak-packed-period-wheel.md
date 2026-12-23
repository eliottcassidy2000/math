# Packing the Chan–Pak residue switches into a linear number of bits

**PROVED.** Let $M\ge1$, $R$ any residue represented by an odd number,
$e=v_2(M)$, $m=M/2^e$, $G=\gcd(M,348)$, $z=M/G$ and
$n=\lceil\log_2 z\rceil$. Take $d$ the least even integer at least
$2e+n+12$ with $2^d=1\bmod m$, where the condition is vacuous for $m=1$.
Put

$$
K=40d+7,\qquad P=2^K .
$$

Choose a sum $s\equiv-1\bmod P$, also satisfying
$111+353s\equiv R\bmod29$ if $29\mid M$. In **every** interval
of $30P$ consecutive integers $a$ in $1\le a<s$, one can choose an
$a$ with $b=s-a$ for which the literal lower count $L(a,b)$ of the
[six-site Farey switch](../05-knowledge/results/chanpak_literal_square_shells_20261128/README.md)
is $R\bmod M$. The upper count is $L+2$ on the other side of one arc.
Both tournaments are strong. In particular the required suffix width is
$O(1+\operatorname{ord}_m(2)+\log M)$, with order one by convention at $m=1$.

The [crossing switches](../05-knowledge/results/chanpak_crossing_switch_wheel_20261128/README.md)
wrote bits in separate blocks of length comparable to the period.
Here one period accommodates many switches. The cancellation is an
identity of binary digit polynomials. It applies when all switches
are active at once.

## Which physical contributions must remain fixed?

The [complementary suffix law](../05-knowledge/results/chanpak_complementary_suffix_window_20261128/README.md)
at the physical addresses $2a,2b$ reads

$$
L=111+1280ab+287a+353b+
29\big(f(a)+f(b)+[a\text{ odd}]+[b\text{ odd}]\big),\qquad
f(0)=0,\quad f(2u+t)=f(u)+(1-t)(u+[u\text{ odd}]).
$$

Write $a=Pu+v$, $b=Pw+\bar v$ with $0\le v<P$ and $\bar v=P-1-v$.
Changing $v$ at fixed $u,w$ preserves $s$. The part of $f(a)+f(b)$
depending on $v$ is

$$
(u-w)(P-1-\operatorname{rev}_K(v))+g(v)
+[u\text{ odd}][v_{K-1}=0]+[w\text{ odd}][v_{K-1}=1],
$$

where bits are now numbered **from the least significant bit**, and

$$
g(v)=f(v)+f(\bar v)
=\sum_{i<j}\big(2^{j-i-1}+[j=i+1]\big)(v_i+v_j-2v_iv_j).
$$

These formulas follow by scanning the zeros in the recursion. A switch
preserving $v$ and its padded reversal modulo $M$, and fixing the top
bit, changes $L$ by $29\,\Delta g\bmod M$. For sites at distance $t$,
the quadratic coefficient in $g$ is $-2^t-2[t=1]$.

## Six rows with zero interaction

A row has $d$ sites, numbered $0,\ldots,d-1$ in increasing significance.
Six consecutive rows form a stack. Set $p=e+n+5$. Use any subset of
$\ell=3,\ldots,n+2$ all in one class modulo 3. Each switch has a position
$j=p-\ell$ and a binary setting $x_\ell$. Its changes in the six rows,
from setting zero to one, are the coefficients of

$$
U=(-1,\ 1,\ 1-Z,\ Z-1,\ 1-Z,\ Z-1).
$$

A constant term is a change at $j$, a linear term at $j+1$. Negative
sites are occupied at setting zero, positive sites at setting one.
All other sites are zero unless marked below. Distinct switches are
disjoint, with changed sites at distance at least two. Every changed
site has padding of at least $e+2$ at both ends of its row.

Each switch preserves the forward and reversed word modulo $M$. Modulo
$m$ this uses $\sum_r U_r=0$ and $2^d=1$. Modulo $2^e$ it uses padding.
In any longer surrounding word the switch has zero interaction modulo
$M$ with every fixed site outside its stack. Indeed the distances are
at least $e+2$, all on the same side, and the change is proportional
modulo the odd part to one of those two evaluations. This also handles
arbitrary changing sites in other stacks.

The mixed coefficient of any two different switches in $g$ vanishes.
For $j<k$, within the same rows it equals

$$
-2^{k-j}\sum_r U_r(1/2)U_r(2)=0
$$

as an integer, since $2+4(1-1/2)(1-2)=0$. Between rows the coefficient
vanishes modulo $2^e$ by padding. Modulo $m$ the two possible orders
have factors

$$
\sum_{r<s}U_r(1/2)U_s(2),\qquad
\sum_{r<s}U_r(2)U_s(1/2).
$$

Both vanish. Across the three consecutive opposite pairs of rows the
sums factor through zero. Inside them the total is $-1+1/2+1/2=0$.
Thus the switch polynomial of a stack is affine modulo $M$ after
$x_\ell^2=x_\ell$. All these cancellations concern *mixed* terms.
The individual linear terms can still depend on the occupied sites.

## Two marks give the exact binary weights

Place a second copy of the stack next to the first, now using the
complementary settings $1-x_\ell$ at each switch. Before adding marks,
the two affine contributions to $g$ sum to a constant modulo $M$.
Indeed the interactions with sites outside each stack vanish under a
change, and the linear incident weights at position $i$ in the full
word are $2^i+2^{K-1-i}$ for interior sites. These weights sum to zero
against a switch by the forward and reverse identities. The remaining
linear coefficients depend only on relative distances within each stack.

Mark one fixed occupied site at $p$ in row zero of the first stack and
another at $p$ in row two of the second stack, with rows numbered
from zero. Each mark sees only its own pair of rows in a switch change.
The other pairs lie on one side, cancel modulo $m$ by their opposite
coefficients and have enough padding modulo $2^e$. The first mark sees
a one moving from $j$ to $j+d$. It adds
$C_\ell=2^\ell-2^{d-\ell}$ to $\Delta g$. The second sees such a move
at $j$ and the reverse move at $j+1$ because its settings were complemented.
It adds $C_\ell-C_{\ell-1}$. All distances here exceed one. Thus a
single switch adds

$$
29(2C_\ell-C_{\ell-1})=87\cdot2^{\ell-1}
=348\cdot2^{\ell-3}\pmod M
$$

to the actual lower count. This identity removes the inverse power
*exactly*. Three such doubled stacks, one per class of $\ell\bmod3$,
write $348X\bmod M$ for every $0\le X<2^n$, using $36d$ sites.

## The remaining factors 4, 3 and 29

Use two more two-row blocks, each with a stationary one at $p+1$
in the first row and a one moving from $p$ to $p+d$. These contribute
$29(4-2^{d-1})$ each, by the distance-one bonus in $g$. They are
independent of each other and of the packed switches by the same
padding and period argument. Complete the word with two leading zeros
and one of the five-bit tails $00000,11101$, for $40d+7$ sites in all.
Unused blocks may be kept.

As in the [original mixed-modulus wheel](../05-knowledge/results/chanpak_cube_root_wheel_20261128/README.md),
initialize the switches at zero and tail at zero. Any $30P$ consecutive
addresses include 29 complete cells $[Pu,P(u+1)-1]$ with consecutive
$u$. When $29\mid M$, choose one with $Pu+v\equiv0\bmod29$. Then
$L\equiv111+353s\bmod29$ as required, and changing the tail adds 29
to $a$. Otherwise any complete cell works.

When $4\mid M$ the tail choice adjusts $L$ by 2 modulo 4. In fact
$g(v)\equiv2(v_1\mathbin{\rm xor}v_{K-2})\bmod4$ by the two shortest
distances, and the change keeps the reversal fixed modulo 4. Only the
linear terms in $a,b$ change the result. Oddness is automatic.
When $3\mid M$ the two adjacent moves each add 1 modulo 3 since $d$
is even, so use zero, one or two. They preserve the residues at 4
and 29. The resulting value $L_0$ has $L_0\equiv R\bmod G$.
For $z>1$ solve

$$
X\equiv ((R-L_0)/G)\,(348/G)^{-1}\pmod z,
\qquad 0\le X<z .
$$

For $z=1$ take $X=0$. Writing its bits completes the construction.

**FINITE-EXACT controls.** Run `python3 04-computation/experiments/chan_pak_packed_period.py`. The [companion script](../04-computation/experiments/chan_pak_packed_period.py) checks all 128 settings
of seven simultaneous switches at two placements, then two full decodes
for every modulus from 1 through 96 and seven extra moduli. It computes
the final $L$ independently with the one-bit $f$ recurrence. The widths
for $2^{31}-1$, $2^{32}-1$ and their product are 2,487, 2,567 and 39,687.
For $M=2^i-1$ the binary order is $i$ for $i\ge2$, so $K=O(i)$, optimal
in order for the register of $z$ distinct residues at fixed upper
coordinates. This writes a congruence in a bounded cell. It does not
force an exact Hamiltonian path count.
