# The six marked states at 27 as a Sierpiński and Collatz clock

**PROVED.** For the six-state component with fixed gain 100, an old count and one marked comparison recover all six odd multiples of three modulo 36. On the actual numbers $M_e=78557\cdot2^e+1$, the divisibility test at 5 is exactly the bipartition of the flip graph, 19 selects its two central vertices and 73 selects its two high leaves. The first change of valuation in the odd Collatz trajectory of $M_e$ reveals which of the two arms was marked. Reduction modulo 19 suffices.

The graph is a tree. Traversing it is different from iterating a six-cycle. The correspondence identifies states, allowed changes of address, and divisibility tests. It gives no assertion about long-run Collatz convergence or loss on general Gilbreath paths.

The [Pythagorean chart and binary lift](HALF-PRIME-TRIANGLES.md#each-of-the-six-states-contains-a-full-binary-coordinate) give arbitrarily many independent binary digits within every marked state. The [six signed conjugacies at 27](COLLATZ-27-ODD.md) use the same two coordinates. With both exit primes the table has 61 independent group factors of order six.

## Recovering the mark from actual comparisons

Use the first representative for 27 from [the all-order gain theorem](GILBREATH-CHANPAK-100.md). The old outmasks are $(4,1,34,7,15,91,31)$ with vertices numbered from zero. The new vertex beats $0,2,4$. Write $H$ for the old Hamiltonian path count. Ignore permutations of exterior transitive padding. Relative to this representative the coordinates are
$$
x=(H-27)/6\in\{0,1,2\},\qquad b=\mathbf1_{1\to3}.
$$

The table of legal old-arc reversals preserving the increase 100 is

    b=0       27  —12—  33  —15—  39
                         |13
    b=1       27  —23—  33  —35—  39

Here $ij$ on an edge denotes a pair of **vertex labels**. At a 33 state vertices 1 and 3 have identical comparisons with every other vertex. Exchanging them carries one arm onto the other. This supplies an actual comparison bit for the double occurrence of each count. The checker reads the graph from the marked tournament, including the neutral edge. The transposition is an isomorphism *between* the two labelled presentations, not an automorphism of either one. Forgetting labels while keeping the new vertex leaves just three pointed isomorphism classes. Reversing the naming convention changes $b$ to $1-b$.

## The restored binary decision in a seven-prime cover

For the multiplier 78,557 set
$$
e\equiv H+18b=27+6x+18b\pmod{36}.
$$
This is the unique assignment with the initial leaf at 27, increasing $H$ by six represented by increasing $e$ by six, and arm exchange represented by the nonidentity half-turn. It is a *marked* assignment. The naked unlabelled graph does not specify a preferred arm.

Let $D(e)$ be the subset of $\{3,5,7,13,19,37,73\}$ dividing $M_e$. The last two columns are residues modulo 19. The integer $Y_e$ is the Collatz exit defined below.

| $x$ | $b$ | $e$ mod 36 | $D(e)$ | $M_e$ | $Y_e$ |
|---:|---:|---:|---|---:|---:|
| 0 | 0 | 27 | 37 | 9 | 8 |
| 1 | 0 | 33 | 5, 19 | 0 | 12 |
| 2 | 0 | 3 | 73 | 13 | 6 |
| 0 | 1 | 9 | 5 | 9 | 15 |
| 1 | 1 | 15 | 19 | 0 | 11 |
| 2 | 1 | 21 | 5, 73 | 13 | 17 |

The [seven-prime phases](../shannon_sierpinski_cover_rigidity_78557_20261213.md) give exactly
$$
[5\mid M_e]=(x+b)\bmod2,\quad [19\mid M_e]=[x=1],\quad
[73\mid M_e]=[x=2],\quad [37\mid M_e]=[x=b=0].
$$
Thus 5 toggles on **every** legal flip. The endpoints with $b=0$ are exactly the two residues missed by the five Ogg primes in this particular cover, as in [the live-cell clock](SIERPINSKI-CLOCK-78557.md). Allowing further Ogg primes changes the divisor question.

The unique minimal separating subset of these seven detectors is $\{5,19,73\}$. Without 5 the centers agree. Without 19 the states $(1,0),(0,1)$ agree. Without 73 the states $(2,1),(0,1)$ agree. Conversely 19 and 73 recover $x$, then 5 recovers $b$. These tests concern separate prime divisibilities. OR of all seven is constant on a cover.

### Why the construction works on all 144 phase assignments

Inherit the [forced radix trie](../selfridge_adaptive_radix_trie_20261213.md) for this fixed prime palette. After the guards 3 and 5 there are nine sites in one mod-four class. The guards 7 and 13 take different mod-three rows of three sites. The last row contains one mandatory site apiece for 19, 37 and 73. Restore the three partners obtained by adding 18. This operation preserves parity and the mod-three row, and reverses the mod-four decision. It gives the six sites over that final row.

Let $t$ be the mandatory 37 site. Of $t\pm6$ exactly one is congruent to the 19 site modulo 18. Write it $t+d$, with $d\in\{6,-6\}$. The three sites modulo 18 are then $t,t+d,t+2d$. Label the six sites by
$$
e=t+dx+18b\pmod{36}.
$$
The guards 3, 7 and 13 miss the six sites by parity or row. The 19 and 73 guards have periods 18 and 9, so each recognizes both partners of its site. The 37 guard has period 36 and recognizes just $t$. The 5 guard fires at $t+2$ modulo four. These facts prove exactly the four displayed tests for **every** cover on the palette. For 78,557 the inherited phase data give $t=27,d=6$. This is why the old count itself supplies the exponent on the first arm.

**Exact loss of information.** Retaining the six exponents and their signatures determines $t,d$ and leaves two possible full covers. In the trie these differ only in the order of the rows assigned to 7 and 13. A single off-row query at $t+4$ distinguishes them, since it is in the surviving mod-four class and on one of those two rows. The paired least positive odd CRT representatives for the observed six-site data are 78,557 and 92,452,757 modulo 140,100,870. The checker constructs all 72 fibers of size two. This is a statement about the specified palette only.

## Reading an actual initial Collatz segment at 19

For odd $n$ write $U(n)=(3n+1)/2^{v_2(3n+1)}$. For every positive odd $K$ and odd $e=2m+1$, the input $K2^e+1$ pays valuation two exactly $m$ times before paying valuation one. Indeed after $i\le m$ steps it is $3^iK2^{e-2i}+1$. At $i=m$ the next numerator is $2(3^{m+1}K+2)$ with odd parenthesis. The odd value immediately after that step is therefore
$$
Y_e=2+K3^{(e+1)/2}.
$$
For our six exponent classes the forward step by six satisfies **over the integers**
$$
Y_{e+6}-2=27(Y_e-2).
$$
Adding 18 applies this multiplier three times. These are changes between initial segments for different inputs. They do not describe advancing six steps along one orbit. A negative displacement uses the inverse when the earlier exponent is available. Cyclic wraparound is justified only after reduction.

Write $e=3+6j$, $j\ge0$. With $K=78557$ define
$$
A_j=(M_e-1)/(8K)=64^j,\qquad B_j=(Y_e-2)/(9K)=27^j.
$$
Since $27-8=19$, modulo 19 one gets $B_j=8^j$, $A_j=B_j^2$. The order of 8 is six, with cube $-1$. Thus the input residue sees three states and the exit residue sees **all six**. Arm exchange negates the centered exit. In the original coordinates
$$
M_e\equiv 1+15(Y_e-2)^2\pmod{19}.
$$
The same decoding of $j$ holds with the corresponding normalization for any odd $K$ prime to 19 and $e\equiv3\pmod6$. The four divisibility tests above require the specified cover. The starting residue alone does not determine which initial Collatz segment to take.

The forward and backward centered exit multipliers at 19 are $8,12$. These are exactly the two marked Snaky slopes, and the negatives of $3/2,2/3$ modulo 19 [the signed-slope calculation](FRACTIONS.md). Here the identity $3^3=2^3$ in the residue field comes from the three extra valuation-two steps. It selects 19 uniquely among primes. This is a scalar correspondence. Neither Snaky board occupancy nor its full affine translations are encoded.

### Exactly two prime fields read the six states

Require the exit residue to depend only on $j$ modulo six and distinguish all six values, for all $j\ge0$. For primes dividing $3K$ the exit is constant. Otherwise the requirement is precisely that $27$ have order six. This forces
$$
p\mid\Phi_6(27)=27^2-27+1=703=19\cdot37.
$$
Both primes work since $27^3=-1$ and $27\ne-1$ in both fields. Thus the very same prime pair as in [the joint ordered-fraction clock](FRACTION-CLOCK-19.md) arises directly from the Collatz exit. The two input maps differ:
$$
\begin{array}{c|c|c}
p&\text{multiplier comparison}&\text{normalized input from exit}\\ \hline
19&27-8=19&A_j=B_j^2\\
37&64-27=37&A_j=B_j
\end{array}
$$
Combining the two gives $A_j=38B_j-37B_j^2\bmod703$ by the two CRT idempotents. At 37 the original input already retains the twin bit. At 19 it is recovered on exit.

### A sharp higher-precision repair

For every $a\ge1$ put $L=6\cdot19^{a-1}$. Modulo $19^a$ the two bases $8,27$ have order $L$. Both have order six modulo 19 and both sixth powers differ from 1 by a multiple of 19 but not of $19^2$. Raising a principal unit to the 19th power increases that valuation by one by binomial expansion. Both elements therefore generate the full preimage of $\langle8\rangle$ under reduction to 19, which has size $L$.

Consequently $Y_e$ separates $j$ modulo $L$ and $M_e$ separates $j$ modulo $L/2$. The two-to-one projection persists, but the half-turn on exponents is now $18\cdot19^{a-1}$. The literal square relation persists only on the sharp sublattice
$$
B_j^2\equiv A_j\pmod{19^a}
\quad\Longleftrightarrow\quad
19^{a-1}\mid j.
$$
Indeed $(27/8)^2-1$ has valuation one and its $j$th power minus one has valuation $1+v_{19}(j)$ for $j>0$. For $j=0$ both sides hold. On *all* addresses use the unique $u_a$ modulo $L$ with $8^{u_a}=27$. Then
$$
B_j^2=A_j^{u_a}\pmod{19^a},\qquad u_1=1,\quad u_2=25,\quad u_3=139.
$$
This power correction is invertible on the input subgroup. It preserves the two-sheet projection at all precisions. Seeing a higher digit needs the exponent lift as well as the tournament state.

At $37^c$ the input and exit remain in bijection. Both 64 and 27 have order $6\cdot37^{c-1}$ by the same argument, since their sixth powers are respectively $38$ and $334$ modulo $37^2$. The literal identity $A_j=B_j$ holds exactly when $37^{c-1}\mid j$, by $64-27=37$. For the joint modulus $19^a37^c$ with $a,c\ge1$ both observations have the same period $6\cdot19^{a-1}37^{c-1}$ by taking least common multiples. The extra factor 37 removes the twofold ambiguity at every depth.

## A cost for keeping the mark in a binary clock

The [six-bit equivariant Selfridge check](../selfridge_cyclic_equivariant_six_bit_check_20261213.md) uses the primitive ninth-root factor. Its column at $e+18$ equals its column at $e$. If a linear check on the 36 raw coordinates commutes with one-site rotation on all inputs, how many output bits suffice to distinguish the six **unit columns** at the tournament addresses?

**PROVED. The minimum is nine.** Let $v$ be column zero and $A$ the induced shift. Its orbit length $r$ divides 36. Distinctness on a coset of the multiples of six means $r/\gcd(r,6)=6$, forcing $r=36$. Hence all 36 columns must be distinct. The annihilator of the cyclic vector over $\mathbb F_2$ divides
$$
X^{36}-1=(\Phi_1\Phi_3\Phi_9)^4.
$$
The irreducible degrees are 1, 2 and 6. A factor $\Phi_9$ is necessary for the odd part 9. Some factor must occur at least three times for the 2-part 4, since multiplicities at most two divide $X^{18}-1$. The unique least degree is nine, attained by $\Phi_1^3\Phi_9$. Reduction modulo this polynomial has column period 36. It retains the previous single-error distinction since it projects onto $\Phi_9$. This is a cost of equivariance on the full raw clock, not the information cost of labelling six isolated states.

## Replay

Run `python3 -B gilbreath_27_clocks.py` from this directory. The [checker](gilbreath_27_clocks.py) recovers all legal flips, tests the detector separation, reconstructs the six-site data for the 144 addresses, follows actual odd Collatz steps on 72 successive exponent positions and their successors, checks sample lifts through $19^7$, and enumerates the clock divisors. The all-precision conclusions follow from the valuation argument.
