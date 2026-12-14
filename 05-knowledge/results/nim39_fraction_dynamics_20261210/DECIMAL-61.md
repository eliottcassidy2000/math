# A seven-point index for 61 factors and three decimal sweeps

**PROVED.** The reduced ring for the two Collatz exit primes has balanced modulus
$$
 N=9\cdot19\cdot37=6327,\qquad M=3N=27\cdot19\cdot37=18981.
$$
Among its proper divisors, precisely the seven nontrivial squarefree ones occur as **nonzero additive orders carrying free choices** in the reduced table. Their doubling cycles count the exponent 61. Multiplication by ten runs through the 54 mixed cycles in three sweeps of length 18. The actual decimal words 174, 528 and 396 start one sweep apiece.

**FINITE-EXACT.** If we query an unknown signed conjugacy on every three-digit input, the remaining number of possibilities is $6\cdot2^{19}$. Requiring an odd function leaves just 12. The last of the 60 outer factors to become visible has smallest input **963**.

## Why this divisor family occurs here

Inherit the [divisor balance classification, DB1](../arithmetic_braids_20260917_divisors.md), the [Fano support and square-class distinction](../source_sink_fano_seven_divisors_20261201/README.md), [THM-4733, reflections on the divisor plane](../../../01-canon/theorems/THM-4733-divisor-plane-of-p2qr-versus-the-marked-path-tiling-cube-3-4-3-and-4-2-4-reflections.md) and the [signed table at 27](COLLATZ-27-ODD.md). The hostile case is 45, where some conjugacies fail oddness. The extra datum is the action inside a three-element fiber.

Writing $F,U,S$ for counts of nontrivial proper divisors, proper prime divisors and nontrivial proper squarefree divisors, respectively, the equation $F=U+S$ selects
$$
 p,\quad p^3,\quad p^2qr
$$
with distinct primes in the last case. In the last family the squarefree part has seven points, and the extra three proper divisors are $p^2,p^2q,p^2r$. Among odd balanced moduli themselves, primes and the branches with $p\ne3$ have only negation as signed conjugacy, since 9 does not divide the modulus. The cube 27 gives the six marked states. The third case with $p=3$ gives a family of reduced rings.

Use the two labelled arrows $H(x)=x/2,\ O_\pm(x)=(3x\pm1)/2$. Write a signed conjugacy as $J=-C$ where $C$ commutes with $H,O_+$. By [mixed fiber monodromy](../../../research/signed_collatz_mixed_odd_tables_fiber_monodromy_20261214.md), modulo $3N$ the permutation $C$ fixes units modulo 3 pointwise and all outputs reduce to their input modulo $N$. Over each reduced doubling cycle divisible by 3, choose a permutation of the three lifts at one point, commuting with the return around the cycle, and propagate by doubling. These choices are independent.

Take **any** $N=9qr$ with $q,r$ odd, distinct primes different from 3. Then
$$
 3\mid x\quad\Longleftrightarrow\quad
 \operatorname{ord}_{+}(x)=N/\gcd(x,N)\mid 3qr .
$$
The nonzero possible point orders here, excluding the order one of zero, are exactly the seven squarefree divisors greater than one. All points of the three excess proper orders and of top order $N$ are forced, since they have a unit 3-component. Thus the Fano labels are the additive-order strata of the movable part. The Fano line operation is square-class XOR, distinct from table addition.

At $q=19,r=37$ the number of cycles over order $d$ is $\varphi(d)/\operatorname{ord}_d(2)$. The orders of 2 are 2, 18 and 36 on the three prime factors. On the reduced nonzero 3-component the return goes around a three-cycle on the lifts if the other components vanish. In all other nonzero movable cases the return length is divisible by six, so each lift returns to itself.

| Order $d$ | Cycle length | Cycles | Choice per cycle |
|---:|---:|---:|---|
| 3 | 2 | 1 | $C_3$ |
| 19 | 18 | 1 | $S_3$ |
| 37 | 36 | 1 | $S_3$ |
| 57 | 18 | 2 | $S_3$ |
| 111 | 36 | 2 | $S_3$ |
| 703 | 36 | 18 | $S_3$ |
| 2109 | 36 | 36 | $S_3$ |

The nonzero total is $1+1+1+2+2+18+36=61$. The zero fiber supplies a $C_2$, pairing with the first line to make $C_6$. Hence the relative group is $C_6\times S_3^{60}$.

**One level down.** At modulus $N$ itself the reduced 3-component of movable points is zero modulo 3. The other two components give $1+1+18=20$ nonzero cycles, all with even period. The group is $C_2\times S_3^{20}$. Under oddness one pure 19 cycle keeps $S_3$, the pure 37 cycle keeps $C_2$, and the mixed 18 pair off. This gives $4\cdot 6^{10}$ odd conjugacies. The count identity $61=1+3\cdot20$ does not lift arbitrary conjugacies at the earlier level. Every upstairs signed map reduces to negation downstairs. This is the finite loss of freedom behind [rigidity in compatible towers](../../../research/signed_affine_collatz_multifactor_crt_centralizer_20261214.md).

## What the nine named words encode

Use the integer labels from the [Solfeggio carry calculation](../mod9_vortex_solfeggio_marked_carry_20261208/README.md). “Vortex” means the doubling permutation of the six units modulo 9. The signed word 852 is the path of 8 under multiplication by 4. The cubic generator 7 from the marked conjugacy is its inverse modulo 9, giving 825. This is arithmetic on the labels with no assumption about sound.

Modulo $999=27\cdot37$, left rotation of a three-digit decimal word, allowing leading zeros and identifying 999 with 000, is multiplication by 10. In fact
$$
 10=2^{-12}\pmod{999}.
$$
The two congruences are $10=2^6\bmod27$ and $10=2^{24}\bmod37$. Thus **every** signed conjugacy on this table commutes with digit rotation, even when it fails oddness. Adding one to each digit cyclically on 1 through 9 is the different order-nine operation in the earlier note.

Here is the complete CRT rectangle of labels.

| residue mod 37 / residue mod 27 | 12 | 15 | 18 |
|---:|---:|---:|---:|
| 26 | 174 | 285 | 396 |
| 10 | 417 | 528 | 639 |
| 1 | 741 | 852 | 963 |

Down each column is right rotation. The three columns give one lifted label at a common 37-component on each of the three outer reduced cycles of the 999 table. Indeed their residues modulo 9 are $3,6,0$, and the return after 36 steps fixes the lifts. Thus the nine labels have **27 possible images under $C$**. The three lift choices, one per column, are independent. Under oddness there are just **six** images. At fixed 37-component, negation followed by a half-turn of 18 doublings acts as negation on the 27-component. It pairs 12 with 15 and permits only 9 or 18 as the image of 18. This gives $3\cdot2$. Setwise stabilization fixes every label since their reductions modulo 333 are distinct. Negating the output palettes gives the corresponding images under $J$.

## Decimal motion on the larger ring

Modulo $M$ use multiplication by ten, with the residue modulo 999 still giving ordinary rotation. Now $10=2^{-1}\bmod19$. Write the unit coordinates at 19 and 37 as $2^u,2^v$. Doubling increments both exponents. Their relative phase $u-v\bmod18$ is the exact quotient by simultaneous doubling. Multiplication by ten adds
$$
 -1-24\equiv-7\pmod{18}.
$$
This is a generator. Over each phase there are three further possibilities $s=x_{(9)}(-1)^v\in\{0,3,6\}$, where $x_{(9)}$ denotes the residue mod 9. Both doubling and multiplication by ten preserve $s$. As 174, 528 and 396 have nonzero residues at both primes and give the three different $s$, they sweep the full 54 mixed cycles. The tempting first row of the rectangle fails because $285=15\cdot19$. This distinguishes reading a label at 999 from reading that integer in the larger ring.

### Exact cost of identifying an unknown signed conjugacy

Querying $J(x)$ reveals one image in one lift fiber, after the known negation. Each full $S_3$ requires two distinct images, and the two exceptional layers at 27 require one probe each. Even adaptive probes cannot use fewer, since the stabilizer of a single letter in $S_3$ still contains a transposition. Thus **122** probes are necessary and sufficient. Here is one optimal set.

* Use $10^j w\bmod M$ for $w\in\{174,528,396\}$, $0\le j<18$.
* Add $111,333,555$ for the pure 19 cycles and $19$ times $174,285,396$ for the pure 37 cycles. In the first triple 111 and 555 differ by the even discrete exponent of 5 at 19, but have opposite nonzero 3-components modulo 9. The candidate 222 instead duplicates the cycle of 111.
* For each of these 60 inputs $x$, query both $x$ and $x+6327\bmod M$. Finish with $3\cdot703$ and $9\cdot703$.

With an odd map promised, the group is $C_6\times S_3^3\times(C_2\times S_3)\times S_3^{27}$ by the [odd criterion](COLLATZ-27-ODD.md). Each component can be read on its own fiber. The answer is **65** probes, $2+6+3+54$. This is a permutation-base size. The 65 starts in the [binary board theorem](PRIME-BOARD-SPAN.md) instead count members of an affine basis.

### The sharp three-digit boundary

**FINITE-EXACT.** Query all $1\le x\le999$, or just $100\le x\le999$. For each of the sixty outer cycles classify an input by its orbit modulo $M$ above the reduced orbit modulo $N$. Exactly 19 cycles see one of their three lifts, 27 see two, 14 see all three. Thus every feasible transcript leaves $6\cdot2^{19}$ possible maps and needs **21 additional probes** in the worst case. In the odd subgroup only the pure 19 cycle with smallest representative 555 retains a free transposition among outer factors. Its lift minima are $555,1443,1887$. The residual count is $6\cdot2=12$ and three more probes suffice.

In the increasing input prefix the last first lift appears at 963, the last second lift at 2127, and the last third lift at 4569. The reduced cycle minima are respectively 963, 195 and 75. The odd condition brings the second-lift threshold for outer recovery down to 1443. In both groups the exceptional layer of additive order three upstairs requires reaching 6327. The integer 19 in the ambiguity count comes from this finite orbit census. The computation does not establish a law equating such counts with a prime factor.

## When decimal compatibility is itself required

**PROVED.** On $M_{a,c}=27\cdot19^a37^c$, $a,c\ge0$, additionally require $J(10x)=10J(x)$. The respective counts of signed and odd signed maps become
$$
 6^{1+a+3c+3ac},\qquad 6^{1+a}12^{c+ac}.
$$
In particular the joint counts at $M$ are $6^8$ and $5184=72^2$.

To see this, use the [lifted orders of 2](COLLATZ-27-ODD.md#the-exact-product-at-every-precision). At each positive 19 level, ten has exponent $-1\bmod18$ in base 2. At each positive 37 level it has exponent $24\bmod36$. The higher digits of these exponents do not affect the following transport on the 27-component.

* At zero in both other components multiplication by ten is already a power of doubling. There are six choices.
* At a pure 37 level ten agrees with a doubling power even on the 27-component. This leaves $6^3$ choices, or 12 after oddness.
* At a pure 19 level cancel the motion on that component by the inverse doubling power. On the multiples of 3 modulo 27 the residual multiplier is $20\equiv2\bmod9$. Thus the three reduced fibers move together under doubling. Their choices collapse to the same $C_2\times C_3$ as on the exceptional layers. They are already odd. Counting just the interchange of two reduced cycles would miss the nonidentity return on their lifts.
* At each mixed level pair the relative phase still advances by $-7$, since the two component orders have gcd 18. After 18 decimal steps compensate by a common doubling power, which exists by CRT and has exponent zero modulo 36. The return on lifts is trivial. Thus the three sweeps give $6^3$ choices. For negation combine nine decimal steps with a doubling exponent equal to the half-period minus nine times the local decimal exponent at each prime. These two congruences agree modulo 18, and the exponent is $18\bmod36$ by the 37 equation. The product realizes the desired negatives on both components while fixing multiples of 3 on the 27-component. The residual negation there pairs the two nonzero reduced fibers and forces a transposition centralizer on the zero fiber, giving $6\cdot2=12$ choices.

These are symmetries of labelled modular arrows. Integer Collatz trajectories still require their parity guards.

Run **python3 -B collatz_decimal_fano.py** here. The [checker](collatz_decimal_fano.py) computes orbits and prefix thresholds and independently counts by [permutation transport](collatz_27_odd.py) with optional fixed probes and the extra decimal generator. It checks the two power formulas on eight exponent pairs including $(2,1)$ and $(1,2)$.
