# A ternary Collatz readout controller with a 37-step, 16-digit block

**Proved, with an exact finite block certificate.** For each \(r\ge1\) and each unit \(y\bmod3^r\), a shortcut Collatz word of length at most
\[
          37\left\lfloor\frac{r-1}{16}\right\rfloor
          + C_{(r-1)\bmod16}+2
          \ \le\ \frac{37}{16}r+3
\]
sends the formal input \(0\bmod3^r\) to \(y\). Here \(C_0=0\) and the integer table is below. Moreover, one can choose an **actual positive odd starting integer** of valuation exactly \(r\) with that same word and output residue. The starting integer may depend on \(y\), and is not supplied by a fixed tournament seed bank. This distinction is essential: the [shared-root H29 bank](shared_root_radix_lattice_20261210.md#4-a-collatz-loss-that-modular-controllers-cannot-pay-for-this-grammar) at a fixed order needs an exponential horizon for its actual trajectories, even though access from an unrestricted starting class is linear.

## 1. Strip odd steps with a precision budget

Write \(D(x)=x/2\), \(U(x)=(3x+1)/2\), and use these as two affine maps on residues modulo powers of 3. The map \(D^{e-1}U\) reads \((3x+1)/2^e\); the corresponding inverse strips one ternary digit:
\[
                     y\longmapsto (2^e y-1)/3.
\]
At precision \(3^{j+1}\) this is allowed for \(2^e y\equiv1\bmod3\), and gives one residue at precision \(3^j\). Require that the new residue be a unit. For a unit \(y\bmod3^{j+1}\), let \(d_j(y)\) be the minimum total number of shortcut steps to strip exactly \(j\) odd steps in this fashion, ending at a unit modulo 3. Thus \(d_0(1)=d_0(2)=0\). Define \(C_j=\max_y d_j(y)\). These maxima are about the requirement of exactly \(j\) strippings and a unit predecessor, not the least covering radius of the relaxed affine graph.

Every strip can be made: of the two smallest positive exponents of the required parity, at most one produces a multiple of 3 after division, since their numerators differ by a unit times 3 modulo 9. Hence \(C_j\le4j\). More importantly, the maxima are **subadditive**. To strip \(j+k\) digits from any unit, first choose a \(j\)-strip path using only its residue modulo \(3^{j+1}\). At full precision the same path gives a unit modulo \(3^{k+1}\); then choose a \(k\)-strip path. This proves \(C_{j+k}\le C_j+C_k\) and gives a literal block compiler. It is important that the first path ends in a unit, not merely that it reaches a residue class.

As a lower benchmark for this **exact-digit** model, a prescribed \(j\)-tuple of positive gap lengths reaches exactly two residues modulo \(3^{j+1}\) from the two final unit residues (the forward affine map has slope \(3^j/2^H\)). There are \(\binom H j\) tuples of sum at most \(H\). It follows that \(\binom{C_j}{j}\ge3^j\), so the subadditive limiting cost per stripped digit lies between the root \(\lambda>1\) of
\[
               \lambda\log\lambda-(\lambda-1)\log(\lambda-1)=\log3
\]
and \(37/16\). No conclusion about optimality of this interval is claimed.

## 2. One cyclic pass gives a full exact table

For fixed \(j\), compute all \(d_j\) on the units modulo \(m=3^{j+1}\) by a nearest-offer scan on the doubling cycle. Doubling is one cycle of length \(2\cdot3^j\) because \(v_3(4^a-1)=1+v_3(a)\) (first apply the binomial theorem to powers of 3, then to the prime-to-3 part). After the first inverse doubling, one can either double again or take the inverse odd branch. Thus
\[
        d_j(u)=\min\{\,1+d_j(2u),\ b(2u)\,\},
\quad b(v)=
  \begin{cases}
  1+d_{j-1}((v-1)/3) & v\equiv1\bmod3,\ (v-1)/3\text{ a unit},\\
  +\infty & \text{otherwise}.
  \end{cases}
\]
Representatives for division are taken in \([0,m-1]\). Initialize at \(u_0\) with least \(b(2u_0)\). This is its exact cost, since deferring the first strip incurs positive cost and no subsequent offer can be smaller than the least offer. Traverse the cycle once in the reverse direction, using the recurrence from the already known next state. This proves the finite computation finds minima, not just a family of successful short paths. It costs \(O(3^j)\) operations and stores a byte per residue for the displayed depths.

| Digits \(j\) | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| \(C_j\) | 4 | 7 | 10 | 12 | 14 | 17 | 19 | 21 |
| Digits \(j\) | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
| \(C_j\) | 23 | 25 | 27 | 29 | 31 | 33 | 35 | 37 |

The [exact replay](../../04-computation/experiments/collatz_ternary_unit_horizon_20261210.js) verifies the circular scan and matches direct inverse-gap minimization at every unit through depth 7. A witness for \(C_{16}\) is \(105455518\bmod129140163\). The apparent \(2j+5\) block cost at the large displayed depths is finite-only evidence and is not used at greater depths.

## 3. Close the controller and restore honest parity

Strip \(r-1\) digits in blocks of size 16 with the appropriate remainder. The final unit modulo 3 is reached from 0 either by \(U\), or by \(U\) then \(D\). Reverse the chosen schedule of inverse gaps to obtain the desired word. This word begins with \(U\). The block bound plus the table gives the displayed inequality (in fact the additive constant needed after replacing \(r-1\) by \(r\) is \(45/16\)).

Now let \(H\) be the chosen length. The word has one valid dyadic cylinder modulo \(2^H\): inductively each bit fixes the next input bit, because after \(k\) steps replacing the previous input by \(x+2^k\) changes the intermediate value by the odd value \(3^s\), where \(s\) is the odd count so far. This is the usual [arithmetic-progression calculus of Collatz paths](https://arxiv.org/abs/2506.19115). Combine that dyadic cylinder with \(x\equiv3^r\bmod 3^{r+1}\) by CRT. Its least positive representative is at most \(2^H3^{r+1}\). It is odd, has exact valuation \(r\), really follows the word, and produces \(y\bmod3^r\). CRT restores the lost parity sidecar by moving the input; it does not show that a particular finite grammar or any specific seed lies in the right cylinder.
