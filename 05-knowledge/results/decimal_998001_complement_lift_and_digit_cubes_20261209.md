# 998001: the missing decimal block, its complement lift, and the cube-of-digits report

This extends the [digit-cube gates and shortest inverse](digit_cube_ternary_gates_two_step_20261208/README.md), the [decimal cube/divisor alphabet](decimal_cube_divisor_alphabet_collatz_independence_20261204/README.md), the [curried carry tower](curried_euler_zeckendorf_seam_20261209.md), and the [cusp–tournament complexity dictionary](mazur_cusp_tournament_complexity_dictionary_20261209.md). The famous [counting decimal of \(1/998001\)](https://cms.math.ca/wp-content/uploads/2025/07/Wholeissue_51_6-2.pdf#page=28) is the starting example, not the new claim. The new rule keeps the whole conditional block distribution when one more power goes in the denominator.

## 1. The return map and the extra digit of carry

Work first in any **even** block base \(B\ge 4\), with \(D=B-1\), hence \(D\) odd. For decimal take \(B=10^k\). For each \(e\ge1\) and numerator \(1\le c<D\) with \(\gcd(c,D)=1\), use the base-\(B\) long division of \(c/D^e\). Remainder \(R\) reports block \(q=\lfloor BR/D^e\rfloor\) and is sent to \(BR\bmod D^e\).

The clock has exact period \(N_e=D^{e-1}\) and visits exactly the remainders \(c\bmod D\) in \([0,D^e)\). In fact
\[
 (1+D)^{D^{e-1}}\equiv 1+D^e \pmod {D^{e+1}}.
\]
For the induction, raise the identity to power \(D\). The term involving \(\binom D2\) has the required extra factor of \(D\) since \(D\) is odd; the higher terms are divisible as well. At each stage any return upstairs is a multiple of the old period; stepping by the old period adds the unit \(c\) in the new remainder digit modulo \(D\). So exactly \(D\) old laps are needed. This is the precise version of “each lap looks trivial at the old resolution but together the laps exhaust the new one.” After rescaling the lift digit by \(c^{-1}\), the added digit increments by one per old lap. For \(B=1000\), \(D=3^3\cdot37\); the coarser two prime clocks at the square are 27 and 37, and at the cube 729 and 1369.

Taking \(c=1,e=2\), the remainders appear as \(1+jD\) in increasing \(j\). Their reported blocks are \(0,1,\ldots,B-3,B-1\), in that order. Thus \(1/998001=0.\overline{000\,001\,002\,\ldots\,997\,999}\); the 998 is missing. For decimal the minimal digit period is \(kD^{e-1}\): modulo \(D=10^k-1\), 10 has exact order \(k\), so any return must be a multiple of \(k\) and is then governed by the block clock just proved.

The plus/minus binomial companion is useful: \(999^2=998\,001\), \(999^3=997\,002\,999\), while \(1001^3=1\,003\,003\,001\) displays the \(1,3,3,1\) row with no borrowing. The reciprocal starts instead with coefficients of \((1-z)^{-2}\) (counting integers), evaluated at \(z=B^{-1}\) and multiplied by \(B^{-2}\). Compare the [89 decimal seam](petersen_berggren_89_chambers_20261208/README.md): with \(F_0=0,F_1=1\), \(1/89=\sum_{n\ge0}F_n10^{-n-1}\) because the resolvent is \(z/(1-z-z^2)\). Both are linear recurrences **before** carrying; the normalized decimal words are not raw coefficients indefinitely.

## 2. The conditional complement theorem

Fix any old remainder \(R\), write \(x=R/D^e\), and let \(q=\lfloor Bx\rfloor\). The lifted remainders over it are \(R+jD^e\) for \(j=0,\ldots,D-1\). Their reported blocks are
\[
 q'_j=\left\lfloor\frac{B(j+x)}D\right\rfloor
     =j+\left\lfloor\frac{j+q}D\right\rfloor.
\]
The fractional part of \(Bx\) is less than one and cannot change the latter floor. Hence the \(D\) new reports are every block in \(\{0,\ldots,D\}\), exactly once, **except \(D-q\)**. This is a conditional histogram over all lifts of a marked old remainder, not a claim of independence for consecutive time blocks.

If \(h_e(v)\) denotes the count of block \(v\) per cycle, then
\[
 h_{e+1}(v)=N_e-h_e(D-v),\qquad h_1(v)=1_{v=c}.
\]
Unwinding the reflection gives the following exact histogram:

| Denominator exponent | Baseline count per block | Exception |
|---|---:|---|
| \(e\) odd | \((N_e-1)/B\) | one extra \(c\) |
| \(e\) even | \((N_e+1)/B\) | one fewer \(D-c\) |

In the \(k=3\) example the denominator \(998001=999^2\) skips 998; the denominator \(997002999=999^3\) has 998 copies of each block **and one extra 001**, at aligned cuts. At offsets of one or two decimal digits the numerator phase is \(c=10,100\). The deleted blocks become 989 and 899 and the extra blocks become 010 and 100. Moving the cut changes order, but does not change the digit multiset of the exceptional block. The same holds for every \(k\): an extra \(1\) in one place versus a missing block with exactly one \(8\) and \(k-1\) nines.

The normalized conditional transition is \(K=(J-S)/D\), where \(J\) is the all-ones matrix and \(S\) reflects \(q\leftrightarrow D-q\). On functions of zero uniform mean the action is \(g\mapsto -g(D-q)/D\). The symmetric centered functions have eigenvalue \(-1/D\), the antisymmetric ones \(+1/D\). One block label carries a very small signed bias to the next *denominator level*; after two levels every centered view is scaled by \(D^{-2}\). No such conclusion is assumed for ordinary time adjacency. As a second sign check in the [old mod-19 clock](snaky_collatz_19_shortest_carry_switch_20261208.md), \(1000^3=-1\bmod19\) and \(D^{e-1}=3\bmod6\) for \(e\ge2\), so each full aligned block lap returns on the denominator but negates the external mod-19 character. (The congruence \(1000^3=-1\) here is solely modulo 19.)

### Windows distinguish states even when one-block histograms are flat

At a cut of phase \(c\), remainders are \(R=c+D j\), \(0\le j<N_e\). A window of \(\ell\) consecutive blocks reads
\[
 \left\lfloor\frac{B^\ell(j+c/D)}{N_e}\right\rfloor.
\]
For any possible word, its count is the difference of the two ceilings at consecutive integer window values, hence is either \(\lfloor N_e/B^\ell\rfloor\) or \(\lceil N_e/B^\ell\rceil\). This applies to windows that wrap around the period. More precisely, the shortest window that identifies the exact remainder state is the least \(\ell\ge0\) with \(B^\ell\ge N_e\). At that scale consecutive possible \(j\)'s have reports at least one apart; below it pigeonhole forces collisions. This is a finite “address across scales” theorem. It is not an independence theorem or a Collatz height bound.

## 3. Cubing digits forgets the carry unless the complement is marked

Let \(C(v)\) sum the cubes of the ordinary decimal digits of the length-\(k\) block \(v\), including initial zeros. The generating polynomial for a box of blocks is \(P(z)^k\), \(P(z)=\sum_{d=0}^9 z^{d^3}\). In one cycle the exact cubic-observable polynomial is
\[
 \sum_v h_e(v) z^{C(v)}
  = H_eP(z)^k+
 \begin{cases}
   z,&e\text{ odd},\\
   -z^{729(k-1)+512},&e\text{ even},
 \end{cases}
\]
where \(H_e\) is the baseline in the table and \(c=10^s\), \(0\le s<k\). The formula is identical across all decimal offsets. It holds for every statistic on the cube sum, including exact cube basin and absorption time. It does not identify the basin of the *sum* with the histogram of the separate blocks. For residues mod 9 the same formula holds in \(\mathbb Z[z,z^{-1}]/(z^9-1)\) with \(P(z)=4+3z+3z^{-1}\). This is an exact finite refinement of the archive's [ternary digit-mixing result](all_base_digit_powers_modular_mixing_and_basins_20261208.md).

**The missing local datum.** Knowing \(C(q)\) does not determine the conditional law of the next lifted cube report. For example,
\[
  C(078)=C(159)=855,\qquad C(921)=738,\quad C(840)=576.
\]
Both 078 and 159 occur at the square level. Above the first the full box loses one report of 738; above the second it loses one of 576. Thus the pair \(\big(C(q),C(D-q)\big)\) is the coarsest refinement of the cube report that makes the next conditional cube law determinate. It is also sufficient to predict the law of the **next paired report**, and hence all its future distributions under uniform lifting: the deleted pair is just the existing pair in reversed order. Using raw digits \(d_i\), the extra datum is tied to lower moments by
\[
 C(D-q)=729k-243\sum_i d_i+27\sum_i d_i^2-C(q).
\]
The archive's \(225\) versus \(414\) test has equal digit sum \(9\) and equal squared sum \(33\), but complements of cube sum \(750\) and \(762\). Keeping only the first two moments fails here too. This is an exact counterpart to the earlier tournament distinction between a census and the marked overlap that determines the next operation.

## 4. Three different ways to cube the digits in the 998001 trick

1. **Cube the denominator's digits.** \(998001=998\,|\,001\), so \(C(998001)=1970+1=1971\). Its orbit is
\[
 998001\to1971\to1074\to408\to576\to684\to792\to1080\to513\to153 .
\]
The deleted block 998 itself instead goes \(998\to1970\to1073\to371\). The one carried unit changes the exact basin by moving to the zero mod-3 lane; the whole-number invariant is \(C(v)=v\bmod3\). The cubic denominator starts \(997002999\to3996\) and reaches 153 in 13 steps. Its deleted/extra block statement concerns its **reciprocal**, not this denominator orbit.

2. **Cube each block separately across the period.** On the complete three-digit box (including 000) the basin counts, keyed by the least point of the cycle, are:

| basin | 0 | 1 | 55 | 136 | 153 | 160 | 370 | 371 | 407 | 919 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| complete box | 1 | 9 | 66 | 9 | 333 | 51 | 174 | 303 | 30 | 24 |

The square period subtracts one from basin 371; the cube period multiplies the entire row by 998 and adds one to basin 1. This does not assume anything about asymptotic frequencies of the nine positive basins for arbitrary very long words.

3. **Concatenate the whole repetend, then cube its digits.** Summing the reports gives \(H_e k10^{k-1}2025\) plus the signed one-block correction since \(\sum_{d=0}^9d^3=2025\). In particular this aggregate is always \(1\bmod9\), although input mod 9 is not a universal quotient of the digit cube map. For the square it is \(605530\), which flows into the \((55,250,133)\) cycle. For the cube it is \(606285001\), which flows to 370. So **the denominator, a typical single block, and the entire repetend are three genuinely different starting points**.

## 5. A hidden 3–4–5 identity in the first collision of the paired report

The next question is what the pair \((C(q),C(D-q))\) forgets. Exhaust sorted decimal digit multisets: the pair distinguishes all \(10,55,220\) multisets of sizes \(1,2,3\), respectively. At size four there are \(715\) multisets and \(712\) distinct paired reports, with exactly these three collisions:
\[
 0347\sim1166,\qquad1458\sim2277,\qquad2569\sim3388.
\]
They are translations of one solution, and are not just rearrangements. The moments in degrees one, two, and three coincide, but degree four differs by \(144\).

The first collision consists of two configurations symmetric about \(7/2\). After centering and multiplying by two their signed coordinates are
\[
 (-7,-1,1,7)\quad\hbox{and}\quad(-5,-5,5,5).
\]
Odd centered moments vanish on both sides, and equality of the second moments is exactly \(1^2+7^2=2\cdot 5^2\), the rotated \(3^2+4^2=5^2\) via \(1=4-3,7=4+3\). More generally a primitive Pythagorean triple \((a,b,c)\) gives centered coordinates \(\{\pm(a+b),\pm(a-b)\}\) and \(\{\pm c,\pm c\}\); translation and division by two produce integer digit configurations whenever they fit the alphabet. Their first three power sums agree, since \((a+b)^2+(a-b)^2=2c^2\). This is a concrete point where the old Pythagorean “two changes cancel” mechanism survives digit cubing and its complement simultaneously. All three decimal translations above fit; no other size-four paired collisions occur in the finite check below.

For the finite check enumerate \(0\le a_1\le\cdots\le a_k\le9\); use the pair \((\sum a_i^3,\sum(9-a_i)^3)\) as dictionary key. Taking \(k=1,2,3,4\) gives the counts just recorded.

### Replay and scope

For the histogram, iterate integer long division until the first remainder returns, keeping a \(B\)-entry frequency array. I checked all decimal cut phases at \((k,e)=(1,2),(1,3),(1,4),(2,2),(2,3),(3,2),(3,3)\), including all 998001 block positions for the cube at each of its three phases. The basin table is obtained by iterating \(C\) for the 1000 three-digit seeds until the first repeat. The classical positive cycle list and the [finite absorbing interval](digit_cube_ternary_gates_two_step_20261208/README.md) are independent of the period proof.

What survived this merge is not a number coincidence: it is the exact complement operator on a conditional distribution. The observable can be pushed down only after determining what the deleted value looks like under that observable.
