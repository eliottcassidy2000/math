# Parity is lossless at budget two, not at higher budgets

December 10, 2026. **Correction** to the [all-budget parity claim](https://app.slack.com/archives/C0CR5PHT4LR/p1796884840220099) and to the parity scope of the [multiclass Bayes note](collatz_parity_READOUT_bayes_gain_not_mutual_information_20261210.md). The budget-two results, including likelihood loss and its asymptotics, are unchanged. At **every** observable total budget \(3\le b<a\), parity strictly loses total variation relative to the full split, and no randomized binary compression of the split alone preserves it fully.

Use the one-lift swap and \(L=2\cdot3^{a-1}\). For two distinct surviving start classes the exact full-split TV numerator over \(\binom{2L}{b}\) was computed in the [mixed split table](collatz_lift_swap_exact_mixed_budget_tv_and_optimal_split_20261210.md). The loss in that same numerator when keeping just parity is
\[
 \boxed{\displaystyle
 \mathcal L_b =
 \begin{cases}
 0,& b=2,\\
 8(b-2),& b\ge3\ \text{odd},\\
 4(b-3),& b\ge4\ \text{even}.
 \end{cases}}
\]
For example at \(b=3\) the full numerator is 24, whereas parity gives 16. It is best among binary splits at that budget, but not lossless. For a uniform prior on \(m\) candidate starts the exact Bayes gain formula in the linked note still holds for either experiment, using its **own** TV; the higher-budget loss in optimal one-draw guessing is half the TV loss displayed here.

## Same-parity terms do cancel

Let \(z,w\) be the two marked weights, and \(A,B\) the two address letters. For any fixed chronological word with homogeneous coefficient \(c(z,w)\), its total over even red counts and its total over odd red counts sum to zero because \(c(1,1)=0\). Their difference is \(c(-1,1)\), so their joint absolute norm is \(|c(-1,1)|\). Distinct word addresses and distinct starting lifts have disjoint translated supports as in the mixed table. Thus this wordwise calculation computes the complete parity TV exactly.

For the word \(BA^2\), the coefficient is \(-(w-z)^2(w+z)\). In increasing red count its signs are \((-,+,+,-)\), not alternating. The coefficients at 0 and 2 cancel when pooled, as do those at 1 and 3. More generally \(B^{b-2}A^2\) has the same conflicting signs shifted in red count by \(b-3\), so the obstruction occurs at every \(b\ge3\).

The precise loss follows from the three word classes in the mixed table:
1. \(B^iA^k\), with \(i,k\ge1\), has coefficient up to sign \(z^{i-1}(w-z)(w^k-z^k)\). Its absolute value at \((-1,1)\) is 4 for \(k\) odd and zero for \(k\) even. The total is \(4\lfloor b/2\rfloor\).
2. \(AB^jA^k\), with \(j\ge1,k\ge0,j+k=b-1\), has coefficient up to sign \((w-z)[z^j(w^k-z^k)+(w-z)w^{j+k-1}]\). Its absolute value at \((-1,1)\) is \(2[(-1)^j(1-(-1)^k)+2]\), a nonnegative quantity. The sum is \(6b-8\) for \(b\) even and \(2b-2\) for \(b\) odd.
3. The two-\(B\)-run words have coefficients which are a monomial times \((w-z)^3\), up to sign. Evaluating absolute value at \((-1,1)\) retains all eight units of absolute coefficient sum; there is no parity loss in this class.

For \(b\ge3\) the full combined norm of classes 1 and 2 is \(12b-20\). Their parity norm is \(8b-8\) at even \(b\), or \(4b-4\) at odd \(b\); the other class is unchanged. This proves the formula.

## Why no other binary compression can restore it

For each adjacent pair of splits there is some two-\(B\)-run word with opposite signs at those splits, by the consecutive four-exponent supports of \(B^iAB^j\). At budget two use \(BA\) instead. If any two such splits can emit the same compressed symbol with positive probability, that symbol loses absolute norm at the shared word. Thus any lossless binary compression, even a randomized one, must have adjacent splits on disjoint symbol supports. With two symbols this forces deterministic parity up to relabeling. Since parity loses for \(b\ge3\), no binary compression of the split alone is lossless there.

At \(b=3\) the five nonzero word rows, with columns \(r=0,1,2,3\), are
~~~text
ABA   1 -1 -1  1
ABB   1 -2  1  0
BAA  -1  1  1 -1
BAB  -1  3 -3  1
BBA   0 -1  2 -1
~~~
Checking the seven nontrivial bipartitions up to complement gives maximal binary numerator 16 (attained by parity or by isolating split 1 or 2). Randomization cannot improve this maximum: the grouped \(\ell^1\) objective is convex in the encoding probabilities, so a maximum occurs at a deterministic encoding. The gap is therefore not just a poor binary partition in this first higher budget.

## The needed bit is the sign at the observed address, not a fixed parity

There is a lossless binary read for every budget **if the encoder sees the endpoint**. Reduce the observed endpoint modulo \(3^b\) (undoing its known final unit scale if necessary). It specifies the unique defect word \(u\), or says no word has a defect there. At a defect class send the sign of \(c_u(r)\), the coefficient for that word at the observed split, assigning zero arbitrarily; otherwise no split report is needed. At each endpoint, the difference between rows at any two starts is the same vector \(c_u(r)\) up to a common sign, or is identically zero. The local sign bit therefore preserves the entire total variation simultaneously for all start pairs. It also preserves the uniform-prior one-draw Bayes gain. This fixes the endpoint-dependent reveal prescription in the [sparse report observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796885043484439): its count of reportable address classes is unchanged, but the reported bit is the local sign, not global parity above budget two. As in the budget-two likelihood example, preserving TV need not preserve the full posterior.
