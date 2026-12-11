# Five frozen-terminal stages for dyadic inverse-totient retention

December 11, 2026. Write \(A(m)=|\varphi^{-1}(m)|\), and let \(j\) be the length of the initially absent prefix of \(5,17,257,65537\) in the odd integer \(D\). Then
\[
 A(2^{k+h}D)\ge \left\lceil c_j A(2^kD)\right\rceil,\qquad
 (c_0,c_1,c_2,c_3,c_4)=(2/3,4/5,8/9,16/17,32/33)
\]
for every \(k,h\ge0\) and **every \(D\) with \(v_3(D)\le5\)**, with no restriction on its other prime support or valuations. In particular this covers every squarefree odd part. Together with [Hadamard's 24 certified banks](hadamard_carmichael_effective_omissions_five_support_20261211.md) and the added bank below, the set of odd parts not decided by these certificates has relative density **less than \(7\cdot10^{-11}\)**. This is not a claim about the density of failures or a proof of Carmichael's conjecture.

## When a terminal is not simple, spend its predecessor and change charts

In a chart, absorbers can occur to arbitrary power, terminal primes may occur at most simply, and the four higher Fermats are split into free simple switches or fixed higher powers. In the increasing order used here the charts are:

| Stage | Absorbers | Simple terminals |
|:--|:--|:--|
| 0 | \(3\) | none |
| 1 | \(3\) | \(7\) |
| 2 | \(3\) | \(13,19,37\) |
| 3 | \(3,7,13\) | \(43,73,6553\) |
| 4 | \(3,7,43,1033,13,19\) | \(79,6199,4903,457\) |
| 5 | \(3,7,43,1033,13,19\) | \(157,24793,127\) |

The exact checker uses saturated absorber residuals and computes each full grade count \(a_g+\sum_{i\le g}a_i\). Stages 1–5 pass the five retention ratios for all residuals and free Fermat masks, under the simple-terminal convention. In stage 0, used only when \(3\nmid D\), the prime 3 is a free simple switch of grade 1. Together with the \(j\) free higher Fermat switches of grades \(2,4,\ldots,2^j\), it gives exactly one odd root in each of \(L=2^{j+1}\) consecutive grades within a fixed remaining base. The full count increases to \(L+1\) and then remains \(L\), yielding \(c_j=L/(L+1)\).

Fix the odd part \(D\) and choose stage \(s=v_3(D)\). Partition all inverse roots, simultaneously across dyadic grades, by which stage-\(s\) terminals occur to exponent at least two and by their exact exponents. In the all-simple piece, the stage-\(s\) audit applies. In any other piece freeze every high terminal power \(p^e\); remove its totient contribution by dividing the odd part by \(p^{e-1}(p-1)_{\mathrm{odd}}\) and shifting the dyadic grade down by \(v_2(p-1)\). Each such removal spends at least one occurrence of 3. The residual odd part \(D'\) has smaller \(v_3\), and none of the newly frozen primes occurs as a variable in any lower chart. Indeed every stage's terminal set avoids *all* lower absorber and terminal sets, and none is a Fermat switch. Thus the same argument applies inductively with the frozen primes excluded from residual roots and held fixed in the external base. The original prefix Fermats stay free because \(D'\mid D\); any extra free prefix can only improve the ratio. This is a disjoint partition of actual inverse roots, with the same pieces at \(k\) and \(k+h\); a negative shifted starting grade has zero starting count. Sum the inequalities first and then apply the ceiling.

## Exact residual, not just a support cutoff

For an ordinary use of a bank, a terminal \(p\) blocks it only if \(p(p-1)_{\mathrm{odd}}\mid D\), by Hadamard's predecessor test. Start the divisibility antichain at \(3^6\), because the ladder covers all smaller valuations. Then incorporate all 25 ordinary banks using [Euler's valuation-aware rule](https://app.slack.com/archives/C0CR5PHT4LR/p1796956239013379): form the lcm with the charge of each terminal in turn and remove redundant multiples. The resulting 31 divisibility generators have 235 nonzero lcm-merged inclusion–exclusion terms. Their exact relative density among odd integers is
\[
\frac{125410984131451239568347145108265770148853200307791977}
{1796384066742045242521041852033950437517841319790342908704757701}
=6.981301295936056\ldots\cdot10^{-11}.
\]
The [standalone exact replay](../../04-computation/experiments/kaczynski_dyadic_totient_frozen_terminal_ladder_20261211.js) audits the banks, fastens the frozen-prime exclusions and derives the density by integer arithmetic.

Three archive draws: the [Fano eight-ray Hecke cone](https://github.com/eliottcassidy2000/math/commit/ac0f684f7a99bf5aed0939ca8b0724e0c33b61af) suggested maintaining a small repertoire of valid charts instead of requiring one chart to certify every branch; the [marked Seifert reconstruction packet](https://github.com/eliottcassidy2000/math/commit/500d098808ff0998b941c122b33b4ca781e3e5be) suggested retaining fixed prime powers as actual marks rather than passing to the supports; the [Leech cusp next-shell failure](https://github.com/eliottcassidy2000/math/commit/3213e32330252f94b2065f2f660569a7b1451279) suggested proving the finite depth from a spent valuation budget, not extrapolating the first stage.

## Combine with promoted charts: fewer than \(1.68\cdot10^{-14}\)

[Euler's promoted charts](https://app.slack.com/archives/C0CR5PHT4LR/p1796956391564539) eliminate the simplicity restriction by making every terminal an absorber. This is complementary to freezing high terminals: promotion tests the full local profile at once, whereas freezing uses a different lower chart on each active branch. Intersect the ladder and 25 ordinary chart certificates with the failure cones of **27 promoted profiles** (the 24 prior banks, stage 3, and the two small stage 1 and stage 2 profiles with sole absorber 3). This leaves 23 minimal odd divisibility generators and 97 nonzero lcm-merged inclusion–exclusion terms. The exact density left undecided by this combined certificate is
\[
\frac{305336216463854072214716012736851488864528829666935018381}
{18221542367264570321059296954388275969643825232911979732683783414672869}
=1.6756880965927327\ldots\cdot10^{-14}.
\]

For a fast independent replay, fix a subset \(S\) of the selected primes, and let \(d_i(S)\) be its total debit in absorber coordinate \(i\). Its odd-grade contribution is the indicator of a single box: the residual coordinate equals \(d_i(S)\) if \(i\notin S\), or ranges from \(d_i(S)\) to the saturation cap if \(i\in S\). Record the signed corners of this box in a grade-specific multidimensional difference array and take cumulative sums in each coordinate. Each entry is then the exact grade count, including all allowed exponents, without rescanning all subsets at every residual. A failing saturated residual gives a divisibility generator for the chart's uncertified set, since an external base can only spend odd valuations. The [prefix-box replay](../../04-computation/experiments/kaczynski_dyadic_totient_promoted_prefix_boxes_20261211.js) reproduces Euler's five bad divisors for his displayed chart, intersects all upward-closed failure sets by lcm, and verifies the exact combined bound. It counts what remains unproved by these tests, not actual inverse-totient retention failures.

## Sharpening: a sixth stage

The cutoff improves to **\(v_3(D)\le6\)**. Start with absorber 3 and terminal 13 instead. With residual 3-valuation one, the basic odd-grade polynomial is \(z+z^2+z^3\): either use \(3^2\), or choose 13 with optional simple 3. Residual zero uses the free simple 3 as usual. Convolving the valuation-one polynomial by the free Fermat prefix and checking its grades gives all five ratios; the [six-stage replay](../../04-computation/experiments/kaczynski_dyadic_totient_frozen_ladder_six_20261211.js) checks them directly. The terminal 13 can be frozen in the high piece, reducing to stage 0. For stage 2 use the original \(\{7\}\) bank, which avoids 13. Stage 3 remains \(\{43,73,6553\}\). Insert the new stage 4 with absorbers \(\{3,7,43,13\}\) and terminals \(\{1033,19,1093\}\), with \(1033-1=8\cdot3\cdot43\) and \(1093-1=4\cdot3\cdot7\cdot13\). It passes the full exact grade audit and avoids all earlier variables in its terminal set. Finally use the former stages 4 and 5 as stages 5 and 6. This reordering, not a larger local cap, leaves enough disjoint terminal choices for the extra stage.

Starting at \(3^7\) and combining the 26 ordinary and 29 promoted charts now leaves 24 minimal divisibility generators and 101 lcm-merged terms, with exact relative density \(1.3298962038312884\ldots\cdot10^{-14}<1.33\cdot10^{-14}\) among odd parts. The calculation concerns only the set left uncertified.
