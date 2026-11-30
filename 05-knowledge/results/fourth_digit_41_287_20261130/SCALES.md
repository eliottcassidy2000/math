# Choosing the spacer response when the target is prime

**PROVED.** The original response with odd part 17 has a blind spot at the fourth digit:
\[
                    51+34\cdot2^K=17(3+2^{K+1}).
\]
Both this number and its sevenfold have tournament witnesses, but the lower number is composite for every \(K\ge0\). For \(K\ge5\), among the sixteen offsets \(25,27,\ldots,55\) it is the sole offset in the residue class \(19\bmod32\). The same terminal construction can use a different spacer response. In particular, taking \(51+11\cdot2^{33}\) gives the prime \(94{,}489{,}280{,}563\); its sevenfold is \(661{,}424{,}963{,}941\). Their witnesses have 35 and 37 vertices.

For **each** \(D\in\{1,9,11,13\}\), each odd \(25\le a\le55\), and \(m=1,7\), the new witnesses have ordinary height \(m(a+D2^K)\) at all the widths indicated below. Each row of the table gives a complete four-digit family on which the *same two terminal arcs* are preserved. Realizing different values of \(D\) allows a different core.

| Odd part \(D\) | Common lower response \(D2^s\) | Core vertices sufficient | Width condition |
|---:|---:|---:|---|
|1|4096|13|\(K\ge13\)|
|9|1152|12|\(K\ge8\)|
|11|1408|11|\(K\ge8\)|
|13|832|10|\(K\ge7\)|

The upper response is seven times the lower one. In the [128 raw witnesses](four_scales.txt), the columns give \(D,a,m,n,s'\), the two marks, and the orientations of the pairs in lexicographic order on labels \(0,\ldots,n-1\). A 1 lets the smaller label win. For each word the verifier counts Hamilton paths with one and two spacers. The two values determine the intercept \(ma\) and slope \(mD2^{s'}\) by the [two-mark formula](../h25_children_f1_hecke_20261130/CHILDREN.md). Inside the core, appending \(s-s'\) unmarked sinks doubles the response once per sink while keeping the intercept. Prepending unmarked sources then equalizes the core size. Relabel the two marks as \(0\to1\) and use \(K-s\) external spacers. The verifier also proves by trial division one prime above the previous consecutive prefix in each of the sixteen odd classes modulo 32. Each prime has its specified sevenfold on the same choice of \(D,a,K\). Run `python3 -B scales.py`. [Checker and prime coordinates](scales.py)

## Why at least four choices of odd part enter a global strategy

**PROVED for positive intercept, exactly two backwards arcs and at least one external spacer.** Write a lower height as \(h=b+2^jR=b+q\), \(j\ge1\), \(b>0\). If the core has height \(H\), the two rooted responses each count at least its \(H\) spanning paths. The correction to the intercept is at least 2: one orientation of the comparison between the two marks is itself an even-vertex path and its complement has at least one spanning path. Thus \(R\ge2H\ge2b+4\) and
\[
                  q < h \le \tfrac54q-2.
\]
For a fixed odd part \(D\) of \(R\), every \(q\) lies in \(D2^{\mathbb Z}\). On the circle of fractional parts of \(\log_2 h\), the available intervals have total length at most \(\log_2(5/4)\) per odd part. Three odd parts cover length at most \(3\log_2(5/4)<1\). Their union of closed intervals misses an open arc, giving exponentially dilated real intervals of positive relative width without any such witnesses. The prime number theorem places primes in those intervals at all sufficiently large dilations. Therefore **even with unbounded core sizes**, any three fixed odd parts fail to supply every prime in this positive-intercept model. Taking ordinal products does not repair a missing prime, since an integer prime in such a product already has to be a factor height. Exceptions outside this representation remain possible.

Four suffice for the *interval condition*. On one dyadic period the successive scale points for \(D=1,9,11,13\) are proportional to \(8,9,11,13,16\). Each ratio of successive terms is strictly less than \(5/4\). The open intervals \((q,5q/4)\) therefore cover all positive reals across periods. The strict overlaps and periodicity give a uniform relative margin, so the subtractive 2 also fits at sufficiently large heights. The finite table realizes all four choices through the fourth digit. An all-prime result would require a tournament with **the exact intercept \(p-q\)** at a shift permitting \(q=2^jR\), and a companion for \(7p\). Interval coverage does not produce those cores. This argument allows negative intercepts or a different number of marks to be studied separately.

## Quantitative limit of fixed core size

If all cores have order at most \(n\), then \(H(C)\le n!\), each rooted response counts at most \(n!\) words, and the subtracted forbidden words are a subset of the at most \(2n!\) words counted in \(R\). Hence \(-2n!\le b\le n!\), \(1\le R\le2n!\), even allowing negative intercepts. With arbitrary slopes the resulting profiles produce at most
\[
 O\!\left((n!)^2\log(2+X+2n!)\right)
\]
heights up to \(X\), since each profile has at most \(\log_2(X+2n!)+1\) possible spacer lengths. For a fixed finite list of odd parts, all powers of two in \(R\) can be absorbed into the exponent. This improves the bound to \(O_D(n!\log(2+X+2n!))\). If such a finite list represented all primes up to \(X\), the largest core order needed would be at least \((1-o(1))\log X/\log\log X\), by the prime number theorem and Stirling's formula. The bound with arbitrary slopes gives the same statement with leading constant \(1/2\).

## What an all-depth construction would imply

In the arithmetic tree a digit sends \(d\) to \(2d\) or \(2d+1\), \(d=(h-25)/2\). The previously reached height \(25+34\cdot2^k\) has address \(17\cdot2^k\). All descendants of the first fifteen-vertex root in this family, \(k=9\), start with the binary expansion of \(17\cdot2^9\). Even all-depth branching from that one root would leave other initial digit strings to construct.

A precise compactness criterion works from a **fixed** pair at 25 and 175. Fix a finite move budget per generation, which may depend on the generation; name new vertices in insertion order and normalize labels after deletions. Consider the full two-child histories that realize both required lower heights and their exact sevenfolds with whatever mark-preservation rule is imposed. Any finite labelled tournament admits only finitely many moves of bounded length. Thus any finite history has finitely many one-generation extensions. If such full histories exist at *every* finite depth from the same root under those budgets, König's infinity lemma gives a single infinite coherent history. Every positive binary address is then reached, settling the remaining Chan–Pak spectrum starting at 25 and combining with the smaller known cases. The lemma follows by choosing, at each level, a child history with extensions to arbitrarily large depths. Starting each finite test at an unconstrained new root or allowing unbounded branching destroys this implication in general. This is the compactness aspect shared with finite coloring tests in Hadwiger–Nelson. [Fourth-cube geometry and contact constraints](COLORS.md) · [Chan–Pak, §6.5](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf)
