# A one-step change of the largest octahedral index

Let \(O(n)=(2n^3+n)/3\) for integers \(n\ge0\). For fixed \(e\ge0\), consider \(N=O(a)+e\). If \(e\) requires seven positive octahedral numbers, this gives an eight-term representation. Every seven-term representation must change the term \(O(a)\). For large \(a\), increasing the largest index is impossible because \(N<O(a+1)\). Decreasing it just once leaves
\[
 H_e(a)=N-O(a-1)=2a(a-1)+1+e.
\]
This turns an eight-to-seven move at prescribed starting indices into a question about **six** positive terms at a quadratic target.

## Exact order of coverage for three pairs with a common prime scale

**PROVED.** Fix integers \(e\ge0\) and \(K\ge2\). Count the integers \(X\le a<2X\) for which \(H_e(a)\) is a sum of six positive octahedral numbers that can be grouped into three pairs of indices, each pair having sum in \(\{p,2p,\ldots,Kp\}\) for one common prime \(p\). As \(X\to\infty\), their count is
\[
                         \Theta_{e,K}(X/\log X).
\]
The lower bound uses only \(p,2p\). All six replacement indices are \(O(a^{2/3})\), hence smaller than \(a-1\) eventually. In particular, the construction gives infinitely many eight-to-seven moves of the smallest possible decrease for *each* of the twelve known residuals that strictly require seven terms. The upper bound gives a limitation intrinsic to a shared prime scale.

**Why more charts of this kind cannot remove the logarithm.** By convexity, a pair of index sum \(s\) costs between two constant multiples of \(s^3\) for large \(s\). Thus \(p\asymp_K X^{2/3}\). If \(p>3\), \(O(x)+O(kp-x)\equiv0\pmod p\) because \(O\) is odd modulo \(p\). Consequently \(p\mid H_e(a)\), a quadratic congruence with at most two roots. There are \(O_K(X^{2/3}/\log X)\) candidate primes, each admitting \(O_K(X^{1/3})\) anchors. This proves the upper bound for unrestricted offsets in all the stated pairs.

**Build a matching family.** Put \(D=2e+1\) and choose primes \(p\equiv1\pmod{8D}\). Quadratic reciprocity gives \(\big(\frac{-D}{p}\big)=1\) since \(p\equiv1\pmod4\) and \(p\equiv1\pmod q\) for every prime divisor \(q\) of \(D\). The equation \(H_e(a)\equiv0\pmod p\) has two roots by
\[
                  2H_e(a)=(2a-1)^2+D.
\]
Write \(m=(p-1)/2\) and \(T_t=t(t+1)/2\). A pair with index sum \(p\) costs \(D_p+4pT_t\), where \(D_p=O(m)+O(m+1)=(p^3+5p)/6\) and the indices are \(m-t,m+1+t\). A pair with index sum \(2p\) costs \(2O(p)+4pt^2\) with indices \(p-t,p+t\).

Choose \(j\in\{0,1,2,3\}\) with \(j\equiv1-e\pmod4\) and use \(j\) pairs of the first kind and \(3-j\) of the second. Their baseline is \(B_j=jD_p+(3-j)2O(p)\). Since \(O(x)\equiv x\pmod4\), we have \(B_j\equiv(6-j)p\equiv1+e\equiv H_e(a)\pmod4\). The baseline is divisible by \(p\), so for either anchor root the quotient \(R=(H_e(a)-B_j)/(4p)\) is integral. Restrict the heights by
\[
             p^3/32\le H_e(a)-B_j\le p^3/16.                 \tag{1}
\]
The upper bound gives \(R\le p^2/64\). Every nonnegative offset solving the quadratic or triangular equation below fits strictly within its pair for sufficiently large \(p\).

| \(j\) | Residual \(e\bmod4\) | Required expression for \(R\) | Construction |
|---:|---:|---|---|
| 0 | 1 | three squares | Choose \(a\bmod16\) to give \(R\equiv1\bmod8\), then apply Gauss–Legendre. |
| 1 | 0 | one triangular number and two squares | Apply Gauss–Legendre to \(8R+1\). |
| 2 | 3 | two triangular numbers and one square | Apply Gauss–Legendre to \(4R+1\). |
| 3 | 2 | three triangular numbers | Apply Gauss's triangular-number theorem. |

For row 0, \(H_e(a)=1+e+4T_{a-1}\) and the triangular residues cover all classes modulo 8 as \(a\) ranges modulo 16. Thus we can arrange \(H_e(a)\equiv B_0+4p\pmod{32}\) independently of the chosen root modulo \(p\). For row 1, write \(8R+1=u^2+v^2+w^2\). Exactly one coordinate \(u\) is odd. The even \(v,w\) are congruent modulo 4 because their squares add to 0 modulo 8. Hence
\[
 R=T_{(|u|-1)/2}+((v+w)/4)^2+((v-w)/4)^2.
\]
For row 2 write \(4R+1=u^2+v^2+(2c)^2\) with \(u\) odd and \(v\) even. Put \(b=(u+v-1)/2\), \(b'=(u-v-1)/2\). Then \(R=T_b+T_{b'}+c^2\). Reflect any negative triangular index by \(b\mapsto-1-b\). These reductions also give constructive searches bounded in terms of the input.

**Count distinct anchors.** We have \(B_j=b_jp^3+O(p)\) with \(b_j=j/6+(3-j)4/3>0\). Condition (1) cuts out an interval of anchors with endpoints asymptotic to \(p^{3/2}\sqrt{(b_j+1/32)/2}\) and \(p^{3/2}\sqrt{(b_j+1/16)/2}\). Their ratio is less than 2. There is a fixed interval of scales \([cX^{2/3},c'X^{2/3}]\), \(c<c'\), such that for every prime in it this entire interval of anchors lies inside \([X,2X)\) with length \(\gg X\), for all sufficiently large \(X\). The prime number theorem in the fixed progression \(1\bmod 8D\) gives \(\gg_e X^{2/3}/\log X\) scales. For each, one root class modulo \(p\), together with the optional condition modulo 16, supplies \(\gg X/p\) anchors. A given anchor contributes to at most three scales for large \(X\), since the product of four such primes exceeds \(H_e(a)=O_e(X^2)\). This proves the lower bound after removing multiplicity.

## A numerical example and the remaining gap

The residual \(79=4\cdot19+3\cdot1\) requires seven terms. This follows by testing the only available denominations \(1,6,19,44\), as the replay does by shortest-sum recurrence.

At anchor \(a=209\) and prime \(p=37\) the two-triangular row has \(R=17\). The exact shorter representation is
\[
 O(209)+79=O(208)+O(18)+O(19)+O(17)+O(20)+O(33)+O(41).
\]
The replacement retains the target while changing the largest index by exactly one. The replay gives witnesses for each of \(17,35,55,61,73,79,80,200,206,213,225,309\), checking the six-term sums and the initial seven-term costs independently. Run `python3 05-knowledge/results/pollock_ferrers_local_moves_20261203/octa_check.py`.

The prior global eight-term result joins two singletons and three pairs. For seven terms the repository proves coverage through \(33{,}009{,}389{,}964{,}352{,}340{,}170{,}898{,}560{,}733{,}653{,}163{,}468\) and above \(\exp(6{,}667{,}520)\). Brady's published theorem gives seven above \(\exp(10^7)\). Prime averaging previously treated a freely varying singleton and generic targets. Prescribing the starting residual and the next largest index costs that singleton and leaves a quadratic divisor problem. Unrestricted seven-term coverage throughout the gap remains **OPEN**. [Global eight](../pollock_dual_solids_eight_bridge_20261203/README.md), [finite range and seven-term tail](../pollock_trillion_seed_small_form_20261203/README.md), [adaptive singleton](../pollock_adaptive_centers_20261203/README.md), [Brady](https://arxiv.org/abs/1509.04316).
