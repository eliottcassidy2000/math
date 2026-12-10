# The one-apex path count has a joint dyadic-residue and magnitude law

December 10, 2026. Combine the [linear dyadic local law](tournament_one_apex_linear_dyadic_local_law_block_orthogonality_20261210.md) with the two bit-reversed mantissas in the one-apex construction. This does not improve the unrestricted \(X^{1/3}\) gap bound; it answers a different question: retain a prescribed growing residue and still put the count into a sublinear magnitude interval, with a uniform asymptotic number of witnesses.

Use a \(k\)-vertex transitive spine and guarded flags \(b_1=1,b_k=0\) for the apex arrows, with independent fair interior flags. Let \(H\) be the Hamiltonian path count. Fix \(c<1/6\), \(0<d<1/2-3c\), and a closed compact interval \(J\subset(1/4,1)\). For each \(s\le ck\), each odd \(a\bmod 2^s\), and each interval \(I\subset J\) with \(|I|\gg 2^{-\lfloor dk\rfloor}\),
\[
\frac{\#\{b: H(b)\equiv a\ (2^s),\ H(b)/2^k\in I\}}{2^{k-2}}
 =
 2^{1-s}\left(\int_I f(t)dt+
   O\big(2^{-\lfloor dk\rfloor}+e^{-\delta k}|I|\big)\right)
\]
for some \(\delta>0\) depending on \(c,d\). These counts are of flag words, not of tournament isomorphism classes. The density is explicit:
\[
 f(t)=
 \begin{cases}
 4\log(4t), &1/4\le t\le1/2,\\
 4\log(1/t), &1/2\le t\le1,\\
 0,&\text{otherwise}.
 \end{cases}
\]
In particular, for any \(c<1/6\) and \(\epsilon>0\) with \(1/2+3c+\epsilon<1\), for every sufficiently large real \(X\) there is a strong one-apex tournament on \(O(\log X)\) vertices with
\[
H\equiv a\bmod 2^s,\quad
|H-X|=O_{c,\epsilon}(X^{1/2+3c+\epsilon})
\quad
\text{for each odd }a,\ s\le c\log_2 X.
\]
The same proof can target a one-sided magnitude interval, and works even after fixing prefixes and suffixes whose magnitudes are already in that interval.

## Two ends read the size, the middle reads the dyadic residue

Define the two mantissas
\[
U=\sum_{i=1}^k b_i2^{-i},\qquad
V=\sum_{j=1}^k(1-b_j)2^{j-k-1}.
\]
Both lie in \([1/2,1]\). In the exact path count a predecessor \(j\) at the apex and successor \(i<j\) contribute \(b_i(1-b_j)2^{j-i-1}\), from the independent assignments of intermediate vertices to the two increasing runs. The remaining possibilities are just the adjacent ascending joins and the endpoint insertions, at most \(O(k)\). In \(2^kUV\), the terms with \(j<i\) sum to \(O(k)\) by the geometric series for each \(i\), while \(i=j\) vanishes. Thus \(H/2^k=UV+O(k2^{-k})\), uniformly over the flags.

Pin the first and last \(m=\lfloor dk\rfloor\) bits. Their respective mantissa truncations \(U_m,V_m\) are independent dyadic grids in \([1/2,1)\) when the boundary words are uniform. For **every** completion of a fixed boundary word,
\[
|H/2^k-U_mV_m|=O(2^{-m}).
\]
The residue distribution on the free \(\ell=k-2m\) bits is uniform with relative error \(O(e^{-\delta k})\), uniformly over the pinned bits and the target residue: pack the alternating \(t\)-bit blocks of the local-law proof in this middle interval at each conductor \(2^t\). The proof only uses the mixed terms between free blocks, and the pinned bits enter only as one-block functions. The relevant inequality is \(c/(1-2d)<1/6\), exactly the chosen condition.

Now bound the event \(H/2^k\in I\) above and below using the boundary products lying within the \(O(2^{-m})\)-enlargement or contraction of \(I\). On either family of boundary words apply the uniform relative local law; no bound that deteriorates on conditioning by \(I\) is needed. Couple each dyadic grid to an independent uniform variable on \([1/2,1]\) by flooring to its grid. The product moves by \(O(2^{-m})\), and the continuous product density, computed by \(4\int_{[1/2,1]\cap[t,2t]}du/u\), is the displayed bounded \(f\). This yields the count with its absolute grid error and relative Fourier error. For the existence corollary, choose a dyadic scale with \(X/2^k\in[3/8,3/4]\) (so \(k>\log_2 X\)); take \(d\) just below \(1/2-3c\), and a window longer than the grid error by a fixed power of \(X\). Its main term is positive uniformly. The guarded boundary gives a spanning directed cycle in every resulting tournament.


### Stronger tradeoff via the full block path

Use [Euler's stronger end-to-end contraction](https://app.slack.com/archives/C0CR5PHT4LR/p1796870425740729) instead of alternating blocks. At conductor \(2^t\), put \(b=\lfloor(\ell+1)/(t+1)\rfloor\) full blocks in the free middle strip, with one pinned separator between neighbors. Each neighboring normalized Fourier transfer has operator norm \(2^{-t/2}\), even after inserting arbitrary one-block phase factors, and nonneighbors do not interact. Thus \(|\widehat{\mu}|\le2^{-(b-1)t/2}\) on that conductor. For \(s\le c'\ell\), any \(c'<1/4\), the relative error sum tends to zero exponentially: \(b\ge4\) for all large-\(\ell\) high conductors, and at the low conductors the floor bound on \(b\) saves a fixed multiple of \(\ell\) in the exponent. Precisely for \(t\ge\ell/12\) save \((b-3)t/2\ge\ell/24\), while for \(1\le t<\ell/12\) use \((b-3)t/2\ge(\ell+1)/4-2t\ge\ell/12\).

Consequently **every assertion above holds with \(c<1/4\) and \(d<1/2-2c\)**. In absolute magnitude the stronger guaranteed gap in each odd residue class modulo \(2^s\) is \(O(X^{1/2+2c+\epsilon})\) for \(s\le c\log_2 X\), with the displayed product-density count at the corresponding scale. This improvement uses all the seams in the free middle without spending any of the two end prefixes that set the real magnitude.
