# The middle Ferrers digit carries quadratic reciprocity

**PROVED:** a central-embedding rule for the dyadic Hilbert symbol; a two-channel aliquot reader with an asymptotic constant, and an exact function-field counterpart; a reversible guarded Fibonacci model. **FINITE-EXACT:** a 27-state ternary chart that hits all ten actual merged tournament nodes and retains the sign with a sharply bounded conditional sidecar. This is a coefficient-level transfer test, not an absolute shtuka or a transfer of the conjecture list.

Inherit the [ordinary reciprocity switch](chanpak_reciprocity_pentagon_gate_20261205/README.md), the [curried golden Euler factors](curried_golden_euler_and_zeckendorf_20261209/README.md), [64/20/10 marked schedule](aliquot_20_metagraph_10_radix9_64_first_return_20261209.md), [different twenty-state reports](radix9_64_two_twenty_reports_aliquot_metagraph_20261209.md), [998001 carry chart](decimal_998001_radix9_gray_tournament_clock_20261209.md), [220/820 double-null filter](aliquot_220_820_double_null_log_zeta_20261209.md), and the [two-orientation sign repair at 65](fermat_65_petersen_sign_envelope_ferrers_20261209.md). The common idea is to label a direction or a multiplicity at the place where the projection would forget it. The orientations at 65 are square-root choices at split primes. Here the middle digit can change sign precisely at a nonsplit odd prime for \(\mathbb Q(i)\); these are not the same operation.

## 1. The center is shared valuation, not a zero Jacobi symbol

Take \(A,B>0\) with \(AB=M^2\); write \(a_p=v_p(A)\), \(m_p=v_p(M)\). For \(m_p=1\), the three digit values \(0,1,2\) assign \(p^2\) entirely to the right, \(p\) to both, or \(p^2\) entirely to the left. The old Jacobi-symbol product is useless at a shared prime: both symbols vanish. Retain the Hilbert symbol instead. In each completion,
\[
 (A,B)_v=(A,A)_v=(A,-1)_v.
\]
The first equality uses the common square class; the second follows because \(-A\) is a norm from the quadratic algebra of \(A\), and from bilinearity. At an odd \(p\), the last symbol is \(({-1}/p)^{a_p}\) by the local norm formula; at the real place it is \(+1\). The Hilbert product formula gives
\[
\boxed{\, (A,B)_2=\chi(A)=\prod_{p\equiv3\ (4)}(-1)^{a_p},\quad
 \chi(A)=\chi_4(\operatorname{oddpart}A)\, .}
\]
This also handles even \(A\); the prime 2 itself carries no sign in this square-product sector. For odd coprime inputs the broader dyadic formula is the ordinary quadratic-reciprocity switch. On square products it sees exactly *odd shared depth* at primes \(3\bmod4\). In fact \(\min(a_p,2m_p-a_p)\) has the same parity as \(a_p\).

An outer insertion at a new prime sends \((A,B)\) to \((p^2A,B)\) or \((A,p^2B)\) and preserves the sign. The central insertion sends it to \((pA,pB)\), keeps the rational ratio \(A/B\) (and its reduced height) literally unchanged, raises the common valuation at \(p\) by one, and multiplies the sign by \(\chi(p)\). The same central operation works at a previously present prime, repeatedly. Two central insertions return the sign but not the integral multiplicity. This is an exact self-embedding of the old box as a face of a larger allocation box. It is also an example of why a comparison object must remember the integral lift *before* reducing or normalizing.

The supplied Fibonacci code \(00,01,10\), with zero separators, is reversible as written. For graph moves the order \(01,00,10\) is preferable: now the arithmetic middle is literally the middle vertex of the induced path in a two-bit square. The digit involution \(a\mapsto2-a\) becomes swap of the two bits, not bitwise complement. Insert a low-place central block separated by its zero guard: old Fibonacci weights move up three positions, so their width and companion width transform by \(Q^3\), where \(Q=\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)\). The patched central block itself adds no weight. The prime type must still be marked: two identical zero blocks at different primes can have opposite local signs. This code encodes a valuation row, not the integer value \(A\) as its ordinary Zeckendorf expansion.

This also lifts the golden Euler chart. At a split rational prime of \(\mathbb Q(\sqrt5)\) write \(w\) for the Fourier phase of the chosen prime ideal. The unramified conjugate phase is \(w^{-1}\). In the ideal-norm square sector, the local bivariate factor is
\[
 \sum_{m\ge0}z^m\sum_{a=0}^{2m}\chi(p)^a w^{2a-2m}
 =\frac{1+\chi(p)z}{(1-w^2z)(1-w^{-2}z)}
 =\frac{1}{1-\chi(p)z}
     \left(1+\sum_{e\ge1}z^e(w^{2e}+w^{-2e})\right).
\]
The second form is common depth \(m-e\) times the two primitive choices. The rational ideal \((p)\) leaves the inherited normalized archimedean phase unchanged, yet contributes \(\chi(p)\). Both 11 and 41 split in this field, but their new local factors have opposite central signs. No ordering of the absolute phases repairs that loss on its own.

## 2. From 998001 to a signed aliquot law

The decimal identity \((10^k-1)^2=(10^k-2)10^k+1\) and the address of its shared split are separate layers. For \(k\ge2\), the shared split has sign \(-1\), since \(10^k-1\equiv3\bmod4\). This is not the explanation for the missing decimal block in the reciprocal, which uses the carry calculation. At \(k=3\), \(998001=999^2=3^6\,37^2\). Its full box is **7 by 3**, not the ternary cube. Its middle window \(a_3=2,3,4\) is a literal ternary path, and crossing its center toggles the sign. The 37-coordinate is sign-inactive. The base-nine denominator \(8^3\) has no such odd-prime sign inherently; the inherited 64-phase decoder provides an address, not an arithmetic source for the sign.

Put \(\Sigma_\chi(N)=\sum_{A\mid N}\chi(A)A\) for square \(N\). The pair \((\sigma,\Sigma_\chi)\) transports the unsigned sum and the reciprocity margin; \((\sigma-\Sigma_\chi)/2\) is the total weight of negative splits. Removing the full divisor \(N\) from both sums gives the ordinary and signed proper-divisor totals (the full divisor is positive).

| \(N\) | \(\sigma(N)\) | \(\Sigma_\chi(N)\) | negative weight |
|---:|---:|---:|---:|
| \(998001\) | 1537851 | 769629 | 384111 |
| \(220^2\) | 127813 | 106671 | 10571 |
| \(820^2\) | 1655803 | 1655803 | 0 |

For the first row, the signed local factor \(547\) at 3 replaces the unsigned factor \(1093\), while 37 contributes \(1407\) in both cases. The ordinary and signed proper sums are \(539850,-228372\). On the square lifts of the 20-core rail, \(\sigma(20^2)=31^2\) and all its splits are positive. The exponent-two factor at 11 changes from \(133\) to \(111\), so the negative weight is \(11\cdot31^2\). At 41 the factor stays \(1723\). Thus the two older double-null inputs have the same exponent shape but sharply different reciprocity profiles. The sign filter does not give an aliquot trajectory or the older log-zeta nulls.

There is an asymptotic beyond these examples. For \(t=p\) or \(t=\chi(p)p\), the local sum over square-root exponents is
\[
 \sum_{m\ge0}x^m\sum_{a=0}^{2m}t^a=\frac{1+tx}{(1-x)(1-t^2x)} .
\]
In \(\Re s>3\), this yields the two Dirichlet series over \(M\):
\[
 \sum_{M\ge1}\frac{\sigma(M^2)}{M^s}
   =\frac{\zeta(s)\zeta(s-2)\zeta(s-1)}{\zeta(2s-2)},\qquad
 \sum_{M\ge1}\frac{\Sigma_\chi(M^2)}{M^s}
   =\frac{\zeta(s)\zeta(s-2)L(s-1,\chi_4)}
                {(1-2^{1-s})\zeta(2s-2)} .
\]
For either series separate the factor \(\zeta(s-2)\). In its remaining coefficients \(h\), absolute values are dominated by the convolution of \(1\), the weight \(n\), and the weight \(r^2\) on squares \(r^2\). Thus \(\sum_{k\le X}|h(k)|/k^2=O(\log(2X))\), by summing the factors \(1/a^2,1/b,1/r^2\). Dyadic summation bounds the \(s=3\) tail by \(O(\log(2X)/X)\). The elementary sum of squares then gives each total through \(M\le X\) as \(X^3/3\) times the remaining product at \(s=3\), with error \(O(X^2\log(2X))\). Writing \(G=L(2,\chi_4)\) for Catalan's constant, the limiting fraction of total divisor **weight** on negative reciprocity is
\[
 \boxed{\frac12\left(1-\frac{8G}{\pi^2}\right)
       =0.128773127\ldots \ .}
\]
It is the same for proper divisors on the numerator side, since the omitted full divisor is positive. The denominator here is total divisor weight; if it too excludes the full divisor, subtract its main term \(X^3/3\). The proper-divisor fraction is \((C_U-C_S)/(2(C_U-1))\), where \(C_U=\zeta(3)\zeta(2)/\zeta(4)\) and \(C_S/C_U=8G/\pi^2\); it is about **28.45%**, still below one half. Neither is a frequency of aliquot iterates.

## 3. What the actual ten-node report can retain

Take the marked forward path \(0\to1\to2\to3\to4\). Its free bits (least significant first) reverse \(02,03,04,13,14,24\). In each of three pairs allow just the three Fibonacci-valid words \(01,00,10\). XOR by a fixed translation after encoding, so the legal move graph is still exactly \(P_3^3\) inside the 64 tilings. Its arithmetic shore involution is pair-swap before translation, not the old antipodal half-turn. The symmetric report of ternary digits has ten multisets; folding under shore exchange gives six. Neither of those is the ten-node metagraph. Name actual merged nodes by minimum big-endian ten-bit upper-triangle code over all relabelings and converse, with 1 for a forward comparison.

Among charts using any of the 15 perfect matchings of six positions and any of 64 translations, require that all ten actual nodes be visited. For each number of active primes, the following minimum counts nodes at which the sign needs an extra bit:

| Active primes | Minimum ambiguous nodes | one witness: bit pairs; XOR mask; active slots (zero-based) |
|---:|---:|---|
| 1 | **0** | \((04),(15),(23);41;\{2\}\) |
| 2 | **1** | \((01),(23),(45);8;\{0,2\}\) |
| 3 | **1** | \((01),(24),(35);4;\{0,1,2\}\) |

Here pairs in the table are **bit positions**, not tournament arcs. For one active prime the negative nodes in this chart are exactly \(8,9,64,72\). For three active primes only node 8 needs a sign lookup: it contains masks 9 and 10 with positive sign and 2 with negative sign. With three active primes the sign is just cube parity of the translated mask, up to a constant, since each off-center pair has Hamming weight one. The chosen chart isolates the odd/even ambiguity to a *single* node without discarding a node. These are static decoders, not Markov quotients for all tile moves or replacements for the order-20 Gray clock.

A nested tournament realization avoids assuming that an ordered sum can see its own block boundaries. Wrap each five-board \(T\) in \(u\to T\to v\to u\); the wrapper is strong, and \(T\) is its unique largest proper module. A module crossing a boundary between two of the three parts must include the third (which distinguishes them), then every vertex of the parts, or it would still be distinguished from outside. The five inner vertices form the only proper module of that size. Now take an ordered sum of wrappers. Its SCCs are just those wrappers in known order, reversed under global converse; each wrapper recovers its inner merged node. Fixed center slices and disjoint concatenation place arbitrarily many \(P_3^3\) factors in larger marked tiling graphs, preserving legal moves in both directions. Product sign is insensitive to reversal of the wrapper order. If the caller asks for ordered prime labels rather than just the total sign, retain an orientation of that order. This is separate from the CRT-cover self-similarity at 65.

## 4. A real function-field transfer, with a boundary condition

Over \(\mathbb F_q(t)\) with \(q\) odd, take monic \(A B=M^2\). Use the same proof at the finite places \(P\), with \(q^{\deg P}\) as residue cardinality. If \(q\equiv3\bmod4\), the local sign is \((-1)^{a_P\deg P}\); their product, the sign at infinity, is \((-1)^{\deg A}\). If \(q\equiv1\bmod4\) it is always positive. Thus the place carrying the global sign is the infinite polynomial place in this function-field chart and the dyadic place over \(\mathbb Q\). The shared-valuation transport agrees; the grading and distinguished place are not interchangeable.

For \(q\equiv3\bmod4\), weight a divisor by \(q^{\deg A}\), and sum over monic \(M\) by degree using variable \(z\). The same local identity gives the signed generating function
\[
 \frac{1-q^3z^2}{(1-qz)(1-q^3z)(1+q^2z)}.
\]
Indeed the local numerator is \(1+(-qz)^{\deg P}\), and the monic polynomial zeta is \(1/(1-qz)\). In the unsigned case the last denominator is \(1-q^2 z\). The simple nearest pole at \(q^{-3}\) gives signed-to-unsigned ratio tending to \((q-1)/(q+1)\), hence negative weight fraction exactly \(1/(q+1)\) in the large-degree limit. For the proper-divisor denominator, the full divisor contributes \(q^{3n}\) at root degree \(n\), and its sign is positive. The leading unsigned coefficient relative to \(q^{3n}\) is \(C_q=(q^2+q+1)/(q^2-1)\). The fraction of proper-divisor weight that is negative is therefore \(C_q/((q+1)(C_q-1))=(q^2+q+1)/((q+1)(q+2))\), **above one half**. Thus the signed proper sum has opposite limiting sign from its integer counterpart, even though the local identity transferred verbatim. At \(q\equiv1\bmod4\) both negative fractions are zero. The integer Catalan factor is what the sign measure becomes after replacing the degree character by the actual prime labels and respecting the dyadic place.

This is a precise small test for importing geometric methods: transfer the *operator, its signs, and the comparison mark*, not its numerical output or a conjecture name. A candidate absolute shtuka should at least be able to distinguish the central move in one common integral frame while comparing its normalized ratios. It would still need an independent bound for the unreduced multiplicity, which may grow with its parity frozen. [Scholze's Gestalten lectures](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf) are geometric motivation, not a proof of this bridge. Nor is there one blanket function-field theorem for the supplied list. For example, the [Sawin–Shusterman theorem](https://annals.math.princeton.edu/2022/196-2/p01) for twin primes and Chowla has hypotheses on the finite field. The calculation above establishes no new prime-distribution or height conjecture.

## Replay of the finite chart

Run this JavaScript as the body of a function. The table reports number of charts at each ambiguity count; the convention is fixed through the entire computation.

```js
const pair=(vs)=>vs.length?vs.slice(1).flatMap((v,i)=>pair(vs.filter(x=>x!==vs[0]&&x!==v)).map(p=>[[vs[0],v],...p])):[[]];
const perm=(xs)=>xs.length?xs.flatMap((x,i)=>perm(xs.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];
const chords=[[0,2],[0,3],[0,4],[1,3],[1,4],[2,4]],flat=perm([0,1,2,3,4]), node=[];
for(let m=0;m<64;m++){const beats=(x,y)=>x<y?!(m&(1<<chords.findIndex(([a,b])=>a===x&&b===y))):!beats(y,x);let mn=1024;for(let pp of flat){let c=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)c=2*c+Number(beats(pp[i],pp[j]));mn=Math.min(mn,c,1023-c)}node[m]=mn}
const cand={};const hist={};for(let p of pair([0,1,2,3,4,5]))for(let t=0;t<64;t++)for(let act=1;act<=7;act++){
let tab=new Map(), tables=[new Set(),new Set(),new Set()], detail={};
for(let a=0;a<27;a++){let d=[a%3,Math.floor(a/3)%3,Math.floor(a/9)],x=t,s=0;for(let j=0;j<3;j++){if(d[j]===1)s^=(act>>j)&1;else x^=1<<p[j][d[j]/2]}
let n=node[x];tab.set(n,(tab.get(n)||0)|(1<<s));(detail[n]??=[[],[]])[s].push(x);tables[d[0]].add(n)}
if(tab.size<10)continue;let mix=[...tab].filter(([n,z])=>z===3).map(x=>x[0]);let k=act.toString(2).replace(/0/g,"").length;
(hist[k]??={})[mix.length]=((hist[k]??{})[mix.length]??0)+1;
if(!cand[k]||mix.length<cand[k].mix.length||(mix.length===cand[k].mix.length&&tables[1].size>cand[k].cen)){cand[k]={p,t,act,mix,detail,cen:tables[1].size,slices:tables.map(x=>[...x].sort((a,b)=>a-b))}}
}
return {cand,hist,node};
```
