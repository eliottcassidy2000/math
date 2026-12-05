# A four-class reciprocity square and an exact guarded 23-fork

## 1. Literal reciprocity of a four-vertex switch square

Start with the transitive order \(0<1<2<3\). Independently reverse \(02\) if \(a=1\) and \(13\) if \(b=1\). The four labeled boards represent the four distinct isomorphism classes on four vertices:

| \(a,b\) | class | Hamiltonian paths | Hamiltonian cycles |
|---|---|---:|---:|
| 0,0 | transitive | 1 | 0 |
| 1,0 | directed triangle followed by a sink | 3 | 0 |
| 0,1 | source followed by a directed triangle | 3 | 0 |
| 1,1 | strong | 5 | 1 |

The last cycle is \(0\to3\to1\to2\to0\). The path count is \(1+2a+2b\) and the cycle count is \(ab\). Thus *where the arcs are*, not the scalar path count, distinguishes the two middle states. It also matters which observable is used to measure interaction: the ordinary path count has zero mixed term, while the cycle count has a pure mixed term. This is consistent with the [odd-cycle collection formula](https://arxiv.org/abs/2307.05569): four-cycles are invisible to it.

For relatively prime odd positive addresses \(P,Q\), let \(a=(P-1)/2\bmod2\), \(b=(Q-1)/2\bmod2\). [Quadratic reciprocity for Jacobi symbols](https://dlmf.nist.gov/27.9) says
\[
(P/Q)(Q/P)=(-1)^{ab}=1-2\,\#\mathrm{HC}(T_{a,b}).
\]
This realizes the reciprocity factor, not each individual symbol. As a real sign table it is the \(2\times2\) Hadamard matrix. The Boolean channels \(1,a,b,ab\) are the same coefficient positions as the two-gap channels \(D,BX,CY,AXY\) with \(X=2^k,Y=2^\ell\); the functions and inputs are not equal. The practical trick is to seek a change visible only when both switches have acted.

For any two marked arcs, regard both as temporarily bidirected. The integer mixed difference in Hamiltonian-path count is the signed count of paths that use **both**: the sign is positive when the path uses both reference orientations, or both their opposites, and negative otherwise. A path not using one of the arcs cancels. If the arcs meet at a vertex, their reference directions either form a directed two-step path or both point into or away from the common vertex. The sign is always positive in the first case and always negative in the second; this follows because any contributing path must go straight through that vertex. In particular an incident hinge cannot freely tune the sign while preserving its reference orientation. For disjoint marked arcs signs may cancel; this is the better place to look for a mixed correction decoupled from the two single effects.

## 2. A pure mixed Hamiltonian-path offset on the cyclic five-tournament

Take the regular five-vertex tournament \(S\) on \(0,\ldots,4\), with all arcs forward except \(03,04,14\). Its Hamiltonian path count is \(a=15\). Add an apex \(v\). Write \(x\) for the bitmask of vertices beaten by the apex, with bit 0 at site 0. Use one switch to swap the comparisons at \((0,3)\), and the other to swap them at \((2,4)\), starting from \(x=7\). These are two disjoint **pairs of apex-arc reversals**, not single arc flips:

| switches | apex mask | \(H(S+v)\) |
|---|---:|---:|
| neither | 7 | 41 |
| first only | 14 | 41 |
| second only | 19 | 41 |
| both | 26 | 43 |

The odd values 41 and 43 are the same as in the [odd-leg 7 arithmetic fork](../chanpak_fano_ferrers_gain_triangle_20261205/README.md), now appearing in the actual offset register.

For a direct certificate let \(W=\sum_U H(U)H(S\setminus U)\). The empty/full subsets contribute 30, singletons and their complements 50, and pairs and their complements 40, so \(W=120\). Each vertex has the same weighted end count \((W-a)/5=21\), and similarly for starts. Therefore if \(x\) has three wins, the weighted count \(B\) of the suffix before the apex is \(2\cdot21=42\), its dual \(C\) is \(3\cdot21=63\), and the all-before/all-after endpoint counts are \(E=6,F=9\) for each state. To check the remaining offset, the matrix of counts for nonempty before/after paths with last/first vertices \(i,j\) is
\[
G=\begin{pmatrix}
0&6&6&2&4\\
4&0&6&6&2\\
2&4&0&6&6\\
6&2&4&0&6\\
6&6&2&4&0
\end{pmatrix}.
\]
Compute each entry by summing the product of marked-endpoint path counts over a subset and its complement. In the two-site set of apex losses, if its sites are \(i,j\), the total is \(15+36-G_{ij}-G_{ji}\). The symmetric entry is 10 on the five edges of the undirected ring \(0,1,2,4,3,0\), and 8 off it. The first three loss pairs lie on the ring; the last is a chord.

The offset survives ordered padding by other suffix blocks. A useful complete interface for an ordered block is \((a,W,B,C,E,F,h)\), where \(C\) is the dual before/after split count, \(E,F\) are full-core path counts ending at, or starting from, the apex, and \(h=H(S+v)\). For \(S_1\to S_2\) with the same apex,
\[
\begin{split}
a&=a_1a_2,\quad W=W_1W_2,\quad
B=B_1a_2+W_1B_2,\quad C=a_1C_2+C_1W_2,\\
E&=a_1E_2,\quad F=F_1a_2,\\
h&=(h_1-E_1)a_2+a_1(h_2-F_2)+E_1F_2+C_1B_2 .
\end{split}
\]
The four terms in \(h\) classify whether the piece of \(S_2\) **before** the apex and the piece of \(S_1\) **after** the apex are empty. Singleton padding leaves a pure offset unchanged, since its \(a=1\). The rule for \(B,W\) also explains the base-8 place of the five-block: \(W/a=8\), even though its five possible individual comparisons are not three unconstrained bits.

## 3. Same-board lower and upper targets, at the original anchor

The [previous three-run family](https://github.com/eliottcassidy2000/math/blob/84d09e79cb59583bd3233f9ecbf8bebfba0f8fee/05-knowledge/results/chanpak_exact_three_run_offset_20261205/README.md) had distinct target prefixes and middles. This version fixes both: the lower and upper target differ only at four apex comparisons in one five-site window. Independent gap lengths \(k,\ell\ge1\) and \(t\ge9\) remain free.

Use the word \(P0^k\,U_{\rm head}1^{t-8}U_{\rm tail}0^\ell W_s\), with bit 1 denoting an apex win. All core arcs go forward except for the indexed pairs shown within the suffix \(W_s\); positions are zero-based.

| role | prefix \(P\) | head | tail | suffix \(W_s\) | reversed core pairs in suffix |
|---|---|---|---|---|---|
| center | 010110000101000110010111 | 01101000 | 10010111 | 111101000 | 03,04,14 |
| target 00 | 101001000000010100111101 | 11000010 | 00111101 | 010111000 | 36,37,47 |
| target 10 | same | same | same | 010011100 | same |
| target 01 | same | same | same | 010110010 | same |
| target 11 | same | same | same | 010010110 | same |

Independent subset DP on the suffix-plus-apex gives \((a,B,h)=(15,1701,1329)\) at the center; the four targets have \((15,1371,467+2ab)\). To check the full fork, let \(X=2^k,Y=2^\ell,M=2^t-1,L=t+8\); let \(z\) be the value of \(P\), \(u\) the middle value and \(r\) its reversal. If \(f(z)=H(\operatorname{bin}z)-z+(z\bmod2)\) for the transitive apex word, then the suffix identity gives
\[
H=(a+B)(z2^LXY+uY)+a(-zrX+f(z)+f(u)-2)+h.
\]
The center and target \(z\)'s are \(165373\cdot(35,65)\); \(u=M(105,195)\), \(r=M(234,189)\), and \(a+B=(1716,1386)=22(78,63)\). Each variable coefficient is in the ratio \(2:3\). The prefix \(f\)'s are \((-5280227,-7920239)\); the middle constants are \(195,291\) after subtracting their growing parts. Thus
\[
2H_{00}-3H_{\mathrm{center}}=15\cdot202+2\cdot467-3\cdot1329=-23,\qquad
H_{10}=H_{01}=H_{00},\quad H_{11}=H_{00}+2.
\]
All resulting Hamiltonian counts are odd, so \(m=(H_{\mathrm{center}}-23)/4\) is integral. At \((k,\ell,t)=(1,1,9)\), the actual counts are
\[
5\,186\,624\,027\,756\,019\ \to\ 7\,779\,936\,041\,634\,017,\quad 7\,779\,936\,041\,634\,019 .
\]
The gain is genuinely a two-switch interaction at fixed growth and fixed prefix. It does not give all absolute starting heights.

### Where the two-arc-at-once hypothesis matters

At the target gate write \(U=\operatorname{val}(P0^kU_{\rm head}1^{t-8}U_{\rm tail}0^\ell)\) (an integer, not the set used to define \(W\)). The four literal apex flips, in five-window indices \(3,0,4,2\), have relative counts
\[
0,\quad -168U-26,\quad 0,\quad -168U-26,\quad 2.
\]
This route stays below the upper target but dips below the lower one. In fact the best possible floor for a route using only the four indicated arcs and respecting the upper cap is exactly \(H_{00}-168U-26\): the first flip removing an apex win would overshoot by \(168U+18\); either first flip creating an apex win dips by \(168U+26\). This is not a no-go for other cores, arcs, or vertex moves. It pinpoints the remaining constructive challenge: keep the prefix transmission fixed **at each intermediate arc flip**, not just at the four macro corners.
