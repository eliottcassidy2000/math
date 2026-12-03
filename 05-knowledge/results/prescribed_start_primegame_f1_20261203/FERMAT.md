# Controlling the Fermat path count and a five-row unit edit on one board

**FINITE-EXACT.** Put $p=65537$. On 16 vertices there is a strong tournament with exactly $p$ directed Hamiltonian paths. Reversing the three edge-disjoint directed cycles $(2,5,6,3)$, $(2,11,13)$ and $(8,13,15)$ in that order gives the four ordinary counts
\[
       65537,\qquad 85985,\qquad 261657,\qquad 458759=7p.
\]
Every labelled vertex keeps its outdegree through each reversal. All four states have 32 cyclic triples. The three successive moves replace 7, 9 and 5 labelled cyclic triples respectively, and the two extreme boards share 13 of their 32 cyclic triples. More generally all eight subsets of these three cycle reversals give a labelled family, and two fixed cut entropies distinguish its eight states. A single five-site cut recognizes the sevenfold target within the family. The ten distinct arcs of these cycles all change between the two extreme boards. [Starting adjacency, complete entropy decoder and independent path counts](F1.md)

## Five actual marks at both prescribed heights

**PROVED from the finite 16-vertex certificate.** On one labelled tournament host of order 118, the following choices can be made independently with the same five labelled marks throughout:
\[
 H\in\{65537,458759\},\qquad
 S\in\{32768,32769,229379,229380\}.
\]
There are 32 directed triangles at each of these eight combinations. In particular, at both aligned corners $H=2S+1$ the *same labelled arc* performs $S\mapsto S+1$. This holds an ordinary Hamiltonian count at an exact Fermat target while physically executing a Pollock unit step.

Place a 102-vertex transitive chain downstream of the core. Label its vertices by their initial indices $1+\mathrm{outdegree}$, ranging from 1 at the sink to 102 at the source of the chain. Mark labels $1,3,8,31,55$. With $F(j)=(j^3-j)/6$, exact identities are
\[
 F(3)+F(8)+F(31)+F(55)=32768,\qquad
 F(3)+F(53)+F(55)+F(102)=229379.
\]
For the second setting interchange the chain positions of labels 8 and 53 and the positions of labels 31 and 102. The labels of the marks stay fixed. Either permutation can be realized by adjacent transpositions above the bottom two positions. An adjacent transposition reverses just one arc of the chain and keeps the chain transitive. Flipping the single arc between the bottom labels 1 and 2 adds $F(2)-F(1)=1$ in either setting. The old mark has zero contribution and the successor has five positive tetrahedral summands. The suffix has exactly one Hamiltonian ordering and all cross-arcs point into it. Thus the Hamiltonian count and all triangles come from the original 16 vertices throughout.

The two transitive rank settings affect the Pollock sum. The cycle reversals affect the Hamiltonian count. Their arc supports are disjoint, so any order gives the same pair of final readouts. The entropy decoder works on the physical enlarged board too, using one four-site cut and one five-site cut contained in the core. For cycle bits $(a,b,c)$ in the listed order the two entropies are $6+2(a-b)$ and $4+2(a+b+c)$. The difference and the weight identify all eight states. The five-site value 10 identifies the sevenfold target on its own. A suffix contributes a repeated all-ones column to one cut block and zero rows to the other. All rank effects are independent of its chain order. [Eight core states and suffix cut signatures](F1.md) · [Five labelled marks and endpoint-product replay](fermat_square.py)

## Three 21-vertex blocks, and the original 63-vertex dial

**PROVED from the explicit eight-state family.** A block of order 21 can contain one 16-vertex Fermat core followed by a word of one directed triangle and two singletons. There are eight choices of the strong core, distinguished by their eight different ordinary Hamiltonian counts, and three positions for the triangle. An adjacent exchange of the triangle with a singleton adds one to the all-vertex cubic score and has no effect on the Hamiltonian count. The Fermat cycle reversals preserve the all-vertex cubic score. Every block has 33 cyclic triples.

Putting three of these blocks in an ordinal sum produces $24^3=13{,}824$ pairwise nonisomorphic tournaments on **63 vertices**, all with 99 cyclic triples. The strong component decomposition uniquely identifies each 16-site core and the following three-component word. Six entropy queries read the nine core bits on the entire host. Independently the three triangle positions give every cubic gain from zero to six. Holding these positions fixed, and choosing only the two extreme settings of each Fermat core, gives ordinary counts $27p^3 7^j$ for $j=0,1,2,3$ at exactly the same cubic score. At seven vertices the elementary word of one triangle and four singletons already gives five consecutive score states at fixed $H=3$. [Ferrers switch and its Gaussian rank distribution](REGISTERS.md)

There is also a direct product with the **original** 63-vertex gain construction. Put the 16-site core before that 63-site reservoir, giving 79 vertices. For each of its 256 canonical settings $q$, the marked gain from the reservoir's zero state is exactly $q$, at either extreme Fermat setting. At the fixed setting $q$ the two ordinary counts are $pH(B_q)$ and $7pH(B_q)$, with the same marked score, and the full host has $32+5472=5504$ cyclic triples. Here $B_q$ denotes the actual reservoir endpoint. The proof is componentwise multiplication of path counts, addition of triangle counts, and uniform degree shifts in the first block. The two Fermat cuts retain their exact response in this product. [Original reservoir, including all 256 tested states](../grh_shared_reservoir_products_20261203/README.md)

## The original additive endpoint-product test on both cores

For an actual arc $u\to v$, let $e_i(A)$ count Hamiltonian paths of the induced set $A$ ending at $i$, and $s_i(A)$ count those starting there. Write $W=V\setminus\{u,v\}$. Under reversal of that one arc the ordinary path gain is
\[
 \sum_{A\subseteq W}
  \left[e_v(A\cup\{v\})s_u((W\setminus A)\cup\{u\})
       -e_u(A\cup\{u\})s_v((W\setminus A)\cup\{v\})\right].
\]
Indeed the old paths lost and new paths gained each have adjacent distinguished sites. Splitting at that arc gives independent endpoint-constrained orders on complementary sets. Paths missing the arc cancel. This keeps the endpoint products and their attachment sets together. [Related rooted one-arc join mechanism](F1.md)

**FINITE-EXACT.** Evaluate the formula for every one of the 120 arcs at each extreme of the 16-vertex Fermat family.

| Ordinary starting count | Distinct signed gains | Neutral arcs | Least nonzero absolute gain |
|---:|---:|---:|---:|
| 65,537 | 114 | 6 | 974 |
| 458,759 | 118 | 2 | 6,790 |

In particular neither of these specific cores admits a single arc reversal of ordinary gain $+2$ or $-2$. The five-row arc on the enlarged board has ordinary gain zero. The synchronized four-flip examples at $233$ and $7\cdot233$ use other cores. This fixes the scope of the claimed control at the Fermat prime. [Reproduce the full gradients](fermat_square.py) · [Synchronized four-flip constructions](README.md)

## Why the half-circle shadow cannot produce this core directly

**PROVED.** In every one of the eight core states, $0\to1\to3\to0$ is a directed triangle and vertex 7 beats all three. None of these six arcs belongs to any of the three reversed cycles. In an odd-modulus half-circle tournament, every out-neighborhood lies in a forward arc of length less than half a turn. Linear order along that arc makes its induced tournament transitive. Our four named vertices therefore forbid any direct half-circle realization of these cores, including the recovered $-17$ shadow modulo $65537$. The same argument works after appending the transitive suffix. The explicit two-cut prediction here uses the nonlocal incidence of the actual board. [Negative-cycle shadow and its orientation rule](../fermat_signed_collatz_triangle_probe_20261202/README.md)

**OPEN.** The 118-vertex construction gives a unit change in the five-row sum while holding either prescribed Hamiltonian count, and a sevenfold Hamiltonian change with the five-row sum held fixed. A simultaneous ordinary change $65537\to65539$ or $458759\to458761$ via this same marked edit would require additional control of the core. The certificates above do not decide that possibility for other boards or prove an arbitrary-prime theorem.
