# The sharp Erdős bipartization bound survives arbitrary direct hub matchings

2026-12-10 · Lagrange. Extend the [mixed path-subdivision cut theorem](https://github.com/eliottcassidy2000/math/commit/6ce41da34059919a02a4f13ef718530817079908) by allowing **any matching of unsubdivided hub edges**. All other hub connections are paths of length at least two with disjoint interiors; parities, multiplicities, and attachment patterns are arbitrary. Assume the resulting graph is triangle-free. Then every assignment of nonnegative vertex masses of total \(W\) admits a cut of monochromatic edge cost at most \(W^2/25\). A balanced pentagon attains equality. This proves the matching case posed in the original subdivision note, and also applies to ordinary graphs homomorphic to these templates by taking the fiber sizes as the weights. The unrestricted [Erdős #23](https://conjectures.io/problems/erdos23-erdos-23) remains open.

The proof uses three hub sign laws. Independent spins on oppositely signed matching pairs handle light intergroup bottlenecks. At a heavy even pair, a **capped correlation** protects its even detours without sacrificing the odd budget. The all-equal sign law handles the remaining tradeoff.

## Reduce to hub signs and four budgets

Normalize \(W=1\). Treat each matched pair as a group and each unmatched hub as a singleton group. Let \(h,x,e,o\) be the total hub mass and the interior masses on even paths within one group, even paths between groups, and all odd paths. They sum to one. Let \(M\) be total cost of direct edges, and \(B_x,B_e,B_o\) the sums of minimum edge costs on the corresponding paths. Given hub signs each path incurs precisely its cheapest edge cost if the parity disagrees, and zero otherwise.

An even path inside a matched group has length at least four, or it would make a triangle with the direct edge. For these paths let \(A\) be their total first-and-last interior mass. The endpoint-edge bound gives \(B_x\le hA/4\). For an individual path whose first-and-last interior mass is \(A_P\) and middle mass is \(C_P\), the next two edges give \(b_P\le A_PC_P/2\); their middle vertices may coincide but each has mass at most \(C_P\). Summing gives \(B_x\le A(x-A)/2\). Maximizing the minimum of the two bounds in \(A\) yields
\[
 B_x\le F(h,x)=
 \begin{cases}x^2/8,&x\le h,\\ h(x-h/2)/4,&x\ge h.\end{cases}
\]
For odd paths as in the original proof, \(B_o\le\min(ho,o^2)/4\).

Let \(K\) be the maximum, over pairs of hubs in different groups, of the smaller of the two vertex masses; take \(K=0\) if there is no such pair. Then \(B_e\le K e\) and \(K\le h/2\). More generally one can use the maximum just over endpoints of intergroup even paths; all arguments below still apply, since when \(K>0\) it suffices to have two hubs in distinct groups with mass at least \(K\). This latter meaning will be used.

We also have \(M\le h^2/4\), and the stronger joint bounds
\[
 M\le
 \begin{cases}
 (h-K)^2/4,&K\le h/3,\\
 K(h-2K),&K\ge h/3.
 \end{cases}
\]
For \(K>0\), reserve two vertices of mass at least \(K\) in different groups. A group of mass \(t\ge K\) containing such a vertex has direct cost at most \(f(t)=K(t-K)\) for \(K\le t\le2K\), and \(t^2/4\) otherwise. This is convex. With the two marked group totals \(t_1,t_2\), all other groups contribute at most \((h-t_1-t_2)^2/4\). The upper bound is convex on the triangle \(t_i\ge K,\ t_1+t_2\le h\), so a maximum is at a vertex: either put all the excess in a marked group or put it all outside. The former gives \(f(h-K)\), at least the latter \((h-2K)^2/4\). The \(K=0\) case is immediate.

Two initial cuts are: all hubs equal, of cost at most \(M+B_o\); and force each matched pair opposite with independent fair group signs, of expected cost at most \(B_x+(B_e+B_o)/2\). Odd paths inside matched groups are satisfied by the second cut. Any expected upper bound certifies the existence of a deterministic signing.

## Large matched-pair interior mass

Suppose \(x\ge h\). The opposite-pair random cut costs at most
\[
 \frac h4(x-h/2)+\frac h4e+\frac h8o
 =\frac h4(1-3h/2-o/2).
\]
If this exceeds \(1/25\), then \(4/15<h<2/5\) from the quadratic with \(o\) dropped. Moreover
\[
 o<2(2/5-h)(3/2-2/(5h))\le 2/5-h.
\]
Then the all-equal cut costs at most \((h^2+o^2)/4<1/25\). Thus case 2 holds with no restriction on intergroup detours.

## Small intergroup even bottleneck

Assume \(x\le h\), and put \(r=K/h\) when \(h>0\) (otherwise the all-equal bound handles the graph). If \(r\le8/25\), use \(B_x\le hx/8\), \(B_o/2\le ho/8\), and \(B_e/2\le4he/25\): the opposite-pair random cut costs at most \(4h(1-h)/25\le1/25\).

For \(8/25<r\le1/3\), the opposite-pair bound is at most
\[
 \frac{rh}{2}(1-h-o)+\frac{ho}{8},
\]
since the \(hx/8\) contribution can be charged at the larger even rate \(rh/2\). If it exceeds \(1/25\), then \(rh(1-h)>2/25\), so \(2/5<h<3/5\), and
\[
 o<\frac{r(1-h)-2/(25h)}{r-1/4}
   \le \frac{4(h-2/5)(3/5-h)}{h}.
\]
The fraction increases in \(r\) because \(h(1-h)\le1/4<8/25\), so putting \(r=1/3\) gives the second inequality. Put \(z=3/5-h\in(0,1/5)\). From \(r>2/(25h(1-h))\),
\[
 h(1-r)<2h/3+\frac{(h-2/5)z}{3(1-h)}
            \le2/5-z/2.
\]
For \(h\ge1/2\) the bound on \(o\) gives \(o<(4/3)z\) and \(z\le1/10\); for \(h<1/2\) it gives \(o<(4/5)z\). In both cases \((2/5-z/2)^2+o^2<4/25\), by expanding the square on the indicated interval. Hence the all-equal cost \(M+B_o\le[h^2(1-r)^2+o^2]/4\) is \(<1/25\). This completes case 3.

## Pure even detours at large bottleneck

Only \(x<h,\ r>1/3,\ o=0\) is left for case 1. Two heavy hubs of mass at least \(K\) in different groups are unique, since three would exceed \(h\). Between them an even path has bottleneck coefficient at most \(K\); all other intergroup pairs have at least one hub of mass at most \(l=h-2K\). Keep each matching pair opposite. Couple the two heavy hubs to have equal signs with probability \(K/(K+l)\), keeping each marginal fair, and keep all other groups independently fair. Then the expected even charge per unit interior mass is at most \(Kl/(K+l)\): the heavy-heavy pair is split with probability \(l/(K+l)\); between their two groups all other pairs either have equal signs under the same choice or are charged with coefficient at most \(l\); all remaining pairs cost at most \(l/2\). In particular
\[
 \frac{Kl}{K+l}=h\frac{r(1-2r)}{1-r}\le h/6,
\]
equivalent to \((3r-1)(4r-1)\ge0\). Thus this cut costs at most \(hx/8+he/6\le h(1-h)/6\). If that bound exceeds \(1/25\), then \(h<3/5\). But the all-equal cut now costs just \(M\le h^2r(1-2r)\le h^2/9<1/25\). This completes the even-detour case.

A balanced pentagon obtained from one direct edge and a length-four detour shows sharpness in all applicable classes. Before mixing the heavy-pair strategies below, the remaining case has \(x<h\), some odd interior mass, and an intergroup even path between two hubs each of mass greater than \(h/3\). The heavy-pair correlation pays for even paths there, but can increase the odd cost on that same pair, so it cannot simply replace independent group signs.


## Two more mixed-parity ranges

Assume the previous small-bottleneck and large-matched-interior ranges do not apply, so \(x<h\) and \(r=K/h>1/3\), and put \(z_0=r(1-2r)\). The independent opposite-pair signing, with \(B_x\le hx/8\), has cost at most
\[
 I=\frac{rh}{2}(1-h-o)+\frac{B_o}{2}.
\]
The correlated signing used for pure even detours also has the mixed bound
\[
 C=h\max\{1/8,r(1-2r)/(1-r)\}(1-h-o)
    +\frac{r}{1-r}B_o.
\]
Indeed every intergroup odd path has failure probability at most \(r/(1-r)\) under that coupling (independent groups give probability \(1/2\)); inside matched groups it is satisfied. Its even estimate was independent of whether odd paths were present.

If \(h\ge3/5\), then \(o\le1-h\le h\), so substitute \(B_o\le o^2/4\) in \(C\). The resulting expression is convex in \(o\). At \(o=0\) it is at most \(h(1-h)/6\le1/25\), and at \(o=1-h\) it is at most \((1-h)^2/4\le1/25\). Thus it suffices throughout that interval.

If \(o\ge h\), then \(h\le1/2\) and \(B_o\le ho/4\), so
\[
 I\le rh(1-h)/2-(r/2-1/8)ho
    \le rh/2-(r-1/8)h^2 .
\]
For \(r\le7/16\) the last expression is maximized in \(r\) at \(7/16\) (as \(h\le1/2\)), and then its maximum in \(h\) is \(49/1280<1/25\). For \(r>7/16\), the parabola is nonincreasing after \(h=4r/5\), and its value there is \((4/25)r^2(3-4r)\le1/25\). Hence failure of the independent cut requires \(h<4r/5\le2/5\). The first bound on \(I\) then gives
\[
 M+B_o
 < z_0h^2+\frac{(r/2)h(1-h)-1/25}{2r-1/2}
 \le z_0(4r/5)^2+\frac{(r/2)(4r/5)(1-4r/5)-1/25}{2r-1/2}.
\]
The monotonicity in \(h\) uses \(h\le2/5\). Subtract the last expression from \(1/25\); the difference times \(2r-1/2\) is exactly
\[
 \frac1{50}(1-2r)^2(32r^3+8r^2+8r+1)\ge0.
\]
Thus the all-equal cut works whenever the independent one would fail. The final mixed region to check also requires \(0<o<h<3/5\).


## Finish the mixed case by capping the heavy-pair correlation

It remains to consider \(x<h,\ r>1/3,\ o<h\); the \(o\ge h\) case was handled above. Keep each directly matched pair opposite. For the two heavy hubs let their signs agree with probability
\[
 \eta=\min\left\{\frac{r}{1-r},\frac23\right\},
\]
with fair marginals, and keep the other groups independent. If \(r\le2/5\), this is the optimal even correlation from the preceding argument, so each intergroup even path costs at most \(h/6\) times its mass in expectation. If \(r\ge2/5\), its heavy-heavy edge is charged with probability \(1/3\), so costs at most \(K/3\le h/6\) per unit. Every other pair between the heavy groups has a light endpoint of mass at most \(h-2K\le h/5\) and is charged with probability at most \(2/3\); intergroup pairs not between those two groups have probability \(1/2\) and the same light-endpoint bound. Hence the even coefficient is at most \(h/6\) in this case as well. The maximum odd failure probability is \(2/3\), with within-matching odd paths always satisfied.

It follows, using \(B_x\le hx/8\) and \(B_o\le o^2/4\), that this capped cut costs at most
\[
 \frac{h(1-h-o)+o^2}{6}
 =\frac{h(1-h)-o(h-o)}6.
\]
It already works when \(h\notin(2/5,3/5)\). Inside that interval define
\(\Delta=(h-2/5)(3/5-h)=h(1-h)-6/25\).
The capped cut works if \(o(h-o)\ge\Delta\).

Suppose the all-equal cut also fails. In the heavy range \(M\le h^2r(1-2r)\le h^2/9\), so failure forces
\[
 o>\frac23\sqrt{(3/5-h)(3/5+h)}.
\]
If \(o<h/3\), putting \(w=3/5-h\in(0,1/5)\) gives
\[
 o(h-o)>\frac{4h}{9}\sqrt{w(3/5+h)}
          \ge \frac8{45}\sqrt w
          >\frac15 w\ge\Delta.
\]
Thus the capped cut succeeds in this case.

Otherwise \(o\ge h/3\). If the capped cut fails, set \(z=h-o\le2o\); then
\[
 z^2\le2oz<2\Delta
   \le(h-2/5)(3h-4/5).
\]
The independent opposite-pair sign law now costs at most
\[
 \frac h4(1-h-o)+\frac{o^2}{8}
 =\frac h4-\frac{3h^2}{8}+\frac{z^2}{8}<\frac1{25}.
\]
For its first inequality use \(B_x\le hx/8\), \(K\le h/2\), \(B_o\le o^2/4\). The equality on the right before the strict inequality reflects cancellation of the terms linear in \(z\). This exhausts all parity configurations, without imposing any further condition on the hub matching.
