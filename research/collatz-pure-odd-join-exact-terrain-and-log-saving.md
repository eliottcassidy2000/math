# Exact same-rail pure-ascent joins buy logarithmically many halvings

This is the same-dynamics companion to the [opposite-rail long joins](https://github.com/eliottcassidy2000/math/blob/81ff5d1fcbc41ce4c6ab194267b9b84543a26f92/research/collatz-table-rail-coprime-gluing-ternary-long-joins.md). It retains the original input and compares only genuinely legal incoming routes. The reported 63/47 join uses a mixed, not pure, alternate arm; the result below does not claim to optimize such routes.

On the plus short-step rail start at \(n=2^k u-1>1\), take k odd steps, then a≥1 allowable even steps, and write \(y=(3^k u-1)/2^a\). Here \(a\) may be a prefix of the available cool-down; it need not use every even step. Consider an alternate seed m whose path to the same y consists of h pure odd steps, \(0≤h≤k\). Such a marked join exists iff
\[
 3^h\mid 2^a-1,\qquad m+1=\frac{2^h(y+1)}{3^h}.
\]
Take h=0 to mean the direct read m=y. The largest available h gives the smallest such seed. If a is odd, only h=0 is available. If a is even, the greatest h in the allowed range is \(\min(k,1+v_3(a))\), by the elementary lifting of \(v_3(2^a-1)\).

**Exact height test:** on the plus rail the companion has \(m<n\) if and only if
\[
 a>(k-h)\log_2(3/2).
\]
Indeed set \(d=2^{a+k-h}-3^{k-h}\), \(E=(2^a-1)/3^h\). Then
\[
 n-m=2^{h-a}(du-E),\qquad du-E\equiv0\pmod{2^a},\qquad 0<E<2^a.
\]
If d≤0, the companion is larger. If d>0, the integral bracket is bigger than \(-2^a\), hence nonnegative. Equality would make the h-th position on the initial ascent recur after the remaining k−h odd steps followed by a even steps. If h=k, a positive value cannot recur by halving alone. If h<k, it would close a one-valley cycle with minimum n or above. [Steiner's 1-cycle theorem, as recalled by Simons–de Weger in their original Acta Arithmetica paper](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/117/1/82263/theoretical-and-computational-bounds-for-m-cycles-of-the-3n-1-problem), excludes it for n>1. Thus a potentially troublesome affine offset is removed by an exact integer seam; no soft estimate of its size is needed. For example on the plus rail 15 takes four odds to 80, then two halves to 20. At that point it is still above 15, but 13 reaches 20 in one odd step.

The same threshold for **strict smaller** holds on the minus rail when the corresponding roots and target are positive. Write \(n=2^k u+1\) and \(y=(3^k u+1)/2^a\); the bracket becomes du+E, still divisible by \(2^a\). If d>0 it is strictly positive; if d<0 it is less than \(2^a\), hence nonpositive. The equality option on that side can really occur (the ghost cycle is not silently excluded).

## The maximum advance over direct descent has a sharp logarithmic scale

Let \(\beta=\log_2(3/2)\), so direct slope descent after k pure odds first becomes possible at \(a_0=\lfloor\beta k\rfloor+1\). If the cool-down permits at least a given number of halvings, the first smaller pure companion is found by minimizing over h=0,…,k. For h=0 use \(a_0\); for h≥1 the first eligible a is the least multiple of \(2\cdot 3^{h-1}\) strictly above \(\beta(k-h)\). This is an exact Ferrers staircase, keeping the dyadic cool-down depth and the ternary incoming depth as distinct axes.

Its saving over the direct threshold is at most \(\beta\log_3 k+O(1)\), since any improving \(a\) has \(h\le1+\log_3(a/2)\) and can save at most \(\beta h+1\) halvings. The leading coefficient is sharp infinitely often: take \(a=2\cdot3^{h-1}\) and \(k=h+\lfloor a/\beta\rfloor\). Then \(a>\beta(k-h)\), while \(a_0-a=\beta h+O(1)\) and \(h=\log_3 k+O(1)\). These are physically attainable lengths: pick the least positive u or any lift in the congruence \(3^k u-1\equiv2^a\pmod{2^{a+1}}\) to force exactly a legal halves. The starts can be chosen to make their initial odd run exactly k. This gives arbitrarily long advances without suggesting that a specified arbitrary seed has that long a cool-down.

A same-rail smaller seed is a real induction certificate because both paths thereafter use the same map. An opposite-rail meeting at equal height generally is not. This is one reason to keep the sign in the graph mark.
