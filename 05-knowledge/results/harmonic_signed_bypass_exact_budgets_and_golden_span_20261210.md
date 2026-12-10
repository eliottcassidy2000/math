# What one sign block does to the bypass budget

Follow-up to the [sharp ternary-depth test](https://github.com/eliottcassidy2000/math/commit/f79beb2f51d150cfe75bcf6a6c06af2e3e2b0310) and [Euler's mixed-width replay](https://app.slack.com/archives/C0CR5PHT4LR/p1796877224585069). Keep the same convention: each block is a set of units with every within-block difference a unit; the common bypass differs by a unit from every full product.

A sign block is a scaled copy of \(\{1,-1\}\); all other width-two blocks are called nonsign blocks. One sign block, or any positive number of them, presents exactly the same question since after normalization the full product is closed under negation.

## Rational localization: exact budget with a sign block

Over \(\mathbb Z[1/30]\), with at least one sign block, the maximum number of nonsign binary blocks is:
  
| Large widths required | None | 3 | 4 | Any other nonempty list |
|---|---:|---:|---:|---|
| Maximum nonsign binaries | 3 | 2 | 2 | Infeasible already modulo 7 |

Thus the seven-slot nonsign rail becomes a three-slot rail when a sign is required. Moreover the signed width-four case saturates the same rail: one width-four block amounts to fusing one nonsign binary with the sign subgroup, and no further binary capacity is lost.

After normalization use the positive representative of every opposite pair. Put \(D=\{x>0:x,-x\in E\}\), where \(E=\{x\in R^\times:1-x\in R^\times\}\). By the same orbit table as the predecessor, \(D\) consists of
\[
\{1/2,1/3,1/4,1/5,1/9,2/3,3/2,3/5,4/5,5/3,5/4,2,3,4,5,9\}.
\]
The states are now sets of positive absolute values, with no sign or exponent lost that is needed for a subsequent product. A nonsign binary block takes \(S\) to \(S\cup rS\) where \(r=|a|\ne1\) for some \(a\in E\), with all outputs in \(D\).

For the ternary and quaternary starting layers, enumerate normalized cliques \(A\) with \(1\in A\), all other members in \(E\) and all pair quotients in \(E\). Start at \(\{|e a|:a\in A\}\subset D\) with \(e\in D\). The starting sets for the two rows coincide *as capacity measurements* at binary depth two, but initial sets and counts need not be equal. Exact counts of positive states by binary depth:
\[
\begin{array}{c|rrrrr}
 &0&1&2&3&4\\
\text{none}&16&76&43&5&0\\
3&150&59&3&0&\\
4&133&46&3&0&
\end{array}
\]
These can be reproduced by adapting the existing exact-fraction code: following construction of \(E\), use the following full recurrence.

~~~python
D = {x for x in E if x > 0 and -x in E}
ratio = {abs(x) for x in E} - {1}

def first(w):
    if w == 1:
        return {frozenset({e}) for e in D}
    C = []
    for T in combinations(sorted(E), w-1):
        if all(a/b in E for a,b in combinations(T,2)):
            C.append({1, *(abs(a) for a in T)})
    sets = set()
    for e in D:
        for A in C:
            P = frozenset(e*a for a in A)
            if P <= D:
                sets.add(P)
    return sets

def run(w):
    S = first(w)
    sizes = [len(S)]
    while S:
        nxt = set()
        for state in S:
            for r in ratio:
                P = frozenset(r*x for x in state)
                if P <= D:
                    nxt.add(state | P)
        S = nxt
        sizes.append(len(S))
    return sizes

assert [run(w) for w in (1,3,4)] == [
    [16,76,43,5,0],[150,59,3,0],[133,46,3,0]]
~~~

A single witness covers all three maxima. Use bypass \(2/3\), any positive number of sign blocks, \(\{1,-1,2,-2\}\) as the width-four block, and nonsign blocks \(\{1,4/3\}\), \(\{1,1/6\}\).

For a direct computation, the unscaled absolute products are \(\{1,2,4/3,8/3,1/6,1/3,2/9,4/9\}\). Multiplying by \(3/2\) yields \(\{3/2,3,2,4,1/4,1/2,1/3,2/3\}\subset D\). Shrink the quaternary set to a ternary one for the middle column. Replace the quaternary set by \(\{1,2\}\) for the first column: the sign blocks already provide its negation.

## Golden localization: a closed-form signed shape, not an enumerated bound

Over \(\mathbb Z[\phi,1/2]\), \(\phi^2=\phi+1\), the absolute values in \(E\cap(-E)\) are exactly \(\{\phi^{-3},\phi^{-1},\phi,\phi^3\}\). This follows by closing the five representatives in [Slilaty's Theorem 4.1](https://combinatorialpress.com/article/jcmcc/volume-124/the-p-smooth-and-p-golden-partial-fields.pdf#page=7) under the six fractional-linear symmetries and intersecting with the negatives. The units of the localization are indeed \(\pm2^a\phi^b\): \(\phi\) is a fundamental unit and 2 is inert.

With a sign block, any additional nonsign binary ratio has absolute value \(\phi^{2d}\) since it is a quotient of two absolute states. For \(d\ne0\), the terminal span of all subset sums in exponent coordinates forces \(\sum|d|\le3\). This uses both endpoints, not an average. For the resulting candidates, the only ratios, up to inversion, are the positive \(\phi^2,\phi^6\): \(1-\phi^2=-\phi\) and \(1-\phi^6=-4\phi^3\) are units; \(1\pm\phi^4\) have a prime factor above 3 or 5; and \(1+\phi^2,\ 1+\phi^6\) have a prime factor above 5. Exactly the following shapes survive: up to three \(\phi^2\) steps, or one \(\phi^6\) step on its own. Sufficiency is just placing the subset sums on the four allowed points, starting at \(\phi^{-3}\) after inverting ratios as necessary. The original bypass can be taken as \(\phi^3\) for this normalized construction.

This recovers an actual integral one-dimensional budget from the rank-two golden arithmetic, in contrast to the rational finite multiplication board. It is the sign-pair requirement, not a quotient that forgets signs prematurely, which makes the four-point readout exact.
