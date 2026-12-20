# Feedback first helps at three commutation neighbors

[Kaczynski's fixed-horizon exponent theorem](https://github.com/eliottcassidy2000/math/blob/d73d7025a8c219de27fe7bdaf42e5ff730774188/research/gilbreath-optimal-one-bit-neighbor-rate-with-feedback.md) allows feedback but gives no asymptotic rate gain. At the first nontrivial finite horizon, feedback **does** buy a strictly positive gain. In the [quadratic/quartic palette-twin experiment](https://github.com/eliottcassidy2000/math/blob/6f472979e2e232ed7354a14d7597a4faa0646054/research/hadamard-gilbreath-commutation-square-optimal-parity-read.md), for every odd prime p the following is exact:

- With two neighbors, the agreement bit at each site attains full TV, so feedback cannot gain.
- With three neighbors, the best fixed bank uses disagreement at all three. The best adaptive bank asks disagreement at the first two and asks **both pass?** at the last neighbor if and only if both initial reports were disagreements; otherwise it asks disagreement.
- The adaptive improvement in TV is
\[
 \frac{N-1}{N^2}\frac{p(p-1)}{2p^{12}}\,
  8p(p-1)^2(p+1)(p^2-p-1), \qquad N=p^8 .
\]
This is strictly positive. Thus “no exponent gain” is not a finite-sample optimality claim.

## Exact symbolic certificate

After removing the common factor (N−1)p(p−1)/N², use initial signed weights (p,−p−1,1) on dimensions 0,1,2. Put D=p⁴ and a=p². The four raw integer likelihood numerators under x∈{1,p,p²} are (x,a−x,a−x,D−2a+x). A deterministic bit is a subset of these four entries, up to complement; identical middle entries reduce the seven masks to the five bit masks 1,2,3,6,7 (binary least significant bit is 11). Mask 1 is both-pass, mask 6 is disagreement. Any random channel is a concealed random choice of deterministic channels; revealing that choice can only improve TV, so deterministic decision trees suffice.

For a signed weight vector w and a binary channel with success numerators v, the two successors are w⊙v and w⊙(D−v). A leaf scores |Σw|. Add child scores and maximize over the five channels at each adaptive node. For a fixed bank use the same recursion with the chosen action fixed by depth. The final score times the removed factor divided by 2D³ is TV. All comparisons for three neighbors can be done over Z[t] with p=t+3: signs of terminal polynomials and of each winning margin follow just by coefficient signs. The exhaustive fixed-bank scan has 35 unordered banks. The two optimal root-score coefficient lists in ascending t-order are
    adaptive   156288 472864 620352 460392 211168 61232 10952 1104 48
    fixed      154368 467904 615168 457584 210336 61104 10944 1104 48
Their difference factors as displayed. The following small Sage replay makes the nonnegative coefficient tests explicit; it uses no numerical optimizer or finite cutoff in p.

~~~python
from itertools import combinations_with_replacement
R = PolynomialRing(ZZ, "t"); t = R.gen()
p = t+3; D = p**4; a = p**2
ms = (1,2,3,6,7); w0 = (p,-p-1,R(1))
raw = [(x,a-x,a-x,D-2*a+x) for x in (R(1),p,a)]
v = {m: tuple(sum(row[i] for i in range(4) if m>>i&1)
              for row in raw) for m in ms}
def nonneg(f): return all(c>=0 for c in R(f).list())
def leaf(w):
    h = sum(w)
    if nonneg(h): return h
    assert nonneg(-h)
    return -h
def descend(w,m,fn):
    return sum(fn(tuple(x*y for x,y in zip(w,C)))
               for C in (v[m],tuple(D-y for y in v[m])))
def fixed(w,seq):
    return leaf(w) if not seq else descend(w,seq[0],lambda z:fixed(z,seq[1:]))
def planned(w,h=""):
    if len(h)==3: return leaf(w)
    m=1 if h=="yy" else 6
    return planned(tuple(x*y for x,y in zip(w,v[m])),h+"y")+planned(
        tuple(x*(D-y) for x,y in zip(w,v[m])),h+"n")
def best(w,k):
    if not k: return leaf(w)
    xs=[descend(w,m,lambda z:best(z,k-1)) for m in ms]
    winners=[x for x in xs if all(nonneg(x-y) for y in xs)]
    assert winners
    return winners[0]
F=fixed(w0,(6,6,6)); A=planned(w0)
assert all(nonneg(F-fixed(w0,u)) for u in combinations_with_replacement(ms,3))
assert A==best(w0,3)
assert A-F==8*p*(p-1)**2*(p+1)*(p*p-p-1)
~~~

The [two-neighbor parity read](https://github.com/eliottcassidy2000/math/blob/6f472979e2e232ed7354a14d7597a4faa0646054/research/hadamard-gilbreath-commutation-square-optimal-parity-read.md) remains exact at its own horizon. The [many-neighbor Chernoff bottleneck](https://github.com/eliottcassidy2000/math/blob/21bd9d1d3e497b284fd2d3879f079757753c0017/research/euler-gilbreath-commutation-neighbor-chernoff-loss.md) selects a different fixed compression. This finite exception is like the [S4 adaptive endgame](https://github.com/eliottcassidy2000/math/blob/fa731cac41a8d4760482a13bf124f749078a1063/research/heraclitus-gilbreath-s4-ring-optimal-adaptive-refinement.md) in that a specific marked preliminary transcript changes what is worth reading. The comparison concerns the random group model, not actual prime adjacency.
