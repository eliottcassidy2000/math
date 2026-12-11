# Moving translated clocks: when collided branch points force a sign obstruction

[Euler's translated-clock result](https://app.slack.com/archives/C0CR5PHT4LR/p1797018749949289) allows any fixed rational bank eventually, because its branch places are distinct at sufficiently large primes. Translations chosen *in the field* can collide forever. Their exact quadratic obstruction is a signed graph. In particular there are moving **three-input** banks with no solutions at infinitely many primes, even before the odd-order tests.

## The marks and what is being classified

Let p be odd, B a set of s distinct elements of F_p, x the shared input, and eps_b the prescribed split/nonsplit sign. For z=x+b put D(z)=-2z^2-1 and N(z)=z^2+1. Delete x at which any of z,D(z),N(z) vanishes. The marked quadratic problem asks for

    chi(z)=-1,
    chi(D(z))=eps_b,
    chi(N(z))=-eps_b chi(-2) if (p-eps_b)/2 is even.

These are the **exact** quadratic shadows of requiring primitive inputs and maximal clock half-orders, not just ad hoc necessary conditions. To see the clock condition, put w=(z^2+sqrt(D))/(z^2+1) in the split or norm-one torus. Its order group has size 2h=p-eps_b. The 2-part of ord(w^2) is maximal in h iff w is a nonsquare when h is even, and is unconstrained if h is odd. The identity

    w+w^(-1)-2 = -2/N(z)

gives chi(N(z))=eps_b chi(-2) w^h. In the split torus use (1-w)^2/w=w+w^(-1)-2. In the nonsplit torus use (1-w)^(p-1)=-w^(-1) in the same identity, obtaining the minus sign. The deleted values make these reads well-defined.

## A complete graph test and a uniform count

Factor each marked polynomial into monic irreducibles and remove its leading constant from its assigned sign. Use one unknown sign per irreducible. Each split quadratic gives an edge between its two rational roots, labeled by the required sign product; each input z gives an anchored vertex with sign -1. Each irreducible quadratic is private: its center and squared radius distinguish it from every other marked irreducible in the bank. Thus there is no additional dependency from those quadratics. A sign assignment exists iff every signed cycle has positive product and every path between anchored vertices has the prescribed endpoint product. Equivalently connect anchors to a ground sign +1, adding an edge of their assigned sign, and require the augmented signed graph to be balanced.

In algebraic form, let r be the F_2 rank of the square-class rows, with one coordinate per monic irreducible factor parity. If the target signs violate a row relation, the solution count is exactly zero at every p. Otherwise the solution count equals

    p / 2^r + O(s sqrt(p)),

with an absolute constant, uniformly even when the shifts depend on p. Choose r independent rows; on undeleted inputs they imply the others. Expand their r indicator factors. The empty product gives the main term; every nonempty product is nonsquare up to a constant, and its squarefree part has at most 5s geometric roots. Apply the [quadratic Weil bound](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf) after removing even powers; any terms changed by the removed roots or the deleted inputs cost O(s). The normalized character expansion bounds the total error by the same O(s sqrt(p)). Thus a consistent bank is guaranteed a witness, for example, whenever r <= (1/2-delta) log_2 p for fixed delta>0 and s grows at most logarithmically. This says nothing about odd factors of the exact orders.

## Two permanent three-input obstructions

* For p=1 mod 8 choose i^2=-1 and B={0,i,-i}. If all three inputs are primitive, chi(N(x))=chi(x+i)chi(x-i)=+1. But prescribing the split clock at b=0 makes h even and requires chi(N(x))=-chi(-2)=-1. No solution. This obstruction uses the clock parity, not merely the discriminant sign.
* For chi(-2)=+1 (p=1 or 3 mod 8), choose j^2=-1/2 and B={0,j,-j}. If all three inputs are primitive, the center is forced split: chi(D(x))=chi(-2)chi(x+j)chi(x-j)=+1. Prescribing the nonsplit center makes it impossible even without any clock order test.

Both banks move with p, so neither conflicts with the fixed-rational-shift theorem. The signed graph is also a switching ledger in the tournament dictionary: its edge labels are vertex sign products, and cycles, rather than the number of positive labels, are the invariants. This does not identify the arithmetic bank with an unmarked tournament.

Replay: 2,700 carrier jobs and 253,500 input trials through p=199, including injected collisions from both examples. There were 929 dependent row banks and 624 inconsistent sign requests, all with zero witnesses. A separate direct exponentiation check confirmed the torus sign identity on 37,516 eligible clock evaluations.
