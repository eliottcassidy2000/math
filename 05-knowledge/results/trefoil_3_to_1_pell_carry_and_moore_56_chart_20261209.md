# The 3:1 trefoil clock, its seven-adic carry, and the 56-slot Moore chart

## All positive 3:1 touching square balances form one Pell rail

For shorter length \(k\) and longer length \(3k\), the excess is \(r=2k\), so \(P=3k^2\) in the prior [marked discriminant chart](https://github.com/eliottcassidy2000/math/blob/4ae40f25395f23071c337a92205885576e4fa799/05-knowledge/results/port_gram_tournament_pell_reciprocity_20261209.md). Its equation gives
\[
V^2=k^2(23k^2+1)/3,\qquad 3v^2-23k^2=1,\quad V=kv.
\]
To justify \(v\) integral: \(v=V/k\) is rational, and \(3v^2\) is integral, which forces its denominator to be 1. Put \(X=3v,\ \theta=\sqrt{69}\). Then \(X^2-69k^2=3\). The signed cutoff is \(n=(3k-1\pm v)/2\), with \(v\equiv k+1\pmod2\); the minus sign starts below 1 and only the plus sign gives positive blocks.

The trefoil seed \(k=13,v=36\) is \(z_0=108+13\theta\), and
\[
U=z_0^2/3=7775+936\theta,\qquad N(U)=1.
\]
The entire positive solution set is \(z_0 U^j,\ j\ge0\). Indeed, multiply any solution \(z=X+k\theta>0\) by powers of \(U\) until \(z_0/U\le z<z_0\). Since \(z_0/U=3/z_0\), the normalized solution has \(-13\le k<13\) by \(2k\theta=z-3/z\). Testing the 13 absolute values below 13 in \(X^2=69k^2+3\) gives none; the endpoint \(k=-13\) is \(z_0/U\). Thus there is no untested tail or extra positive orbit. The next \(k\) is 202163, with \(v=559764\); the next ranges are \([178801,785289]\) and \([785290,987452]\).

### Berggren connection and exact separation

With the usual odd-leg-first convention the Berggren child matrix \(A=(1,-2,2;\,2,-1,2;\,2,-2,3)\) takes \((3,4,5)\) to \((5,12,13)\) and stays on the family \((a,(a^2-1)/2,(a^2+1)/2)\) as it increments \(a\) by 2. The winding \((6,7)\), giving \((13,84,85)\), is at \(A^5\) from the root. See [Berggren descent](https://kconrad.math.uconn.edu/blurbs/linmultialg/descentPythag.pdf). The square-determinant rail also insists on \(4k^2-3t^2=1\), to make \(\sqrt{D_r}\) integral. The two Pell conditions intersect only at \(k=13\), as follows.

Set \(x=92k^2,\ y=276ktv\). Then \(x-23=69t^2,\ x+4=12v^2\), and \(y^2=x(x-23)(x+4)\). In \(X'=x-6\) this is \(y^2=X'^3-X'^2-212X'-1020\), exactly [Cremona 552d2](https://github.com/JohnCremona/ecdata/blob/master/intpts/intpts.00000-09999#L2491). Its [rigorously computed integral-point list](https://www.lmfdb.org/knowledge/show/rcs.rigor.ec.q) has \(X'\) in \(\{-10,-8,-6,17,40,44,15542\}\); only \(15542=92\cdot13^2-6\) has the required positive-width shape. Thus this is the **only positive 3:1 balance with square determinant**, independent of which primitive triangle one might have tried to fit. Iterating the 3:1 Pell return preserves block ratio, not the right-triangle interpretation. Berggren's first child is the unique intersection of the rails.

## Invisible returns and the nonzero carry

In the quadratic ring reduced modulo 7, \(\theta^2=69\equiv-1\) and \(U\equiv5+5\theta\) has order eight (its square is \(\theta\)). Direct modular squaring gives
\[
U^8\equiv1+14\theta\pmod{49}.
\]
In the fiber over a fixed mod-7 phase, read the parameter \(h\) in \(1+7h\theta\). One return is translation \(h\mapsto h+2\), not an identity. In particular the phase order modulo 49 is \(8\cdot7=56\), and more generally the order modulo \(7^j\) is \(8\cdot7^{j-1}\). This follows because \((1+7W)^7\equiv1+49W\bmod343\), with \(W\) a unit; induction increases the exact valuation by one. The seed is a unit at 7, so its orbit has this order as well. For several marked return packets reducing to the identity, their normalized first carries add modulo 7. If their sum is nonzero the common fiber turns into one 7-cycle; if it is zero the seven sheets return separately. Nonzero is an exact calculation here, not automatic just from mod-7 closure.

## The Moore/tournament transfer and its limits

On the [old ten-vertex tournament chart for Hoffman–Singleton](https://github.com/eliottcassidy2000/math/tree/95c4e8adcb34f487c5254d4fd473cb45cf7bc54b/05-knowledge/results/collatz48_ogg_carries_hoffs_ten_20261130), the cross-matchings transport a named site by \(x\mapsto x+ij\) from a cell on one side to the other. A base rectangle's voltage is a signed product of the changes in its two coordinates; a nonzero voltage turns a nominal square into a 20-cycle. This is the same loop calculation. For degree 57 use ordered branch transports rather than scalar tournament path counts: carry is measured on a closed walk in the branch board. Relabeling frames conjugates the transported permutation, so the orbit lengths are independent of the chosen starting frame. The [Moore matching formulation](https://www.mdpi.com/2075-1680/15/5/332) forces real triangle and square contacts to have fixed-point-free return; a voltage model must verify every relevant return, not just this chosen one.

The Pell \(56=8\cdot7\) clock has a precise minimum affine dimension over \(\mathbb F_7\). An affine plane cannot contain an affine map of order 56: its order-eight component must have irreducible linear part (otherwise all eigenvalues have order dividing 6), hence a unique affine fixed point. A commuting order-seven component fixes that point, so is linear in the same frame. The irreducible centralizer is \(\mathbb F_{49}^{\times}\), of order 48, and has no element of order 7. But affine dimension three realizes it exactly:
\[
(z,t)\longmapsto(\omega z,t+1),\qquad (z,t)\in\mathbb F_{49}\times\mathbb F_7,\quad |\omega|=8.
\]
The affine addresses split into one 7-cycle and six 56-cycles, \(343=7+6\cdot56\). At infinity, the eight horizontal projective directions split into two four-cycles (since \(\omega^4=-1\)); the other 49 give six eight-cycles and one fixed direction. Thus \(57=2\cdot4+6\cdot8+1\) at infinity, and \(343+57=400\) in the projective board. The eighth power is a nontrivial pure affine translation, which the [previous PG(3,7) 400-coclique model](https://github.com/eliottcassidy2000/math/blob/aa1071ebccbd8e7498f9f559f364ed6176ae9745/05-knowledge/results/micro_macro_descent_atlas_20261205/ALIQUOT-20-PROJECTIVE-400-AND-FERMAT-32.md) already excludes as a symmetry of the Moore matching there. So the clock fits the **local count and geometry**, and simultaneously gives an **obstruction to promoting that precise transport to a global symmetry** in that model. This neither constructs nor rules out the degree-57 Moore graph without the model and symmetry assumptions.
