# Why 56 is a Nim mex and a nilpotency index for the five simplex ranks

Use the same exponents $D=(2,3,6,18,36)$ as the mixed-simplex representation polynomial and its diagonal leading form. Over characteristic zero, the Jacobian quotient by the partial derivatives of $\sum z_i^{d_i}$ has monomial basis $z^e$ with $0\le e_i\le d_i-2$. Use the integral monomial model with relations $z_i^{d_i-1}=0$ to transport this basis to other coefficient fields. This choice matters in characteristic two, where differentiating the original powers again would kill the even derivatives. [Leading form and its link](../prime_cycle_surfaces_20261207/DIMENSIONS.md) · [Monodromy on the same number of coordinates](MONODROMY.md)

**PROVED for every box.** Given any nonnegative integer caps $c_i$, let a player reduce any one coordinate of $e\in\prod_i[0,c_i]$ by any positive amount. On
$$
    A=\mathbb F_2[z_1,\ldots,z_s]/(z_i^{c_i+1}:1\le i\le s)
$$
let $L$ multiply by $z_1+\cdots+z_s$. The following sets of ordinary integers coincide:
$$
  \{\text{Grundy values of the box positions}\}
      =\{k\ge0:L^k\ne0\}
      =\left\{\sum_i b_i: b_i\le c_i,\ b_i\ge0,\ 
                         \text{their binary supports are pairwise disjoint}\right\}.
$$
They form an initial interval. Thus the smallest absent Grundy value is the nilpotency index, or longest transient Jordan length, of $L$.

Indeed a position has value $e_1\oplus\cdots\oplus e_s$. For every 1-bit of that XOR, keep the bit at exactly one coordinate carrying it and erase all other bits. The new coordinates $b_i$ are submasks of $e_i$, are disjoint in support, and sum to the same integer. Conversely disjoint binary supports give XOR equal to the ordinary sum. By Frobenius,
$$
   (z_1+\cdots+z_s)^k
       =\prod_{j:\,k_j=1}(z_1^{2^j}+\cdots+z_s^{2^j}).
$$
Each assignment of the set bits to coordinates yields a different monomial, and it survives exactly when its exponents fit the box. Multiplication by this polynomial is nonzero exactly when its value on 1 is nonzero. The powers of a nilpotent operator up to its index form an initial interval. In particular the index equals $1+\sum c_i$ exactly when the caps themselves have disjoint binary supports.

For the five ranks the caps are $0,1,4,16,34$. Their binary supports are disjoint, with $34=32+2$. Their sum and XOR are both 55. Thus **all values $0,1,\ldots,55$ occur, 56 is the first missing value, and exactly one Jordan block has length 56**. In fact $L^{55}$ sends $1$ to the top monomial and kills every positive-degree monomial, so its rank is one. The largest position alone attains 55, since attaining the sum of the caps requires equality at every coordinate. Every value below 32 occurs exactly 170 times: the first four coordinates have $1\cdot2\cdot5\cdot17$ possibilities, and their XOR is below 32, so each forces a permissible last coordinate. The number 56 also occurs independently as the first nontrivial common-index shelf $19+37$, which repairs the first three-rank arithmetic hole 61. That shelf and this binary nilpotency index are two constructions on the same rank list. Neither identifies the link with a 56-sphere.

**PROVED + FINITE-EXACT.** Over prime characteristic $p$ replace the binary condition on the $b_i$ by absence of base-$p$ carries. The factorization uses the $p$-power Frobenius and the small multinomial coefficients at each digit, all nonzero modulo $p$. The exact longest block lengths on this same box are

| $p$ | 2 | 3 | 5 | 7 | 11 | 13 | 17 | 19 | 23 | 29 | 31 | $37,41,43,47,53$ | $p\ge59$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Index | 56 | 45 | 50 | 49 | 55 | 52 | 51 | 38 | 46 | 56 | 56 | $p$ | 56 |

For example at 19 only the cap 34 can supply a nineteens digit, so at most $19+18=37$ units of ordinary degree survive; that value is achievable. For $p>55$ the top multinomial coefficient stays nonzero. This multiplication operator raises the ordinary degree. The diagonal cyclic monodromy instead advances all root labels together and has different transient lengths.

## Where 39 and 17 occur in the weighted grades

Take $w_i=36/d_i=(18,12,6,2,1)$ and keep the original positive root labels $e_i+1$. The weighted numerator $j=\sum_i w_i(e_i+1)$ starts at 39. It ends at 141 and averages 90. Its exact multiplicity polynomial is
$$
   t^{39}(1+t^{12})(1+t^6+\cdots+t^{24})
   (1+t^2+\cdots+t^{32})(1+t+\cdots+t^{34}).
$$
These are the integral spectral numerators before the conventional shift by one in the singularity spectrum. The shift would subtract 36 from each numerator.

**PROVED.** The weighted grades of all 5,950 basis states are equinumerous in every residue class of a modulus $r>1$ exactly for $r=5,7,17,35$. Their first moments agree between residue classes exactly for $r=5$ among these four choices; even there their second moments differ. At 5 each class contains 1,190 states and their grade totals are each 107,100.

For uniformity the modulus must divide $5950=2\cdot5^2\cdot7\cdot17$. Even moduli fail since the displayed polynomial is nonzero at $-1$. For every remaining candidate the strides $12,6,2,1$ are units modulo $r$. Evaluation at a primitive $r$th root vanishes exactly when $r$ divides one of the factor lengths $2,5,17,35$. This criterion also kills every nontrivial character of that modulus. Fourier inversion proves the assertion on counts. Applying $t\,d/dt$ weights each coefficient by its grade. A primitive fifth root is a double root, from factor lengths 5 and 35. Primitive roots at 7, 17, 35 are simple. Differentiation and finite Fourier inversion give the stated first and second moment boundaries.

In particular the 17-phase uniform law comes from the 17 allowed exponents of the rank-18 coordinate. The 39 is a weighted starting grade. The 56 is the lifetime of an additive shift. The 61 is the first hole for the original untied arithmetic triple. This gives each number an observable and states which operations transport it. [Exact binary, modular and grade replay](socle.py)

## The entire Grundy histogram is the conjugate Jordan partition

**PROVED.** For every finite heap box in characteristic two and each integer $j\ge0$,
$$
   \#\{e:e_1\oplus\cdots\oplus e_s=j\}
       =\operatorname{rank}L^j-\operatorname{rank}L^{j+1}
       =\#\{\text{Jordan chains of length greater than }j\}.
$$
In particular this nimber histogram is nonincreasing. Its successive differences give the multiplicities of **every** chain length. This is the binary additive Jordan tensor product in the representation ring used by Han and Monsky. Their diagonal hypersurface setting supplies the algebraic context; the following reflection proof gives the whole histogram in game coordinates. [Han, Appendix A, representation ring of nilpotent operators](https://www.math.ens.psl.eu/~benoist/textes/Han.pdf#page=57)

Write $J_n$ for one nilpotent chain of length $n$, $J_0=0$, and send it to the indicator $I_n$ of the integers $0,\ldots,n-1$. Extend this assignment $H$ to direct sums. Its $j$th coefficient is the count of chains longer than $j$. It suffices to show
$$
     H(J_r\otimes J_s)=I_r*_{\oplus} I_s
$$
with the additive operator $x+y$ on the tensor and convolution in the binary group on the right. Repeated application handles arbitrarily many factors.

Fix a power of two $q\ge\max(r,s)$. The tensor $J_q\otimes J_s$ is free of rank $s$ over $A=\mathbb F_2[t]/t^q$ with $t=x+y$: changing variables gives $(t+y)^q=t^q+y^q$ and $y^q=0$. For any $r$, tensor the quotient $J_q\to J_r$ with $J_s$; its kernel is $J_{q-r}\otimes J_s$. If the quotient tensor $J_r\otimes J_s$ has chain lengths $l_1,\ldots,l_b$, the free middle module $A^s$ has kernel $J_q^{\,s-b}\oplus\bigoplus_i J_{q-l_i}$. To see this, lift cyclic generators of the quotient to part of a basis modulo $t$, complete to a basis of $A^s$, and subtract lifts of the remaining images. On a cyclic quotient $A/(t^{l_i})$ the individual kernel has length $q-l_i$.

On the $q$ binary addresses, let $R$ translate by $q-1$ under XOR, reversing their integer order. Since $I_{q-l}=I_q-RI_l$, the kernel calculation gives
$$
 H(J_{q-r}\otimes J_s)=sI_q-RH(J_r\otimes J_s).
$$
XOR convolution has exactly this reflection rule since $I_q*I_s=sI_q$ and translation commutes with convolution. The rule is reversible. Reflect each of $r,s$ that exceeds $q/2$ into $[0,q/2]$, where induction on $q$ gives the result. Smaller supports convolve inside the lower-half subgroup; the base case $q=1$ is immediate. This proves the identity for all lengths, including powers of two.

**Five-rank consequence.** The full binary additive decomposition in dimension 5,950 is
$$
        140J_{32}\ \oplus\ 24J_{48}\ \oplus\ 4J_{52}\ \oplus\ J_{54}\ \oplus\ J_{56}.
$$
The 170 losing positions count the chains. Exactly 30 continue past step 32, six past step 48, two past step 52, and one past step 54. These numbers are read directly from the box's ordinary Nim values. The replay also builds each physical power of multiplication in the graded monomial basis and checks all 57 ranks independently. A square binary board of side eight gives the simpler special case $J_8\otimes J_8=8J_8$, with eight occurrences of each nimber from 0 to 7 under ordinary coordinate reduction.

**PROVED.** In the split representation ring of finite binary nilpotent operators, the full list of invertible virtual classes for this tensor operation is
$$
     \pm\big([J_{j+1}]-[J_j]\big),\qquad j\ge0.
$$
The histogram map sends this difference to the point mass at $j$. It is an integral linear bijection from the split group onto finitely supported integer functions, because the indicators $I_n$ are nested consecutive intervals. Its product is XOR convolution. In a power-of-two group large enough to contain the supports of a unit and its inverse, every Walsh character takes that unit to an integer unit, hence $+1$ or $-1$. Parseval then gives the sum of the squares of its integral coefficients as one, so it is a signed point mass. Conversely these point masses square to the convolution identity. Ordinary Nim addition therefore gives the actual multiplication table of the unsigned difference classes. The differences are formal classes; their invertibility is a statement about the split ring.
