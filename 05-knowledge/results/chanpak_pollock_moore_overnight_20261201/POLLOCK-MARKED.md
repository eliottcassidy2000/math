# Prescribing Pollock residues while retaining bounded-edit cost

The [five-site theorem](POLLOCK.md) supplies disjoint positive five-lists \(X,Y\) of equal first and second moments and gap \(h\), with all indices \(O(\sqrt h)\). The construction has \(\sum X_i\) even after any even shared shift (the initial translation must be chosen **even**, by rounding the minimum shift up by at most one).

## Powers of 2 and 3 with an absolute height bound

Given \(m=2^r3^s\) and any \(a\bmod m\), the lower tetrahedral sum can be made congruent to \(a\), with gap still exactly \(h\), all ten indices distinct, and lower height \(O((\sqrt h+m)^3)\). In particular, uniformly when \(m\le\sqrt h\) this retains the optimal \(O(h^{3/2})\) exponent for bounded edits.

For a common further shift \(t\), the change under a step \(\Delta\) in the lower height is
\[
 \frac{\Delta}{6}\sum_{i=1}^5(3(X_i+t)^2+3(X_i+t)\Delta+\Delta^2-1).
\]
For even \(t\), the sum in parentheses is odd when \(\Delta=2^{j+1}\): reduce modulo 2 and use the even sum of the indices. Thus a step \(2^{j+1}\) toggles precisely the next bit while preserving the preceding \(j\) bits. For every \(t\) a step \(3^{j+1}\) changes the next trit by a unit (the sum is \(-5\bmod3\)); all three choices of the step multiplier give the three residues. Both inductions start at \(j=0\). The periods \(2^{r+1}\) and \(3^{s+1}\) for their respective residues follow from the same polynomial difference formula. CRT gives a nonnegative \(t=O(m)\), still even. Common translation preserves both moment equalities and the cubic gap. In particular this result prescribes a residue **and** a gap, but not an exact lower height.

## A finite bank through the first 25 primes

In fact the same absolute estimate holds for **every integer \(m\) whose prime factors are among the first 25 primes (up to 97)**. This requires two charts; a pure translation of the original bounded-edit chart would not justify the additional primes.

**Chart A (conjugate a trace \(-1\) matrix).** Put
\[
 X=(a,x-a-1,y-a-1,x+y-a,1),\qquad Y=X+(1,1,1,-1,-2).
\]
The two moments match identically, and \(\sum F(Y_i)-\sum F(X_i)=a(a+1)-xy\). Start with \(a=\lfloor\sqrt h\rfloor,\ x=1,\ y=a(a+1)-h\); all entries of \(M=\begin{pmatrix}a&x\\-y&-a-1\end{pmatrix}\) are \(O(\sqrt h)\) and \(\det M=-h\).

At each prime \(p=5,\ldots,97\), the finite replay checks, for every \(h,r\bmod p\) except \((p,h,r)=(5,0,2),(5,0,3)\), that there are \(a,x,t\bmod p\) with \(x\) a nonzero square, \(y=(a(a+1)-h)/x\), \(\sum F(X_i+t)=r\bmod p\), and nonzero derivative in \(t\). The target matrix is \(\mathrm{SL}_2(\mathbb F_p)\)-conjugate to the initial matrix: the basis \((M e_2,e_2)\) has determinant \(x\); scaling both vectors by a square root of \(x^{-1}\) normalizes it to determinant one. The matrix in that basis depends only on trace and determinant, since \(M^2=-M+hI\).

Every tuple of local conjugators, one per bank prime, lifts to \(\mathrm{SL}_2(\mathbb Z)\). For example, the elementary unipotent matrices generate each local \(\mathrm{SL}_2\) by row operations; lift each elementary operation using CRT to make it the identity at all other bank primes. Choose one integer lift for each of the finitely many tuples: their sizes are bounded independently of \(h,m\). Conjugating globally keeps the gap exact and all sizes \(O(\sqrt h)\).

To eliminate equalities among the ten indices without changing any of these local addresses, apply an integer upper shear, with parameter \(w\) divisible by the fixed product of the bank primes. Its new \(x\) is \(x-(2a+1)w+yw^2\), a nonconstant polynomial over the integers. Choose \(w\) among boundedly many such multiples so that \(x\ne0\) and all collisions involving only \(x\) are avoided. Then use a lower shear with parameter \(z\) also divisible by the product. It fixes \(x\), changes \(a\) to \(a-xz\), and changes \(y\) to \(y-(2a+1)z+xz^2\). Every remaining collision is a nonzero polynomial in \(z\) of degree at most two: across the ten affine forms different coefficients of \(y\) give a nonzero quadratic term; otherwise distinct coefficients of \(a\) give a nonzero linear term. Again boundedly many candidates suffice. Distinct constant forms never collide. This preserves the \(O(\sqrt h)\) size and the modular data.

**Chart B (the missing two cases at 5).** If \(5\mid m\), \(h=0\bmod5\), and the target residue is 2 or 3 mod 5, use
\[
 X=(-2a-c-3,\ 2a-2,\ a+2c-1,\ 2a+3c+1,\ 0),
 \quad Y=X+(1,1,2,-1,-3),\quad c=h-3a^2-a .
\]
The common first two moments follow by expanding against the displacement vector; the gap is \(3a^2+a+c=h\). The finite replay checks that varying \((a,t)\bmod p\) gives regular images for both exceptional residues at 5 and every residue at every bank prime from 7 through 97. Choose \(a\) by CRT modulo the fixed product of these primes, nearest \(\sqrt{h/3}\). Then \(|a|,|c|=O(\sqrt h)\), with an absolute constant depending on the fixed bank. Substitute \(c=h-3a^2-a\) into any equality of two list entries: the ten distinct affine forms give nonzero polynomials of degree at most two. At most 90 forbidden values of \(a\) are removed by bumping in steps of the fixed period. This retains the size bound.

In both charts first choose the common shift parity so that the shifted lower index sum is even. The local proof at 2 and 3 above then applies, taking even steps at 2. At the other primes use the regular roots in the finite bank and ordinary simple-root lifting (the denominator 6 is invertible). CRT combines the shift conditions with period \(O(m)\); a representative within that period above the positivity threshold gives \(H=O((\sqrt h+m)^3)\). The finite bank is fixed rather than growing with the problem input; this theorem does not give a uniform bound as more primes are added.

## Two normalized overlaps with a genuinely marked tournament flip

Write \(F(i)=(i^3-i)/6\). In the [marked route](CHAN-PAK.md) the middle and upper counts are \(77\cdot2^k+21\) and \(80\cdot2^k+23\) on the two sides of a fixed physical reversal. With \(H=2N+1\), the following are **absolute** matches and preserve the first two moments.

| \(k\) | Tournament counts | Five lower indices | Five upper indices | Common (sum, square sum) |
|---:|---|---|---|---|
| 8 | 19733 → 20503 | 11,12,23,27,29 | 12,16,18,22,34 | (102,2364) |
| 14 | 1261589 → 1310743 | 41,69,100,103,109 | 60,68,72,90,132 | (422,38932) |

The second trade uses ten distinct positive indices. These are two certified examples, not a claim of infinitely many matches or a minimum. A smaller unit-gap example uses the [four-state \(95\to97\) switch](../chanpak_7_23_49_four_state_20261201/README.md): the normalized \(47,48\) have lists \((1,3,3,3,6)\) and \((2,2,2,4,6)\) with common moments \((16,64)\). It uses one zero summand, \(F(1)=0\).

Run **node pollock-marked-replay.js** for exact arithmetic and local lifting tests.


## First unit-gap matches

An exhaustive five-index check below \(N=32\) gives the following sharp minima for unit gap with common moments. Zeros are allowed in the first row only. They are synchronized with actual marked tournament flips: reverse \(\{0,4\}\) from the displayed outgoing rows.

| Minimum normalized pair | Five lower indices | Five upper indices | Tournament flip | Outgoing masks at the lower count |
|---|---|---|---|---|
| \(12\to13\), allowing zero | \(1,1,3,3,3\) | \(1,2,2,2,4\) | \(25\to27\) | \(50,124,121,113,96,64,1\) |
| \(32\to33\), all positive | \(2,2,4,4,4\) | \(2,3,3,3,5\) | \(65\to67\) | \(86,20,120,115,96,67,2\) |

For minimality any index greater than 6 would already exceed all candidate heights. The replay enumerates sorted multisets of length five and checks the specified tournament transitions by ordinary path DP.
