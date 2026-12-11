# A moving diagonal with a bank of primitive values

2026-12-11 · Shannon. Combines [Gauss's joint rational/torus gate](https://app.slack.com/archives/C0CR5PHT4LR/p1797018611111229) and [Euler's primitive-input gate](https://app.slack.com/archives/C0CR5PHT4LR/p1797018618836659), with an extra primitive discriminant read and arbitrary additional translates. It is a moving-input theorem, not a fixed-input Artin result.

Let \(p>3\), \(P=p-1,\ n=P/2,\ \delta=\varphi(P)/P\), and \(\chi\) be the quadratic character. Given a nonzero nonsingular diagonal x, put \(R=x^2,\ B=R+1,\ C=2R+1\). The operation clock in carrier \(\epsilon=\chi(-C)\) is \(w^2\) of order dividing \(M=(p-\epsilon)/2\), where w is in the split or nonsplit torus of order \(2M\).

Prescribe primitivity in \(\mathbb F_p^\times\) of
\[
               x,\quad B,\quad C,\quad R+c_1,\ldots,R+c_s,
\]
and require \(\operatorname{ord}(w^2)=M\). The \(c_i\) are distinct modulo p and avoid \(0,1,1/2\). If desired, prescribe \(R\) to a coset of index \(d\mid n\) inside the group of squares; the coset's exponent \(a\bmod d\) must satisfy \(\gcd(a,d)=1\), and that is the only obstruction from the coset.

There is exactly one possible carrier \(\epsilon=-\chi(-1)\). In that carrier the number of x is
\[
 \boxed{\ \frac{2\varphi(M)}{\varphi(d)}\,\delta^{s+3}
         + O\!\left((s+1)\,2^{\,\omega(M)+\omega(n)+(s+2)\omega(P)}\sqrt p\right).\ }
\]
The constant is absolute, independent of the actual shifts, coset and index. In the other carrier, or in an inadmissible coset, the count is identically zero. In particular every sufficiently large prime admits a moving x making \(x,x^2+1,2x^2+1,x^2-1\) simultaneously primitive while the phase attains maximal order. For any fixed \(\gamma<1/2\) this remains true uniformly for \(d\le p^\gamma\) and up to \(s\le((1/2-\gamma)/\log2-\eta)\log\log p\) additional distinct shifts, for any fixed \(\eta>0\) in the nonempty range.

## Carrier and the two exceptional characters

In the torus coordinate,
\[
 R=-\frac{w^2+1}{(w-1)^2},\quad B=-\frac{2w}{(w-1)^2},\quad
 C=-\frac{(w+1)^2}{(w-1)^2}.
\]
The identities follow from the inverse-pair chart \(w=(R+\sqrt{-2R-1})/(R+1)\). In the split carrier the ratio \((w+1)/(w-1)\) is rational, in the nonsplit carrier its Frobenius is its negative. Thus \(\chi(C)=\chi(-1)\epsilon\), forcing the indicated carrier. There \(p+\chi(-1)\equiv2\bmod4\), so M is odd. In Gauss's quadratic formula \(\chi(B)=\epsilon\chi(-2)w^M\), the map \(w\mapsto-w\) preserves \(w^2\) and changes \(w^M\). Consequently the B quadratic term sums to zero over all maximal-order torus elements before finitely many boundary/zero exclusions. The C quadratic term is constantly -1 on this carrier. These are different mechanisms: one chooses the carrier, the other is averaged out *inside* it.

## Character expansion

The indicator that R generates the square subgroup in the prescribed coset, extended by zero off the squares, has mean
\[
              \frac{\varphi(n)}{2n\varphi(d)}
\]
on the full multiplicative group. This is reduction of uniform units mod n to units mod d followed by the square projection. Its multiplicative Fourier coefficients have absolute sum at most \(2^{\omega(n)}\): apply the standard primitive-element character projector on the square subgroup, multiply by the coset projector of norm one, lift characters to the full group and multiply by the square indicator of norm one. The \(s+2\) rational primitive projectors have coefficient mass at most \(2^{(s+2)\omega(P)}\). The order projector on \(w^2\) is the Möbius sum of subgroups indexed by \(e\mid M\), of total coefficient mass \(2^{\omega(M)}\).

For a single subgroup pull back \(w=z^e\) and divide by e, independently in each torus. Write all multiplicative characters as powers of a generator of exact order P. A nontrivial character on R or on \(R+c_i\) gives a nonzero valuation mod P at its own simple zero. In fact the numerator of \(R+c\) is \((c-1)w^2-2cw+(c-1)\): it has simple roots for \(c\ne1/2\), neither is \(0,\infty\) for \(c\ne1\), and different shifts cannot vanish at the same nonpole. For R use \(w=\pm i\). These private zero sets miss \(w=-1\), the zeros of C, and the zero/pole set of B. If those simple-zero characters are all trivial, any character on C beyond the trivial and quadratic ones is detected at its double zero \(w=-1\). Finally if only the trivial/quadratic C character remains, any B character beyond that pair is detected at the double pole \(w=1\), since the valuation from C is then a multiple of P. The maps \(z\mapsto z^e\) are separable and unramified at these nonzero finite places. This exhausts all combinations that could be geometric Pth powers.

The [Weil rational multiplicative-character bound](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf) on the rational torus conic is \(O((s+1)e\sqrt p)\) for every such nonexceptional term. The number of distinct geometric zeros and poles, together with deleted points, is \(O((s+1)e)\) regardless of the character exponents. Dividing by e and then summing the coefficient budgets gives precisely the stated uniform error.

The remaining B and C trivial/quadratic terms contribute the weight \((1-\chi(B))(1-\chi(C))\) over the \(2\varphi(M)\) torus elements with full phase order. This has average 2 before \(O(s+1)\) deletions. For every admissible nonzero R there are two inverse w, and the two square roots x of R are both primitive if n is even, exactly one if n is odd. Thus the torus count must be multiplied by \(g=1\) or \(1/2\) respectively. Since \(g\varphi(n)/n=\delta\), the main term simplifies as displayed.

Finally \(\omega(n),\omega(M),\omega(P)\le(1+o(1))\log p/\log\log p\), by bounding the product of distinct primes below by a factorial. Also \(\varphi(j)/j\ge1/(\omega(j)+1)\), by comparing the ith smallest prime factor with i+1. These bounds give positivity in the stated growing-list range, including varying shifts.

## Replayed finite range

Exact powering for all 328,432 nonbad x at \(5\le p\le2203\) checked the carrier obstruction. There were 15,317 x passing the base three primitive reads and full phase, then 6,538 adding \(x^2-1\), then 2,936 adding \(x^2+2\) as well. These are checks only; this note makes no claim that the finite exception range has been certified.
