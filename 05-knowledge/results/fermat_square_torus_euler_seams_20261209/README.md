# Why Euler's little fourth-power seam occurs only once on the Fermat ladder

Euler's certificate \(641=5\cdot2^7+1=5^4+2^4\) is the first nontrivial Gaussian subtorus in the [earlier F5 circle split](../fermat_dyadic_triangle_bands_petersen_spin_20261209/README.md). The following pins down how special that seam is. It is not a theorem that there are only five Fermat primes.

## Classification of all mixed even-power Euler certificates

Take integers a odd with \(a>1\), \(s,r\ge1\), and even \(D\ge2\). Demand
\[
 m=a2^r+1=a^D+2^{Ds}.
\tag{E}
\]
These are the two simultaneous readings in Euler's proof; the right side is the square-grid norm of the primitive vector \((a^{D/2},2^{Ds/2})\). The complete classification is:

| D | s | a | r |
|---:|:---:|:---:|:---:|
| 2 | any \(s\ge1\) | \(2^{2s}-1\) | \(2s\) |
| 2 | any \(s\ge2\) | \(2^s\pm1\) | \(s+1\) |
| 4 | 1 | 3 | 5 |
| 4 | 1 | 5 | 7 |

In particular 97 and 641 are the only mixed fourth-power examples; no exponent \(D\ge6\) even supports the exact recipe.

**Proof for \(D\ge4\).** Let \(j=v_2(D)\). Since \(a\) is odd, the 2-adic valuation of \(a^D-1\) equals \(v_2(a-1)+v_2(a+1)+j-1\). One neighbor contributes exactly one, so the other contributes the valuation minus j. If \(r<Ds\), equation (E) forces \(v_2(a^D-1)=r\), and hence \(r\ge j+2\) and \(a\ge2^{r-j}-1\). But (E) also forces \(a^{D-1}<2^r\). At \(r=j+2\) already \(3^{D-1}>2^{j+2}\) for even \(D\ge4\), and each further increment doubles the lower bound inside the power by more than two. This is impossible.

If \(r=Ds\), cancellation of \(a-1\) demands \(1+a+\cdots+a^{D-1}=2^{Ds}\). For \(4\mid D\) it is divisible by \(a^2+1\), which has valuation one at 2 and is greater than 2. If \(D=2d\) with odd \(d>1\), the geometric sum instead has the odd factor \(1+a^2+\cdots+a^{2(d-1)}>1\). This too is impossible.

If \(r>Ds\), the same valuation formula forces \(a\equiv\pm1\bmod L\), with \(L=2^{Ds-j}\), and reducing (E) mod a gives \(a\mid 2^{Ds}-1=2^jL-1\). Write \(b=(2^jL-1)/a\). The lower bound \(a\ge L-1\) gives \(b\le 2^j+(2^j-1)/(L-1)\). Whenever \(L>2^j+1\), this means \(b\le2^j\). Reducing \(ab=-1\bmod L\) gives \(b\equiv\pm1\bmod L\), so \(b=1\). But \(a=2^{Ds}-1\) has too high a valuation of \(a^D-1\). This excludes all cases except \(D=4,s=1\). There \(a\mid15\) and direct substitution gives precisely the two displayed values.

**Proof for \(D=2\).** If \(r=2s\), divide by \(a-1\) to get \(a+1=2^{2s}\). For \(r<2s\), the valuation is \(r\ge3\), so \(a\equiv\pm1\bmod 2^{r-1}\) and \(a<2^r\). The only candidates with this valuation are \(a=2^{r-1}\pm1\); (E) then reduces to \(2^{2s}=2^{2(r-1)}\). If \(r>2s\), the valuation of \(a^2-1\) is \(2s\), which forces \(s\ge2\), \(a\equiv\pm1\bmod L\) for \(L=2^{2s-1}\), and \(a\mid2L-1\). The cofactor is then odd and \(<3\), so \(a=2L-1\), again with valuation too high.

## Only one of the norms is actually a Fermat quotient

In (E) raise \(a2^r\equiv-1\bmod m\) to D. It follows that
\[
 2^{D(r+s)}\equiv-1\pmod m.
\]
If \(m\) divides any Fermat number \(F_n=2^{2^n}+1\), the order of 2 modulo m must be \(2^{n+1}\), even when m is composite. Thus \(n=v_2(D(r+s))\). For the square family \(r=s+1\), this gives \(n=1\) and \(m>5\); for \(r=2s\) it gives \(2^n\le2s\) but \(m>2^{2s}+1\). The norm 97 forces \(n=3\) but is not a divisor of 257. The norm 641 forces \(n=5\), and its exponent is literally \(4(7+1)=32\). So **641 is the only Fermat divisor produced by the whole exact Euler template (E)**, not merely the first instance in a small search.

This explains a subtle restriction: increasing the even exponent or the dyadic leg of Euler's certificate cannot produce a later obstruction. A new route must drop at least one of the two marked equalities. The [square-grid cover note](TORUS_COVERS.md) explains where to look in a larger geometry without requiring this rare simultaneous pair of readings.
