# Seven octahedral summands for both families at every exponent

**PROVED with an exhaustive finite step.** For each integer \(k\ge0\) and each \(c\in\{1,7\}\), the integer \(N=c(2^k+1)\) is a sum of at most seven positive octahedral numbers \(O(x)=(2x^3+x)/3\). For \(120\le k\le1{,}400{,}000\) the construction gives exactly seven positive terms. Independently, the first family has a short proof by periodic charts, and the second has a six-term construction when \(k\equiv3\pmod6\). [Periodic charts](DYADIC.md) · [Six-term construction](UPPER.md)

For \(0\le k<120\) the larger height is below the certified inclusive seven-term endpoint. For \(k>1{,}400{,}000\), the inequality \(\log 2>0.69\) implies \(N>\exp(964520)\), so the universal upper theorem applies. It remains to bridge **every** exponent between these two bounds. [Lower certificate](LOWER.md) · [Upper theorem](UPPER.md)

## What a single certificate proves

Choose \(T=q2^a\), with \((q,6)=1\), and a positive singleton \(u\). Test the residual
\[
 m=\frac{N-O(u)-4T^3-2T}{4T}.
\]
If \(m\) is an integer with \(0<m<T^2\) outside the set \(4^j(8b+7)\), Legendre's three-square theorem yields \(m=x^2+y^2+z^2\). The six indices \(T\pm x,T\pm y,T\pm z\) are positive. The identity \(O(T+x)+O(T-x)=2O(T)+4Tx^2\), and \(6O(T)=4T^3+2T\), give the seven summands including \(O(u)\). A representation can be recovered by enumerating two coordinates and testing the third for squareness.

## How to check a million exponents with small integers

Let \(r\) be the unique 2-adic solution to \(2r^3+r=3c\). The map is the identity modulo 2 and its derivative is odd, so the root lifts uniquely. The separate root generator certifies the entire binary prefix by substituting it into this polynomial. For a trial \(k=3a+R\), take \(a\ge20\), \(4q^3<c2^R<10q^3\), and set
\[
 s=r\bmod 2^a,\qquad w=(r-s)/2^a,\qquad u=s+v2^a.
\]
Here \(s\) is the least nonnegative residue and \(w\) is a 2-adic integer. Choose \(0\le v<4q\) with \(v\equiv w+2\pmod4\) and \(O(u)\equiv N\pmod q\). Since \(r\) is odd, \(u>0\). The latter condition checks divisibility of the residual numerator by \(q\). Writing \(D=(6r^2+1)/3\), an odd 2-adic unit, gives
\[
 4q m\equiv-D(v-w)-2q\pmod {2^{14}}.
\]
This polynomial expansion is an identity for the numerator divided by \(2^a\) before we know \(m\) is integral: the remaining Taylor coefficients have a factor \(2^a\), and the target term has \(2^{k-a}\). Both vanish modulo \(2^{14}\). Our residue for \(v\) makes the right-hand side zero modulo 4. Together the two divisibilities give integrality. Dividing the right-hand side by four and multiplying by \(q^{-1}\) gives \(m\bmod 2^{12}\). Strip factors of four while at least three bits remain. Accept only if a sufficiently determined low octal digit excludes 7.

For the real bounds put \(y=u/2^a\), \(d=256v+\lfloor256s/2^a\rfloor\). Then \(d/256\le y<(d+1)/256\). The checker requires both
\[
 3c2^R-12q^3-2((d+1)/256)^3\ge1,\qquad
 24q^3+2(d/256)^3-3c2^R\ge1 .
\]
Multiplication of the defining equation for \(m\) by \(3/2^{3a}\) shows that the omitted signed correction has magnitude at most \((6q+y)2^{-2a}+3c2^{-3a}<1\) for \(q\le701\), \(y<4q\), \(a\ge20\). The unit margins therefore certify \(0<m<T^2\).

For each odd \(q\) coprime to 6, precompute all inverse images of \(O\bmod q\). This works for composite moduli as well. To obtain \(u\bmod q\) without storing enormous integers for every exponent, stream \(b_a=(r\bmod2^a)2^{-a}\pmod q\) using \(b_{a+1}=(b_a+\operatorname{bit}_a(r))/2\pmod q\), alongside the two powers \(2^{\pm a}\bmod q\). Each accepted exponent has thereby passed both the modular and the strict size tests. The archimedean comparisons use exact integer arithmetic after multiplying by \(256^3\).

| Multiplier | Exponents tested, inclusive | Certified | Missing | Last modulus that added a height |
| ---: | --- | ---: | ---: | ---: |
| 1 | 120 through 1,400,000 | 1,399,881 | 0 | 653 |
| 7 | 120 through 1,400,000 | 1,399,881 | 0 | 503 |

To reproduce from this directory, use a C++17 compiler supporting 128-bit integer intermediates. Python's standard integer type suffices; installing gmpy2 is optional.

```sh
clang++ -O2 -std=c++17 dyadic_ports.cpp -o /tmp/pollock-ports
for c in 1 7; do
    python3 -B dyadic_root.py "$c" 1400000 "/tmp/ports-root-$c"
    /tmp/pollock-ports "$c" 1400000 701 "/tmp/ports-root-$c" "/tmp/ports-sample-$c"
    python3 -B port_samples.py "$c" 1400000 "/tmp/ports-root-$c" "/tmp/ports-sample-$c"
done
```

The last command reconstructs the integer \(u,T,N,m\) in full for 87 deterministic exponents per family, including both ends and interior powers of two. These are independent arithmetic checks on the compressed implementation. Exhaustion of the interval comes from the complete bitset of passing exponents. [Root generator](dyadic_root.py) · [Exponent checker](dyadic_ports.cpp) · [Direct replay](port_samples.py)
