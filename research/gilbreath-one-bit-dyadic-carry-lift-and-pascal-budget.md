# Gilbreath's next sheet needs only half-modulus sign colors

[Euler's weighted Pascal carrier](https://app.slack.com/archives/C0CR5PHT4LR/p1797298929348339) prices each negative part at just the precision that can reach the tip. If the entire previous sheet is already known, there is a stronger rule: **only half-modulus cells can contribute any new comparisons at all**, and each needs just one sign bit. The same local rule works on any nonnegative integer tape, including half-gaps of odd primes.

## Exact level-by-level lift

Write \(Q=2q=2^r\), \(r\ge2\), and let \(z\) be left parent minus right parent. From the sheet modulo \(q\) we know \(l=z\bmod q\) and \(c=|z|\bmod q\). The step modulo \(Q\) is the signed parent difference plus twice the negative part.

- If \(l\notin\{0,q/2\}\), then \(l\) and \(-l\) differ modulo \(q\). The known child \(c\) identifies the sign of \(z\), so the correction \(2\max(-z,0)\bmod Q\) is already known: zero for the positive sign, \(-2l\) for the negative sign.
- If \(l=0\), the correction vanishes modulo \(Q\) under either sign.
- If \(l=q/2\), the correction is exactly \(q\,\mathbf 1_{z<0}\bmod Q\). These and only these cells require the extra sign color in this local decoder.

Thus the entire next sheet is obtained from the lifted top row and a single binary source on the visible half-modulus cells. For two tapes with the same old sheet, the difference between their lifted cells, divided by \(q\) modulo two, follows the inhomogeneous Rule 90 recurrence: XOR the two parent differences and the difference of the two source bits. A tip sees only those half-modulus bits whose Pascal weight is odd. A depth-\(t\) tip weights a level-\(u\), column-\(j\) source by \(\binom{t-u}{j}\bmod2\) for levels \(1\le u\le t\).

**The prime example.** Euler's two real windows have old sheets equal modulo 4 and top rows equal modulo 8. Exactly three eligible sign colors differ: \((u,j)=(1,1),(1,2),(2,0)\) with columns zero-based. The first two cancel at the tip (both weights odd); the third raises the second tip by four modulo eight. This locates the ambiguity in one net carry; it is not an example on the wall anchored at 2.

## Exact potential carry budget

At a depth \(t=2^m\), all Pascal rows \(n=t-u\) range from \(0\) to \(2^m-1\). With \(c_m(v)=\#\{(n,j):0\le j\le n<2^m,\ v_2\binom n j=v\}\), the polynomial \(\sum_v c_m(v)X^v\) is the \((0,0)\) entry of
\[
\begin{pmatrix}3&X\\1&3X\end{pmatrix}^{m}.
\]
Add \(j\) and \(n-j\) in binary. For incoming carry 0 the four bit pairs yield three zero carries and one carry 1; incoming carry 1 yields one zero and three carries 1. The ending carry must vanish because \(n<2^m\). The factorial valuation identity equates the number of carries with \(v_2\binom n j\). More explicitly,
\[
c_m(0)=3^m,\qquad
c_m(v)=\sum_{\ell\ge1}\binom{v-1}{\ell-1}\binom{m-v}{\ell}\,3^{m-2\ell}\quad(v\ge1),
\]
by splitting the \(v\) output carries into \(\ell\) runs and placing them among zero outputs, with the last output zero.

For the incremental lift from an old sheet, only the \(3^m\) odd-coefficient sites can even be candidates, and then only those at the visible half modulus. If **no** old sheet is supplied and one directly uses the weighted negative parts, the total number of individual bits in that sufficient weighted read is exactly \(\sum_{v=0}^{r-2}(r-1-v)c_m(v)\). These are format sizes, not assertions of independent carry bits on actual primes. At fixed \(r\) this is at most \(O_r(3^m m^{r-2})\) versus a quadratic triangular sheet.

## Replay and scope

The one-level recurrence was checked at every cell in 1,024 seeded integer tapes, with tested moduli from \(2^2\) to \(2^{11}\). Reference implementation (top entries small enough for exact JS integers):

```js
function calc(top,r){const q=2**(r-1),Q=2*q;const mod=(x,m)=>(x%m+m)%m;let a=top.slice(),b=top.map(x=>mod(x,Q)),p=0;while(a.length>1){let N=[],B=[];for(let j=0;j<a.length-1;j++){let z=a[j]-a[j+1],l=mod(z,q),child=mod(Math.abs(z),q),c=0;if(l===q/2){c=q*+(z<0);p++;}else if(l!==0&&child===mod(-l,q))c=mod(-2*l,Q);N.push(Math.abs(z));B.push(mod(b[j]-b[j+1]+c,Q));if(mod(N.at(-1),Q)!==B.at(-1))throw Error([r,p]);}a=N;b=B;}return b[0];}
```

Signs at half-modulus cells are inputs to that replay, not predicted from lower residues. In particular a proof on real primes must still constrain the actual sparse XOR of these signs at the left boundary. There is no extrapolation from the two prime examples or the storage count.
