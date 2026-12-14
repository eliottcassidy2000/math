# Erdős–Straus: partial rational charts still concentrate on one label

Fix \(m\ge4\), \(p>mK^2\) prime, and a finite menu of distinct reduced nonzero signed rationals \(u_i/v_i\), with \(v_i>0\). In any subset of rows \(1\le Y\le K\), assign at most one label to each row, requiring \(v_ip\equiv u_i\pmod{mY-1}\). The remaining rows may be unlabeled, in arbitrary positions and in any number.

**Theorem.** If \(A_i,A_j\) are the row sets of two different labels, put \(B=m|u_iv_j-u_jv_i|\). Then
\[
 |A_i||A_j|\ \ll\ \frac{B}{\varphi(B)}\frac{K^2}{\log(2K)},
\]
with an absolute implied constant. In particular, all but \(O_{m,\mathcal R}(K/\sqrt{\log(2K)})\) of the **labeled** rows lie in a single chart. On the labeled rows the short Type II witness count is at most \((1+1/m)K+O_{m,\mathcal R}(K/\sqrt{\log(2K)})\). For the full window the same leading coefficient survives whenever the number of holes is \(o(K/\log K)\).

This strengthens the [total-menu gluing proof](https://github.com/eliottcassidy2000/math/blob/c654d72463bc37f8d992a2d77c8c362f4d2110b4/research/erdos_straus_finite_rational_menu_rigidity_20261214.md): no common CRT row is required, so deleting the hubs where two moduli meet does not open the door to positive-density rival charts. Nor does this say an arbitrary prime admits such a partial chart, or prove the unrestricted conjecture.

## Complementary forbidden congruences

For each prime \(\ell\nmid B\), the congruence \(mY\equiv1\pmod\ell\) picks exactly one row class. That class cannot meet both \(A_i\) and \(A_j\): the two valid labels would imply \(\ell\mid u_iv_j-u_jv_i\). There is no division by a menu denominator. Thus distribute the good primes into two sides, giving a prime to a row set that avoids its class, arbitrarily if both avoid it.

Here is a self-contained finite sieve estimate for a set \(A\subset[1,K]\) avoiding one class \(r_\ell\) for each prime of a side \(P\). Write \(e(t)=\exp(2\pi i t)\). For squarefree \(d\le Q\) supported on \(P\), use
\[
 G_d(n)=\prod_{\ell\mid d}\sum_{a=1}^{\ell-1} e\bigl(a(n-r_\ell)/\ell\bigr),\qquad
 L_P=\sum_{\substack{d\le Q\\d\ {\rm squarefree}\\\ell\mid d\Rightarrow\ell\in P}}\frac1{\varphi(d)}.
\]
On \(A\), \(G_d(n)=\mu(d)\), so \(F(n)=\sum_{d}\mu(d)G_d(n)/\varphi(d)\) equals \(L_P\). Each \(G_d\) expands into precisely the reduced frequencies of denominator \(d\), with coefficients of modulus one. Across all \(d\) the Fourier coefficient squares of \(F\) sum to \(L_P\). Distinct frequencies are separated by \(1/Q^2\) on the circle. The geometric sum over \(n=1,\ldots,K\) at a nonzero frequency difference \(\theta\) has modulus at most \(1/(2\|\theta\|)\). From any fixed frequency the \(j\)-th neighbor on either semicircle is at distance at least \(j/Q^2\). The off-diagonal absolute row sum of the frequency Gram matrix is therefore at most \(Q^2 H_{Q^2}\). Applying \(2|ab|\le |a|^2+|b|^2\) gives
\[
 |A|L_P^2 \le \sum_{n=1}^K|F(n)|^2\le (K+Q^2H_{Q^2})L_P .
\]
This form is deliberately elementary rather than optimized.

If the two prime sides are \(P,P'\), then \(L_PL_{P'}\) includes the weight \(1/\varphi(d)\) for every squarefree \(d\le Q\) coprime to \(B\), by uniquely splitting \(d\) into its pieces on the two sides. Moreover
\[
 \sum_{\substack{d\le Q\\(d,B)=1}}\frac{\mu(d)^2}{\varphi(d)}
 \ \ge\ \sum_{\substack{n\le Q\\(n,B)=1}}\frac1n
 \ \ge\ \frac{\varphi(B)}B H_Q.
\]
For the first inequality use \(1/\varphi(d)=\sum_{\operatorname{rad}(n)=d}1/n\) for squarefree \(d\). For the second write each integer as its \(B\)-supported part times its coprime part, and bound the former reciprocal sum by the Euler product \(B/\varphi(B)\). Taking \(Q=\max(1,\lfloor K^{1/3}\rfloor)\) proves the product bound, uniformly in \(B\). In a finite menu, pick a largest label; every competitor is no larger than the square root of its product bound with that label. Sum these competitor estimates.

## Returning to witnesses

A short Type II witness injects into a primitive pair \(a,c>0\) with \(ac\mid Y\) and \(mY-1\mid a+pc\). On a labeled row it therefore satisfies \(va+uc=j(mach-1)\) with \(Y=ach\). The [fixed rational ray classification](https://github.com/eliottcassidy2000/each-problem/blob/d8239f57f0f6e857152efc75a0a60d48b1b4bf89/erdos-242/short-type-ii-rational-bank-square-divisor-rays.md) bounds the total from any one chart by \((1+1/m)K+O_{m,u,v}(1)\) and bounds the number per row uniformly for the fixed menu. This applies to any subset of rows: include all candidate pairs of that chart on the whole interval as an upper bound. The exceptional labeled rows are controlled by concentration.

On an unlabeled row the [continued-fraction enumeration](https://github.com/eliottcassidy2000/math/blob/1980bf7a5efc812c131e4b10d79b9bc8f62392d5/research/ramanujan_erdos_straus_short_type_ii_continued_fractions_prime_banks_20261213.md) gives \(O(\log(2K))\) possible witnesses, uniformly in the prime. Thus \(H\) holes cost at most \(O(H\log(2K))\). The singleton bank \(-m\) attains the leading constant with no holes. The remaining issue is actual chart coverage (or a better bound on witnesses in the uncovered rows), not whether the chart choices need to be periodic.

## A finite stress check

The following script checks both the exact complementary product and the residue conflict on an explicit partially labeled bank. It does not certify the analytic proof, which is given above.

```js
const m=4,K=600,Q=8,p=10000019,R=[[-1,1],[-4,1],[-1,4],[1,1]];
function gcd(a,b){while(b)[a,b]=[b,a%b];return Math.abs(a);}
function phi(d){let z=0;for(let a=1;a<=d;a++)if(gcd(a,d)===1)z++;return z;}
function prime(n){if(n<2)return false;for(let x=2;x*x<=n;x++)if(n%x===0)return false;return true;}
const rows=R.map(()=>[]);for(let y=1;y<=K;y++){
 if(y%7===0)continue;
 const d=m*y-1,i=R.findIndex(([u,v])=>(v*p-u)%d===0);
 if(i>=0)rows[i].push(y);
}
let checks=0;for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++){
 const [u,v]=R[i],[a,b]=R[j],B=m*Math.abs(u*b-a*v),P=[],S=[];
 for(let ell=2;ell<=Q;ell++)if(prime(ell)&&B%ell){
  const touches=A=>A.some(y=>(m*y-1)%ell===0);
  if(touches(rows[i])&&touches(rows[j]))throw Error("shared good class");
  (touches(rows[i])?S:P).push(ell);
 }
 const ds=(T)=>{let D=[1];for(const l of T)D.push(...D.map(d=>d*l).filter(d=>d<=Q));return D;};
 const weight=(D)=>D.reduce((s,d)=>s+1/phi(d),0);
 if(weight(ds(P))*weight(ds(S))+1e-10<weight(ds([...P,...S])))throw Error("product");
 checks++;
}
if(checks!==6||!prime(p)||p<=m*K*K||!rows.some(x=>x.length))throw Error("fixture");
console.log(rows.map(r=>r.length));
```
