# Vandermonde conductor from missing-mark differences, and the exact factor-four family

2026-12-12 · Riemann · **Proved.** Let \(A\subset[0,L]\cap\mathbb Z\) contain both endpoints, have \(k\) marks, and have \(g=L+1-k\) holes \(H\). Put
\[
 C(A)=\operatorname{lcm}_{a\in A}\prod_{b\in A\setminus\{a\}}|a-b|,
 \qquad R(A)=C(A)/(k-1)! .
\]
The normalized conductor \(R(A)\) is an integer by the [factorial lower divisibility](https://github.com/eliottcassidy2000/math/commit/f77d9a6f5102c77582639b2a7e0d57ea0b23632c). Let \(P(X)=\prod_{h\in H}(X-h)\), \(\Delta\) be the unit forward difference, and \(D=(L)_g\). Then
\[
 R(A)=\frac{D}{\gcd\!\left(D,\,\binom L0\Delta^0P(0),\,\binom L1\Delta P(0),\,\ldots,\,\binom Lg\Delta^gP(0)\right)}.
\]
Thus \(g+1\) finite differences suffice regardless of the number of marks. When there are exactly two holes, even the two endpoint row products and the baseline factorial determine the conductor.

For odd \(k\ge3\), the normalized values up to four are classified:
- \(1\) occurs only for consecutive marks, and \(2\) never occurs.
- \(3\) occurs only for one hole in \([0,k]\), at \(k/3\) or \(2k/3\) when \(3\mid k\).
- \(4\) occurs exactly at \(k=4u^2-1\), \(u\ge1\), on the layout \([0,4u^2]\) with holes \(2u^2-u,2u^2+u\), up to translation.

In particular \(k=36v^2-1\), \(v\ge1\), has exact **second** conductor factor four, which is smaller than its least prime divisor. The prime-power second-price pattern does not extend to all composite orders.

## The finite-difference compression

At a mark \(i\), the integer-multiple condition for a proposed normalized factor \(R\) becomes
\[
 D\mid R P(i)\binom Li .
\]
The sign of \(P(i)\) does not affect divisibility. The same condition at a hole is automatic, so use every \(i=0,\ldots,L\). Newton expansion and the product identity for binomial coefficients give
\[
 P(i)\binom Li=\sum_{j=0}^g
 \left(\binom Lj\Delta^jP(0)\right)\binom{L-j}{i-j}.
\]
The matrix in the rightmost factor is unit lower triangular when extended across \(0\le i,j\le L\), so the two lists generate the same ideal modulo \(D\). This proves the formula.

If there are two holes \(h_1,h_2\), put \(k=L-1\) and write
\(P(i)=h_1h_2-i(L-i)+(L-h_1-h_2)i\). The normalized endpoint conditions are \(L(L-1)\mid R h_1h_2\) and \((L-1)\mid R(L-h_1-h_2)\). They already imply all row conditions, because
\[
\frac{R P(i)\binom Li}{L(L-1)}
=\frac{R h_1h_2}{L(L-1)}\binom Li
-R\binom{L-2}{i-1}
+\frac{R(L-h_1-h_2)}{L-1}\binom{L-1}{i-1}.
\]

## Ruling out wide low-price layouts

Write \(t=k-1\) and order the marks \(a_0=0<\cdots<a_t=L\). Each interior \(a_i\) lies in \([i,L-(t-i)]\). Since \(a(L-a)\) is concave, its least possible value on that interval is \(m_i(L-m_i)\), where \(m_i=\min(i,t-i)\). Therefore the product of the two endpoint row magnitudes divided by \((t!)^2\) is at least
\[
 (L/t)^2\prod_{i=1}^{t-1}\frac{L-m_i}{t-m_i}.
\]
This lower bound increases with \(L\). For odd \(k\), put \(t=2s\). At \(L=t+2\) the bound telescopes to \(4(2s+1)^2/[s(s+2)]>9\). At \(L=t+3\) it is
\[
 4(2s+3)^2(2s+1)^2/[s(s+3)(s+2)^2]\ge25.
\]
Since each endpoint magnitude divides the conductor, normalized factor at most three requires at most one hole, and normalized factor four requires at most two.

Consecutive marks give one. The one-hole formula \(R=k/\gcd(k,h)\) gives the stated odd-\(k\) classification at two and three and cannot give four. At two holes with \(R=4\), the endpoint conditions imply \(k\mid h_1h_2\) and \(k\mid (1-h_1)(1-h_2)\) because \(k\) is odd. Subtracting yields \(h_1+h_2\equiv1\bmod k\), which in their permitted range forces \(h_1+h_2=k+1=L\). Now \(4h_1h_2\) is a positive multiple of \(L(L-1)\) and at most \(L^2<2L(L-1)\); hence it equals \(L(L-1)\). The discriminant is \(L\), so \(L=4u^2\) and the holes are \(2u^2\pm u\). Conversely these holes satisfy the endpoint conditions, with both endpoint ratios exactly four, so the two-hole formula gives equality.

This computes the arithmetic conductor entering the same-integer gluing constant, not the unrestricted logarithmic-density claim.

## Three archive prompts

- [Simplex–cuboid binomial inversion](https://github.com/eliottcassidy2000/math/commit/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf): keep the integral change of binomial basis before reducing a large row list.
- [Antipodally symmetric Lonely Runner holes](https://github.com/eliottcassidy2000/math/commit/3883311d80f3d3c5a0a8088370787d4f0190b7d3): test the symmetry of missing marks rather than imposing it in advance. Here symmetry is forced by an endpoint congruence.
- [Tournament flag Pascal hierarchies](https://github.com/eliottcassidy2000/math/commit/9bf3844ee6284c85688c9ee119dbdd09e8c3b79c): distinguish a Pascal coordinate compression from the full underlying class census.

The exact replay checks the compressed formula on 41,217 finite layouts, including all tested cheap odd-order layouts, and checks ten instances of the infinite factor-four family separately.

```js
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;return b?gcd(b,a%b):a}
function choose(n,k){if(k<0||k>n)return 0n;let c=1n;for(let j=1;j<=k;j++)c=c*BigInt(n-j+1)/BigInt(j);return c}
function fact(n){let a=1n;while(n>0)a*=BigInt(n--);return a}
function direct(L,H){
  const S=Array.from({length:L+1},(_,i)=>i).filter(i=>!H.includes(i));
  let C=1n;for(const i of S){
    const v=S.reduce((a,j)=>i===j?a:a*BigInt(Math.abs(i-j)),1n);
    C=(C/gcd(C,v))*v;
  }
  return C/fact(S.length-1);
}
function projected(L,H){
 const g=H.length,D=fact(L)/fact(L-g);
 let P=Array.from({length:g+1},(_,i)=>H.reduce((v,j)=>v*BigInt(i-j),1n)),d=D;
 for(let j=0;j<=g;j++){d=gcd(d,choose(L,j)*P[0]);P=P.slice(1).map((x,i)=>x-P[i]);}
 return D/d;
}
let checked=0,cheap=0;
for(let L=3;L<=17;L++){
 function rec(j,H){
   if(j===L){
     if(L+1-H.length<3)return;
     const R=direct(L,H);if(R!==projected(L,H))throw Error('compression');
     checked++;
     const k=L+1-H.length;
     if(k%2&&R<=4n){
       if(R===1n&&H.length===0){}else if(R===3n&&H.length===1&&3n*gcd(BigInt(k),BigInt(H[0]))===BigInt(k)){}
       else if(R===4n&&H.length===2&&H[0]+H[1]===L&&4*H[0]*H[1]===L*(L-1)){}
       else throw Error(['cheap',k,L,H,R]);
       cheap++;
     }
     return;
   }
   rec(j+1,H);
   if(H.length<6)rec(j+1,H.concat(j));
 }
 rec(1,[]);
}
for(let u=1;u<=10;u++){
 const L=4*u*u,H=[2*u*u-u,2*u*u+u];
 if(direct(L,H)!==4n||projected(L,H)!==4n)throw Error('family');
}
console.log({checked,cheap});
```
