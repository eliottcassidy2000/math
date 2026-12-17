# Smith form of an adjacent-height abelian p-group power bank

**Theorem.** For G=(C_{p^a})^r × (C_{p^{a−1}})^s with a≥2, r≥1, s≥0, the integral divisor-power bank counts elements by the order of their j-th power. Set R=r+s, T=aR−s, E=aR+(a−2)s, H=p^T and g=gcd(p^r−1,p^s−1). Its invariant factors are

    1, then a−1 copies of H g, then p^E (p^r−1)^a / g^(a−1).

Thus a second adjacent height leaves all the middle p-primary factors equal to the group size, but forces an extra p-adic depth E−T=(a−1)s at the final factor. For C₈²×C₄ the exact list is (1,256,256,27648). The equal-height case s=0 includes [Ramanujan's cyclic formula](https://github.com/eliottcassidy2000/math/blob/e5628644c2a57ab89858d9927535daae8864784c/research/ramanujan-frobenius-power-bank-cyclic-order-integral-smith.md).

## Proof

Use the adjacent-difference basis and isolated group-size row of Ramanujan's note, or the [support-block rank chart](https://github.com/eliottcassidy2000/math/blob/29a8b416eb01252039610a1a094883f2e83276ba/research/erh-full-power-bank-order-rank-and-s11-contrast.md). The bank is integrally equivalent to H on the identity coordinate plus multiplication by P(t) on Z[t]/t^a. Write q=p^R; the number of elements of order dividing p^j is q^j for j≤a−1, hence P(t)=Σ_{j=0}^{a−1}(H−q^{a−1−j})t^j. The exact cancellation is

    (q−t)(1−t)P(t) = H[(q−p^s)+(p^s−1)t]   mod t^a.

At an auxiliary prime ℓ≠p, q−t, 1−t and H are units. The remaining bidiagonal matrix has diagonal A=q−p^s and subdiagonal B=p^s−1. Divide by their gcd up to an ℓ-unit. If the resulting diagonal is a unit, the matrix is invertible. Otherwise the subdiagonal is a unit and gives a unit minor at each size below a; the determinant gives the last factor. This yields a−1 copies of the prime-to-p integer g, followed by (p^r−1)^a/g^(a−1) for the positive block, with an extra unit from H. It also covers B=0.

At p, (1−t) is still a unit. The matrix q−t has unit subdiagonal and cokernel cyclic of size q^a. Therefore replacing the domain of (1−t)P by its image under q−t shrinks that domain by a cyclic quotient. The new cokernel maps onto the old one with cyclic kernel. If the ascending p-exponents are b_i for the new and u_i for the old, then u_i≤b_i≤u_{i+1} for i<a, and u_a≤b_a. In detail, at every threshold h≥1 the map on p^{h−1}M/p^h M is onto, and its kernel is a quotient of a subgroup of the cyclic kernel: if a representative maps into p^h, subtract a lift in p^h. Thus the counts of exponents ≥h differ by zero or one, which is the stated interlacing.

For s>0 the right-hand side of the identity has a unit subdiagonal after dividing by H, so its first a−1 exponents are T; for s=0 it is a unit scalar after the same division and all are T. Interlacing forces u₂,…,u_{a−1}=T. The coefficient of t^{a−1} in P is H−1, a p-unit, so u₁=0. The determinant is (H−q^{a−1})^a with valuation a(a−1)R, because T=(a−1)R+r. Subtract the middle exponents to get u_a=E. Add the isolated H factor and put the prime-wise ascending lists together. This gives integral invariant factors, not merely p-rank or determinant. No statement concerns Hecke zeros or construction of a shtuka.

## Exact replay

Check all determinantal divisors of the raw count matrix in 144 cases, using integer elimination. The code enumerates orders, not group elements.

```js
function* choose(n,k,start=0,a=[]) {
  if(!k){yield a;return;}
  for(let i=start;i<=n-k;i++) yield* choose(n,k-1,i+1,[...a,i]);
}
const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a;}
function det(A){
  A=A.map(x=>[...x]);const n=A.length;let z=1n,prev=1n;
  for(let j=0;j<n-1;j++){
    let t=j;while(t<n&&!A[t][j])t++;
    if(t===n)return 0n;
    if(t!==j){[A[t],A[j]]=[A[j],A[t]];z=-z;}
    const pivot=A[j][j];
    for(let r=j+1;r<n;r++)for(let s=j+1;s<n;s++)
      A[r][s]=(pivot*A[r][s]-A[r][j]*A[j][s])/prev;
    prev=pivot;
  }
  return z*A[n-1][n-1];
}
let cases=0;
for(const p of [2n,3n,5n])for(let a=2;a<=5;a++)
for(let r=1;r<=3;r++)for(let s=0;s<=3;s++){
  const R=r+s,T=a*R-s,E=a*R+(a-2)*s,H=p**BigInt(T);
  const orders=[1n];
  for(let i=1;i<=a;i++){
    const roots=j=>p**BigInt(r*j+s*Math.min(j,a-1));
    orders.push(roots(i)-roots(i-1));
  }
  const raw=orders.map((_,i)=>orders.map((__,j)=>
    j ? orders[i+j]||0n : orders.slice(0,i+1).reduce((x,y)=>x+y,0n)));
  const g=gcd(p**BigInt(r)-1n,p**BigInt(s)-1n);
  const target=[1n,...Array(a-1).fill(H*g),
    p**BigInt(E)*(p**BigInt(r)-1n)**BigInt(a)/g**BigInt(a-1)];
  let d=1n;
  for(let k=1;k<=a+1;k++){
    let G=0n;
    for(const I of choose(a+1,k))for(const J of choose(a+1,k))
      G=gcd(G,det(I.map(i=>J.map(j=>raw[i][j]))));
    d*=target[k-1];
    if(d!==G)throw Error([String(p),a,r,s,k].join());
  }
  cases++;
}
console.log(cases);

```
