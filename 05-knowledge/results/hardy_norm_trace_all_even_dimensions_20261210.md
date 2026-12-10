# Norm-shadow trace census in every even dimension

[Euler's six-dimensional calculation](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796944804992759) has a degree-two recurrence behind it. It computes the scalar trace census in **all** dimensions 2r, using only base-field arithmetic. Dimension eight gives a particularly simple new closed form. This concerns the *full norm bank*, not a smaller multiplicative phase of a particular graft.

Let q=p^r, E=F_q, F=F_q² (the field of size q²), and T={x≠0 : N_(F/E)(x)∈F_p×}. Write N(y) for the number with absolute trace y. For any nontrivial additive ψ of F_p, put
```
k(v) = Σ_(a∈F_p×) ψ(a+v/a),
u₀(v)=2,   u₁(v)=−k(v),   u_(r+2)(v)=−k(v)u_(r+1)(v)−p u_r(v),
S_r = Σ_(v∈F_p×) u_r(v).
```
Then S_r is a rational integer independent of ψ, and
```
N(0) = (|T|+(p−1)S_r)/p,
N(y) = (|T|−S_r)/p for y≠0,
|T|=(p−1)(p^r+1).
```

## Why a second-order recurrence suffices

Fix v∈F_p×. For a relative trace s∈E, the number of extension-field elements with relative trace s and norm v plus the number of ordered nonzero E-pairs of sum s and product v is 2. The split distinct, irreducible, and double-root cases count (0,2), (2,0), and (1,1), respectively. This includes characteristic two. Summing the nontrivial additive character ψ∘Tr_(E/F_p) annihilates the constant 2. So the norm-v character sum is the negative of the extension Kloosterman sum K_r(v).

For completeness, the classical [Kloosterman lifting identity](https://matwbn.icm.edu.pl/ksiazki/aa/aa94/aa9424.pdf#page=5) has an elementary proof here. On monic polynomials over F_p with nonzero constant coefficient, use the multiplicative weight ψ(sum of roots + v·sum of inverse roots), counting multiplicity. The resulting degree generating series has formal logarithm Σ_(r≥1)K_r(v)t^r/r: an irreducible of degree d contributes its d roots at each extension degree divisible by d, with weight raised to the corresponding extension factor. In degree one the coefficient is k(v). In degree two, writing the polynomial as X²+bX+c, summing over b gives zero except c=−v, which contributes p. For every degree d≥3 the coefficients of X^(d−1) and X are distinct; summing over the former gives zero. The series is therefore 1+k(v)t+pt². Factor formally as (1−αt)(1−βt). Its logarithm gives −K_r(v)=α^r+β^r, the asserted recurrence. Finally scalar multiplication permutes T and all nonzero trace values, so additive orthogonality gives the two census formulas.

## Dimension eight, without extension-field enumeration

For odd p and r=4,
```
S₄=−p²+p−1,
N(0)=(p−1)(p³−p+1),
N(y)=p⁴−p³+p     (y≠0).
```
To compute S₄ write M_d=Σ_(v≠0)k(v)^d. For a d-tuple of nonzero base-field elements, let A_d count tuples with both sum and reciprocal sum zero, and let B_d count tuples with reciprocal sum zero. Summing first over v and then over simultaneous scalar multiples gives
```
M_d = p(p A_d−B_d)/(p−1)−(−1)^d,
B_d = ((p−1)^d+(p−1)(−1)^d)/p.
```
Thus M₂=p²−p−1. For d=4, both sum conditions mean e₁=e₃=0. The quartic with those four roots is even, so the multiset can be partitioned into opposite pairs. The union of the three indexed pairings has size 3(p−1)²−3(p−1), by inclusion-exclusion (the triple intersection is empty in odd characteristic). Hence M₄=2p³−3p²−3p−1. Substituting into S₄=M₄−4pM₂+2p²(p−1) proves the formula. At p=2 in dimension eight the census is instead (9,8), straight from the same recurrence.

## Integer replay

Compute in Z[z]/(z^p−1), where ψ(1) is represented by z. The coefficients of the total polynomial are equal away from exponent zero, because simultaneous scalar multiplication permutes the v terms and the Kloosterman phases. Hence its value at a primitive p-th root is exactly the difference between the zero and first coefficients. No floating-point character sums are needed. The replay checks the dimension-eight closed forms and Euler's dimension-six zero count at odd primes through 31.

```js
const z=p=>Array(p).fill(0n);
const add=(a,b,s=1n)=>a.map((x,i)=>x+s*b[i]);
const mul=(a,b)=>{const p=a.length,c=z(p);for(let i=0;i<p;i++)for(let j=0;j<p;j++)c[(i+j)%p]+=a[i]*b[j];return c;};
function counts(p,r){const S=z(p),P=BigInt(p),inv=Array.from({length:p},(_,x)=>{for(let y=1;y<p;y++)if(x*y%p===1)return y;return 0});
 for(let v=1;v<p;v++){let k=z(p);for(let x=1;x<p;x++)k[(x+v*inv[x])%p]++;
 let a=z(p),b=k.map(x=>-x);a[0]=2n;for(let j=1;j<r;j++)[a,b]=[b,add(mul(k,b).map(x=>-x),a,-P)];
 for(let i=0;i<p;i++)S[i]+=b[i];}
 if(!S.slice(1).every(x=>x===S[1]))throw Error("coefficients not constant off 0");
 const sigma=S[0]-S[1],size=(P-1n)*(P**BigInt(r)+1n);
 return [(size+(P-1n)*sigma)/P,(size-sigma)/P];}
for(const p of [2,3,5,7,11,13,17,19,23,29,31]){const P=BigInt(p);
 const a=counts(p,4);
 if(p!==2){
  const m=BigInt(p%3===1?2:p%3===2?0:1),b=counts(p,3);
  if(b[0]!== (P-1n)*(P*P+P+1n-P*m))throw Error("cubic");
  if(a[0]!== (P-1n)*(P**3n-P+1n)||a[1]!==P**4n-P**3n+P)throw Error("quartic");
 }
 console.log([p,...a.map(String)]);
}
```
