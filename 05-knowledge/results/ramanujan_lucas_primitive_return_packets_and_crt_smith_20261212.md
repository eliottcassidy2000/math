# The nine Lucas return weights form three nested ternary clusters

December 12, 2026. [The real cyclotomic description of the return weights](https://app.slack.com/archives/C0CR5PHT4LR/p1797100438801739) has an exact integral consequence. The nine weights for primitive order 27 form three clusters of three, with cross-cluster distances of valuation 2/9 and within-cluster distances of valuation 5/9. Their polynomial discriminant is **3²²**. Gluing **all** returns dividing 27 has a different Smith read: **nine units, three factors 3, and one factor 9**. The distinction is between discriminant of one packet and the integral Chinese-remainder map across packets.

## Primitive packet and its distance law

Write U_n(a) for the Lucas return polynomial as in [the local loop spectrum](ramanujan_weighted_lucas_loop_complete_binary_ternary_smith_spectrum_20261212.md). Set s_j=3^(j−1) and F_j=U_(3s_j)/U_(s_j). F_1=a+1. If x,y solve z²−z−a=0, the factor is (x^s_j+y^s_j)²+a^s_j by the difference-of-cubes identity. It is monic of degree s_j. Its roots are
```text
a_u = −1 / (2+ζ^u+ζ^(−u)),
u coprime to 3, one representative from each pair ±u mod 3^j,
```
where ζ is primitive of order 3^j. Indeed the return equation fixes the ratio y/x to be primitive of that order. All denominators are algebraic units: 2+r+r^−1=(1+r)(1+r^−1) and the cyclotomic norm of 1+r is Φ_(3^j)(−1)=1.

At the prime 3 use representatives u≡1 mod 3, so u+v is a unit for any pair of labels. Normalize valuation by v₃(3)=1. For distinct labels k=v₃(u−v) lies between 1 and j−1. Then
```text
v₃(a_u−a_v) = (1+3^k)/(2s_j).
```
The difference of the two trace coordinates factors as (r_u−r_v)(1−(r_u r_v)^−1); the reciprocal weight transform changes it only by units. A primitive root of exact order 3^l is at distance of valuation 1/(2·3^(l−1)) from 1, by the Eisenstein cyclotomic polynomial after translation (or its product at 1). Thus the two factors contribute 3^k/(2s_j) and 1/(2s_j). Every such difference is a unit away from 3 by the same cyclotomic norm identity. For order 27 the deeper clusters are exactly the three classes of u mod 9 among the chosen representatives, giving 27 cross-cluster pairs and nine within-cluster pairs.

For each k there are s_j·3^(j−1−k) unordered pairs. Hence the discriminant is
```text
disc F_j = 3^(((2j−1)s_j−1)/2).
```
Its sign is positive because all roots are real. The order Z[a_u] is the full ring of integers: away from 3 use the unit discriminant; at 3 the translated polynomial F_j(a−1) is Eisenstein for j≥2. In fact its reduction is a^s_j using x+y=1 and the Frobenius power s_j, and F_j(−1)=3 because x^s_j=y^s_j=−1 there. A root of this translated polynomial has valuation 1/s_j; in the power basis the valuations of terms with coefficients in Q₃ are distinct modulo integers. Thus an integral element has all coefficients in Z₃. The rational packet j=1 is immediate.

## Observable loss when the packets are glued

For i<j, in the ring R_i=Z[a]/(F_i) the following is stronger than just knowing the resultant:
```text
F_j(a) = −3 a^s_j     in R_i.
```
Indeed at an i-packet root the ratio r has order dividing s_j. Thus x^s_j=y^s_j, and their squared common value is (xy)^s_j=−a^s_j. Substituting into the displayed formula for F_j gives the result. Since F_i has constant term 1, a is a unit in R_i. In particular the absolute resultant of F_i and F_j is 3^s_i.

Consider the integral map from Z[a]/(U_(3^J)) to the direct product of the R_i for 1≤i≤J. Use the following domain basis, listed by blocks i=J,…,1:
```text
a^k ∏_(h>i) F_h(a),    k=0,…,s_i−1.
```
Monicity gives a triangular change from the power basis with unit diagonal, since the degrees run consecutively. The columns for block i vanish in rows with index >i. On row i they are 3^(J−i) times an invertible integer block, by the identity above. In each lower row they are also divisible by 3^(J−i), by the same identity there. Starting with the highest block, integral row operations clear the lower entries using the unimodular diagonal block after factoring that common integer. This yields the exact Smith factors
```text
3^(J−i), repeated s_i=3^(i−1) times,   i=1,…,J.
```
The index is 3^((3^J−2J−1)/4). At J=3 the three rows have widths 1,3,9 and the index is 3⁵=243. Rationally the packets separate completely; integrally the lower return packets retain explicit digit losses. Neither this Smith list nor the discriminant of a single packet is the covariance matrix Smith list or the elliptic-group image ladder.

## Replay

Node.js computes the factors and their exact discriminants directly from the Lucas recurrence at orders 9, 27 and 81. The Smith result is the integer block elimination above.
```js

const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n));
const times=(a,b)=>{const c=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return c;};
function U(n){let a=[0n],b=[1n];for(let i=0;i<n;i++){const z=add(b,[0n,...a]);while(z.length>1&&z.at(-1)===0n)z.pop();[a,b]=[b,z];}return a;}
function Q(a,b){a=a.slice();const q=Array(a.length-b.length+1).fill(0n);for(let i=q.length-1;i>=0;i--){q[i]=a[i+b.length-1]/b.at(-1);for(let j=0;j<b.length;j++)a[i+j]-=q[i]*b[j];}if(a.some(Boolean))throw Error("division");return q;}
function det(A){const n=A.length;let last=1n,s=1n;
 for(let j=0;j<n-1;j++){let i=j;while(i<n&&!A[i][j])i++;if(i===n)return 0n;
  if(i!==j){[A[i],A[j]]=[A[j],A[i]];s=-s;}
  const x=A[j][j];
  for(let r=j+1;r<n;r++)for(let c=j+1;c<n;c++)A[r][c]=(x*A[r][c]-A[r][j]*A[j][c])/last;
  for(let r=j+1;r<n;r++)A[r][j]=0n;
  last=x;
 }return s*A[n-1][n-1];}
function disc(f){let d=f.length-1,g=f.slice(1).map((a,i)=>a*BigInt(i+1)),N=2*d-1;
 f=f.slice().reverse();g=g.reverse();
 const A=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i<d-1?f[j-i]??0n:g[j-i+d-1]??0n));
 return (d*(d-1)/2%2?-1n:1n)*det(A);}
const out=[];
for(let j=2;j<=4;j++){
 let s=3**(j-1), f=Q(U(3*s),U(s)), h=[f.at(-1)];
 for(let i=f.length-2;i>=0;i--)h=add(times(h,[-1n,1n]),[f[i]]);
 const v=(s*(2*j-1)-1)/2;
 if(f.at(-1)!==1n||h[0]!==3n||h.slice(0,-1).some(x=>x%3n)||disc(f)!==3n**BigInt(v))throw Error('packet '+j);
 out.push({order:3*s,degree:s,discExponent:v,coeff:j===3?f.map(String):null});
}
console.log(out);
```
