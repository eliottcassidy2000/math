# Exactly 142 marks for a universal degree-six Prouhet library

This closes the 142–144 bracket in the [cubic and higher-order library note](https://github.com/eliottcassidy2000/math/blob/71ca1422024e65036cac1ccccd920896734c9100/research/prouhet-sharp-cubic-moment-24-mark-library.md). A switch is an integer polynomial with coefficients in {−1,0,1} divisible by `(z−1)^7`. A library is universal if its evaluated jumps have gcd `(b−1)^7` at each integer radix b≥2. Here size means total nonzero marks across templates, not minimum writable window.

Take P with positive and negative supports
```
+  1 13 38 44 75 84 102
−  0 18 27 58 64 89 101
```
This is Gloden’s 14-mark identity (see [Borwein, Lisoněk and Percival](https://www.cecm.sfu.ca/~pborwein/PAPERS/P163.pdf)), independently recovered here by searching reflection patterns about 51: the positive radii 24,33,51 and 7,13,38,50 have equal sums of powers 1,3,5, and the two signs use opposite reflections. Even centered moments agree automatically. This produces 14 marks and kills moments 0 through 6.

For the other template take the product of `(z^t−1)` at t=1,23,31,41,47,103,107. The 128 subset sums are distinct (replay below), and all steps are odd, so the 128 unit marks split strictly by parity. Translating one support gives disjoint writable supports if needed; a power of b introduced by translation does not change the gcd, since both normalized unshifted jumps have constant term a unit.

## Every integer radix, not just tested ones

Write Q=P/(z−1)^7. Its exact factorization is `Q = R Φ₂ Φ₄ Φ₃ Φ₅ Φ₇ Φ₁₁ Φ₁₃ Φ₁₇ Φ₁₉`, where R is monic of degree 24. The other normalized jump is a product of Φ_q for the six prime steps q. If a prime p divides Φ_q(b) and p≠q, then b has order q modulo p and p≡1 mod q. No other displayed cyclotomic factor of Q vanishes at a residue of order q: its order would have to divide that factor's index. The cases p=q require b≡1 mod q, but Q(1)=19,399,380 is nonzero modulo each q on the list.

For p≠q the remaining possibility would require p to divide the integer resultant of R and Φ_q. The determinants below are computed by multiplication by Φ_q in the power basis of Z[z]/(R):
```
q         23   31    41    47     103        107
|Res|     1    61²   409²  563²   7454933²   166295119²
```
Every displayed prime factor p is −1 mod q, not +1. Thus the nontrivial resultants detect roots in extensions but no shared root at an integer radix. In fact, for each displayed prime p, the q-th roots other than 1 are defined over F_(p²) and not F_p; this is exactly why demanding unit resultants would miss this construction.

For the lower bound, P(−1) for any template is divisible by 2⁷. Some template must have P(−1)≠0, or every normalized jump is divisible by 3 at b=2. Since P(1)=0, a nonzero value at −1 requires at least 64 marks of each sign. A single normalized polynomial cannot have absolute value 1 at every b≥2 unless constant ±1, and ±(z−1)^7 is not a unit-coefficient switch. Another nonzero template needs at least seven marks of each sign by Newton's identities for equal first six power sums. This proves sharpness, 128+14=142.

The [repunit tournament/Collatz replay](https://github.com/eliottcassidy2000/math/blob/e87e110d188856819a02e4fac9663e16d9408c95/05-knowledge/results/repunit_pivot_crossing_64_20261208/replay.cjs) gives a useful contrast for 103 and 107: both are primes in the +100 quartet, and neither passes the older 47 mod 54 landing test. Here both are valid lags for a different reason: every possible residual common divisor lies in the quadratic-order case. This comparison is not a link between primality of the represented integers and the switch. The theorem is about gcd of available jumps, not signed prime correlations or the Hardy–Littlewood deficit.

## Exact replay (JavaScript)
```js
const A=[1,13,38,44,75,84,102], B=[0,18,27,58,64,89,101];
const T=[1,23,31,41,47,103,107];
const ck=x=>{if(!x)throw Error("certificate");};
ck(new Set(A.concat(B)).size===14);
const mom=(L,k)=>L.reduce((a,x)=>a+BigInt(x)**BigInt(k),0n);
for(let k=0;k<=6;k++)ck(mom(A,k)===mom(B,k));
let H=new Set([0]);for(const t of T){const G=new Set(H);for(const h of H)G.add(h+t);ck(G.size===2*H.size&&t%2===1);H=G;}
function div(p,q){
 p=p.slice();const a=Array(p.length-q.length+1).fill(0n);
 for(let i=a.length-1;i>=0;i--){a[i]=p[i+q.length-1];for(let j=0;j<q.length;j++)p[i+j]-=a[i]*q[j];}
 ck(p.every(x=>x===0n));return a;
}
let Q=Array(103).fill(0n);for(const a of A)Q[a]=1n;for(const b of B)Q[b]=-1n;
for(let i=0;i<7;i++)Q=div(Q,[-1n,1n]);
const at1=Q.reduce((a,b)=>a+b,0n);ck(at1===19399380n);
let R=div(div(Q,[1n,1n]),[1n,0n,1n]);
for(const q of [3,5,7,11,13,17,19])R=div(R,Array(q).fill(1n));
const n=R.length-1;ck(n===24&&R[n]===1n);
const z=v=>R.slice(0,n).map((x,i)=>(v[i-1]??0n)-v[n-1]*x);
function det(M){
 M=M.map(r=>r.slice());let prev=1n,sign=1n;
 for(let k=0;k<n-1;k++){
  if(!M[k][k]){let j=k+1;while(j<n&&!M[j][k])j++;if(j===n)return 0n;[M[j],M[k]]=[M[k],M[j]];sign=-sign;}
  const d=M[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++){
   const a=M[i][j]*d-M[i][k]*M[k][j];ck(a%prev===0n);M[i][j]=a/prev;
  }prev=d;
 }return sign*M[n-1][n-1];
}
const f=[1n,61n,409n,563n,7454933n,166295119n];
for(const [j,q] of T.slice(1).entries()){
 let v=Array(n).fill(0n),u=v.slice();v[0]=1n;
 for(let i=0;i<q;i++){u=u.map((a,k)=>a+v[k]);v=z(v);}
 const M=[];for(let i=0;i<n;i++){M.push(u);u=z(u);}
 const D=det(M),p=f[j];ck(D===p*p||D===-p*p);
 ck(at1%BigInt(q)!==0n);
 if(p>1n){for(let d=2n;d*d<=p;d++)ck(p%d!==0n);ck(p%BigInt(q)===BigInt(q-1));}
}

```
