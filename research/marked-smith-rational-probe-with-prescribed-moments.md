# A sharp rational probe rate with low moments already marked

[Erdős's exact rational read](https://github.com/eliottcassidy2000/math/blob/dffdcc29cfe848ea7634263e1629bb4c9624d31c/research/marked_smith_exact_rational_probe_rank_threshold_20261215.md) distinguishes all rank-n integer exponent multisets when n<a+b, for a reduced positive parameter a/b≠1. Here the rank and the first m−1 ordinary moments are supplied for free. For every m≥1 a collision requires
```
n >= m max(a,b) + min(a,b).
```
The threshold is exact for m=1,2,3,4,5. Thus with the first four moments fixed the first possible collision has rank 5 max(a,b)+min(a,b), not a+b. These are statements about integer multisets at a queried phase, not a simultaneous realization by two marked orders.

## Lower bound

By reflecting exponents one may assume a>b. The signed difference P has order at least m at 1, after shifting the supports by a common monomial if necessary. By Gauss's lemma P=(b x−a)Q with Q integral and with order at least m at 1. Write q_i for its coefficients including exterior zeroes. Put M=Σ max(q_i,0), which also equals its negative mass, and let r be the number of maximal **contiguous** strictly positive or strictly negative runs, treating zero as a break.

The positive and negative multisets of Q, of rank M each, agree through moment m−1. If M<m they would agree through moment M, which by Newton identities forces equality. Thus M≥m. Also r≥m+1: ignoring zeros, if there are s<m sign changes, put the s roots of a polynomial strictly between the successive supports of opposite sign. Orient it so its value has the sign of the coefficients at all nonzero coefficients. Then its pairing with Q is strictly positive, contradicting vanishing of all moments below m.

In each positive run [l,r'], summing the negative of P's coefficients contributes at least
```
(a−b) sum_(i=l..r') q_i + b q_(r') − b q_(l−1).
```
This is a lower bound on negative mass on those indices even if some individual coefficients of P there are nonnegative. Each positive run end pays at least b. Every negative run also pays at least b at the index after its end: if that index starts a positive run this is already the term −b q_(l−1), and if it is zero this is an additional outside coefficient of P. These charges do not double count. Consequently
```
mass_-(P) >= (a−b) M + b r >= (a−b)m + b(m+1) = ma+b.
```
Since P(1)=0, its negative mass equals its positive mass and does not exceed the rank n.

## Sharp examples

Take Q=Σ x^u−Σ x^v with the following support pairs. Each is a degree-(m−1) equal-moment pair by direct sums; the rank and signed contiguous-run counts are m and m+1. All nonzero coefficients are ±1. On such Q the run calculation is an equality, so (bx−a)Q gives the collision on precisely ma+b exponents. A common shift can remove zero exponents, and common padding supplies all larger ranks. Reflection gives b>a.

- m=1: (0) and (1).
- m=2: (0,3) and (1,2).
- m=3: (0,4,5) and (1,2,6).
- m=4: (2,3,14,15) and (0,8,9,17).
- m=5: (0,23,24,61,62) and (6,7,44,45,68), which are reflected about 34. The centered first and third powers sum to zero.

This leaves a specific combinatorial question: which higher m admit ideal equal-power pairs whose signed contiguous runs are exactly m+1? For a>b equality in the general lower bound requires both M=m and r=m+1, as well as equality in the run charges. This is stronger than existence of an unrestricted ideal equal-power pair.

```js
const rows=[[[0],[1]],[[0,3],[1,2]],[[0,4,5],[1,2,6]],[[2,3,14,15],[0,8,9,17]],[[0,23,24,61,62],[6,7,44,45,68]]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let m=1;m<=rows.length;m++){
 const [u,v]=rows[m-1]; const q=Array(1+Math.max(...u,...v)).fill(0);
 for(const i of u)q[i]++;for(const i of v)q[i]--;
 for(let j=0;j<m;j++)if(q.reduce((s,c,i)=>s+BigInt(c)*BigInt(i)**BigInt(j),0n)!==0n)throw Error("moment");
 if(q.some(c=>Math.abs(c)>1)||q.filter((c,i)=>c&&Math.sign(c)!==Math.sign(q[i-1]??0)).length!==m+1)throw Error("run");
 for(let a=2;a<=30;a++)for(let b=1;b<a;b++)if(gcd(a,b)===1){
  const p=Array.from({length:q.length+1},(_,i)=>b*(q[i-1]??0)-a*(q[i]??0));
  if(p.reduce((s,c)=>s+Math.max(0,c),0)!==m*a+b)throw Error("mass");
  const E=p.length-1;
  if(p.reduce((s,c,i)=>s+BigInt(c)*BigInt(a)**BigInt(i)*BigInt(b)**BigInt(E-i),0n)!==0n)throw Error("probe");
 }
}

```
