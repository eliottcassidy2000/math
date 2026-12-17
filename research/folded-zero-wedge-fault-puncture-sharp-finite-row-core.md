# The fault-obstructed proper rows live in a finite initial core

Cauchy's [repeated-factor surcharge](https://github.com/eliottcassidy2000/math/blob/8df9805b62ff6143f7b16bbdd4cf23e8b88b5da7/research/zero-wedge-proper-row-general-modulus-prime-power-surcharge.md) fixes the row set and optimizes the column bank. Here we relax the row set: keep as many proper divisor rows as possible, then minimize physical folded columns. This can restore a target distance even if the full row family fails.

Use rows identified by proper divisors a>1; folded physical columns are x=1,…,floor(n/2), with one bit for n|ax. The one-positions for row a are the multiples of n/a; their number is floor(a/2). The intersection of the one-positions for rows a,b is the row at gcd(a,b). Therefore the full-bank Hamming distance is exactly
[
\Delta(a,b)=\lfloor a/2\rfloor+\lfloor b/2\rfloor-2\lfloor\gcd(a,b)/2\rfloor.
]
No subset of the bank can increase this distance. To retain the maximum row count at target distance d, form the graph on proper divisor rows with edges Δ<d and take a largest independent set. Every independent set is feasible on the full folded bank.

**Sharp finite core.** Assume 2≤a<b and d≥2. If a does not divide b, gcd(a,b)≤a/2, hence Δ≥floor(b/2). If a divides b, then Δ=floor(b/2)−floor(a/2) and a≤b/2. Thus b≥4d−2 gives Δ≥d. For b=4d−3 odd, a≤b/3, which gives Δ≥2d−2−floor((4d−3)/6)≥d. So every conflict is within the labels ≤4d−4, and every higher proper row can always be kept in the full bank. The pair (2d−2,4d−4) has distance d−1 and occurs as proper rows e.g. at modulus 8d−8, so the universal endpoint cannot be lowered. This does not claim that a small selected column bank can retain all high rows automatically.

For d=2 the universal conflict graph is just 2—4, so only one removal is ever needed, exactly when 4 is a proper divisor. For d=3 the universal edge list is 2—3, 2—4, 2—6, 3—6, 4—8. At 36, retaining 2 and deleting 4 needs seven columns for one erasure; retaining 4 and deleting 2 needs only six. At 42, for one wrong report, keep one of 2,3,6 and all of 7,14,21. Only the choice 6 permits seven reads. Thus the best row subset cannot in general be picked by counting rows alone.

| Modulus | Distance | Largest retained row set | Minimum folded columns among those row sets | Count of labelled optimizing row-set/bank pairs |
|---:|---:|---:|---:|---:|
| 36 | 2 | 6 | 6 | 6 |
| 36 | 3 | 5 | 9 | 33 |
| 42 | 3 | 4 | 7 | 180 |

Three archive connections: [Berggren divisor twins](https://github.com/eliottcassidy2000/math/commit/29ef916ab4a58518154e6cc8ebac25821b74c662) retain a named divisor choice; [Golay from six-run cut minima](https://github.com/eliottcassidy2000/math/commit/bca494e71c5e9bc59fb3dfdf7bdc03e1612c2190) retains only the decisive low-distance tests; [terminal Möbius decoder](https://github.com/eliottcassidy2000/math/commit/a689fe569edc7cc22cadf14a3c937a3f1c49ad1f) recovers the primitive coordinate before making a quotient. The three links are proof design analogies, not number implications.

```js
const G=(a,b)=>b?G(b,a%b):a,F=x=>Math.floor(x/2),D=(a,b)=>F(a)+F(b)-2*F(G(a,b));
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n};
for(const [n,d] of [[36,2],[36,3],[42,3]]){
 let v=Array.from({length:n-2},(_,i)=>i+2).filter(a=>n%a===0);
 let b=-1,rows=[];
 for(let m=0;m<2**v.length;m++){
  let s=v.filter((_,i)=>m>>i&1);
  if(s.length<b||s.some((x,i)=>s.slice(i+1).some(y=>D(x,y)<d)))continue;
  if(s.length>b){b=s.length;rows=[]} rows.push(s);
 }
 for(const s of rows){
  let v=Array.from({length:F(n)},(_,i)=>i+1),P=[];
  for(let i=0;i<s.length;i++)for(let j=i+1;j<s.length;j++)P.push(v.reduce((m,x)=>m|(((s[i]*x%n===0)!==(s[j]*x%n===0))?1<<(x-1):0),0));
  let k=99,c=0,w=0;
  for(let m=0;m<2**v.length;m++){let h=pc(m);if(h>k||P.some(a=>pc(a&m)<d))continue;if(h<k){k=h;c=0;w=m;}c++;}
  console.log({n,d,s,k,c,w:v.filter(x=>w>>(x-1)&1)});
 }
}
```
