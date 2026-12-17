# Repeated prime factors add a compulsory stack to noisy proper-row wedge recovery

[Cauchy's squarefree theorem](https://github.com/eliottcassidy2000/math/blob/ff86770152140f9d66974c048fd1823b5fa43d49/research/squarefree-zero-wedge-proper-row-sharp-bank-arbitrary-primes.md) optimizes a folded multiplication-zero column bank with both the unit and the full-modulus row removed. Here is the corresponding exact reduction for **arbitrary** moduli (n=prod p_i^{e_i}). A column of threshold u reads (1_{u|d}) on proper nonunit divisor row d, with capacity (m(u)=φ(u)/2) for u>2 and (m(2)=1), as in [the all-rows theorem](https://github.com/eliottcassidy2000/math/blob/7e26c91a9787bc2964bab7212368b4c1db460d72/research/modular-zero-wedge-minimal-valuation-column-banks.md). Distance D corrects t wrong bits and s erasures when D≥2t+s+1.

**Mixed nonsquarefree case:** choose D copies of each pure threshold (p_i^k), (2≤k≤e_i), and then an optimal first-level singleton/pair bank. This is optimal and feasible iff both of the following hold:
- (D≤m(p_i^2)) for each repeated prime i;
- (D≤s_1+s_2), where (s_1≤s_2≤…≤s_r) are the sorted singleton capacities (m(p_i)).

For r≥3 the first-level cost is exactly Cauchy's squarefree formula. For r=2 and n nonsquarefree it is (D+max(lceil D/2ceil,D-s_1)). Add (Dsum_i(e_i−1)) to that cost. For example mod 18 an erasure costs **five** columns and mod 45 one wrong bit costs **eight**. But mod 12 one erasure is already impossible, even with the unit row omitted: threshold 4 has only one physical copy.

## Lower bound and sufficiency

For any mixed n, adjacent pure rows (p_i^{k-1},p_i^k) are both retained for every (k≥2). They differ on **exactly** the threshold (p_i^k). Higher powers have nondecreasing capacity, so testing the squares suffices for feasibility of this compulsory stack.

Two different singleton rows force (a_i+a_j≥D), with (a_i) chosen copies of type (p_i). When (p_ip_j<n), compare row (p_j) with row (p_ip_j): only threshold (p_i) and threshold (p_ip_j) differ. Reverse i,j to get the pair quota (w_{ij}≥D-min(a_i,a_j)), after capping singleton counts at D. In the mixed nonsquarefree case every such product is proper (even if there are only two primes). The lower-bound types are disjoint from the high pure stack. Pair capacities are at least (max(s_i,s_j)), and (a_i+a_j≥D) ensures the tight pair quota fits. For r=2, the total first-level cost at tight quota is (D+max(a_1,a_2)); minimization gives the value above.

These requirements suffice for any two rows. If they differ at a pure power of height ≥2, its D copies already distinguish them. Otherwise differing coordinates toggle only between 0 and 1 in valuation. For incomparable rows, one singleton from each difference gives the two-singleton quota. For comparable rows (d<e) in divisibility order, choose a new first-level prime (p_i) in e and some different prime (p_j) already in the nonunit row d. The singleton (p_i) and pair (p_ip_j) give the required distance. No threshold on three primes, nor a higher mixed power, is needed.

For a pure prime power (p^e), retained valuation rows are 1,…,e−1. Thresholds (p^2,…,p^{e-1}) are independently forced by adjacent rows, and D copies of each suffice; no first-level read matters. There is no read requirement if at most one row remains. For a product of two distinct primes, only the two singleton rows remain, so D reads suffice exactly when their total capacity is ≥D. This separates both boundary cases from the nonsquarefree two-prime formula.

## Replay

The constructive bank and sufficiency checks through n=180 and D=10 produce 1,057 feasible cases, including the two examples above and the expected one-erasure bank at 42.

```js
const ans=(()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a;
function factor(n){let A=[];for(let p=2;p<=n;p++)if(n%p===0){let a=0;while(n%p===0){n/=p;a++;}A.push([p,a]);}return A;}
function read(n,d){
 const F=factor(n),r=F.length,D=Array.from({length:n-2},(_,i)=>i+2).filter(x=>n%x===0);
 const U=Array.from({length:n>>1},(_,i)=>n/gcd(n,i+1));
 const C=u=>U.filter(x=>x===u).length;
 if(D.length<2)return [];
 const A=[];
 if(r===1){
  const [p,a]=F[0];for(let i=2;i<a;i++)for(let j=0;j<d;j++)A.push(p**i);
 }else{
  for(const [p,a] of F)for(let i=2;i<=a;i++)for(let j=0;j<d;j++)A.push(p**i);
  const s=F.map(([p])=>[C(p),p]).sort((a,b)=>a[0]-b[0]);
  if(d>s[0][0]+s[1][0])return null;
  if(r===2&&F.every(x=>x[1]===1)){
   for(let j=0;j<d;j++)A.push(j<s[0][0]?s[0][1]:s[1][1]);
  }else{
   const m=Math.min(d,Math.max(r>=3?s[r-3][0]:0,Math.ceil(d/2),d-s[0][0]));
   for(const [cap,p] of s)for(let j=0;j<Math.min(cap,m);j++)A.push(p);
   for(let i=0;i<r;i++)for(let j=i+1;j<r;j++)
    for(let k=0;k<d-Math.min(s[i][0],m);k++)A.push(s[i][1]*s[j][1]);
  }
 }
 if(A.some(u=>A.filter(v=>v===u).length>C(u)))return null;
 for(let i=0;i<D.length;i++)for(let j=i+1;j<D.length;j++)
  if(A.filter(u=>(D[i]%u===0)!==(D[j]%u===0)).length<d)throw Error([n,d,D[i],D[j]]);
 return A;
}
let count=0;for(let n=4;n<=180;n++)for(let d=1;d<=10;d++)if(read(n,d))count++;
return [count,read(18,2),read(45,3),read(12,2),read(42,2)];
})();
if(JSON.stringify(ans)!=="[1057,[9,9,2,3,6],[9,9,9,3,5,5,15,15],null,[2,3,7,6,14,21]]")
 throw Error("proper-row bank replay");
```
