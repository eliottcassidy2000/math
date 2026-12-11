# The first two integer overlap layers and their mod-five skew

**Proved (address geometry only).** Fix d≥1 and a constant excess allowance C<2 over the continuous determinant-d threshold √(2dn). For all sufficiently large rows, existence of a determinant-d pair with both address costs ≤√(2dn)+C is equivalent to one of the explicit families below. Their number of columns in X≤n<2X is of order √X when C>1, with residue-class constants. In particular, the first integer layer has **only seven-address fans at d=5**, although the two determinant-five residue types are equally weighted in the Haar pair law. After the next layer enters, the integer fan fraction becomes 3/5, not 1/2.

Extend the [sharp integer one-unit penalty](nemenyi_erdos699_integer_budget_penalty_near_fan_thresholds_20261211.md). For each row let Y=floor(√(2dn)+C). Write u=nh−qj when h/q is a reduced address. In the table Q is a growing positive integer, D=dn, and the two addresses are 0/1 and d/Q. In each row retain only Q with d|D and gcd(Q,d)=1. The usual column and fraction ranges are automatic for sufficiently large Q.

| Allowed excess C | Y | j | D |
|---|---:|---:|---:|
| C>1 | 2Q | 2Q−2 | 2Q(Q−1) |
| C>3/2 | 2Q | 2Q−3 | Q(2Q−3) |
| C>3/2, or C=3/2 and u=1 | 2Q+1 | 2Q−1 | Q(2Q−1)+u, u∈{−1,0,1} |

Interpret the displayed Y as the pair's minimum integer budget. For these families, when included in this range C<2, it also equals the floor previously defined, since decreasing the floor by one falls below the universal determinant-d lower bound and increasing it by one would require C≥2. Below and at C=1 there are no columns for sufficiently large n.

## Proof

Use the defect identity from the one-unit penalty. If a≤b are the denominators, set t=Y/2−b and r_1=Y−2a−|u_a|. Here a≥1, t≥0 is half integral, and r_1≥0 is integral. The bounded-excess localization gives a,t,r_1=O_C(1); the large-denominator residual is also bounded. Consequently

    Y−√(2dn) = a+t+r_1/2+O_C(1/Y).

Since C<2 is fixed, the only possible triples (a,t,r_1) are (1,0,0), (1,0,1), and (1,1/2,0), respectively. Now a=1 implies its address is 0/1, so u_a=−j. The denominator b is Q=floor(Y/2). The positive determinant is `D=Qj+u_b`, with |u_b|≤2t, proving the table except at the cutoff equalities. For (1,0,0) the exact difference 2Q−√(4Q²−4Q) exceeds 1 and tends to it. For (1,0,1) the analogous gap `2Q−√(4Q²−6Q)` exceeds 3/2. In the odd case the gap is at most 3/2 exactly when `4Q²−2Q+2u_b ≥ (2Q−1/2)^2`, so only u_b=1 enters at equality. Conversely the data in the table give the two indicated address costs and satisfy the gap conditions for all sufficiently large Q.

## Asymptotic census and the arithmetic skew

For each table line or fixed u, let R be the number of admissible residue classes Q modulo d. Then the column count for that family is

    (1−1/√2) · R/√d · √X + O_d(1).

Indeed Q ranges from √(dX/2)+O_d(1) to √(dX)+O_d(1), and the conditions are periodic modulo d. The families do not double-count sufficiently large columns. The first line has even j. The remaining lines have odd j, which determines Q separately in either family; expressing D in terms of that odd j gives j(j+3)/2 in the even-budget line and j(j+1)/2+u in the odd-budget line. These cannot coincide for growing j. Within the odd line, different u give different n.

On the first layer 1<C<3/2 the only congruence is d|2(Q−1) with Q a unit, so R=2 if 4|d and R=1 otherwise. At d=5 it forces Q≡1 mod 5. By [Fermat's index-five classification](https://github.com/eliottcassidy2000/math/commit/31d3dca4135eaa5a2d386593bc93c6500c459059), this is the seven-address type, characterized by the two vectors being congruent up to sign modulo 5. Our pair has coefficient columns (1,0),(Q,5) in (q,h), so this condition is exactly Q≡±1 mod 5.

For 3/2<C<2, the even-budget slack line gives Q≡4; the odd-budget line has residues Q≡1,2 at u=−1, Q≡3 at u=0, and no residues at u=1. Thus among five equal-weight residue families, three give seven addresses and two give the six-address index-five packet at this budget. The latter two families were absent from the first integer layer. At C=3/2 the d=5 count is still unchanged. Since the scaled budgets here tend down to √10, they are eventually below √12, so the packet classification applies all the way through. This is not a count of prime witnesses.

## Replay

Check 31,482,000 column-cutoff instances for d=1,…,8 at C=1.25,1.5,1.75, in rows 1000≤n<2500. The direct address enumeration agrees exactly with the residue-family prediction; at d=5 the three counts are 6, 6, 30.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function cutoff(n,d,c){let Y=Math.floor(Math.sqrt(2*d*n)+c/4);while((4*Y-c)**2>32*d*n)Y--;while((4*(Y+1)-c)**2<=32*d*n)Y++;return Y}
const report=[];
for(let d=1;d<=8;d++)for(const c of [5,6,7]){
 const exact=new Set(),pred=new Set();
 const set=(S,n,j)=>{if(n>=1000&&n<2500&&j>=1&&2*j<=n)S.add(n+":"+j)};
 for(let Q=1;Q<=150;Q++)if(gcd(Q,d)===1){
  function add(N,j){if(N%d===0)set(pred,N/d,j)}
  add(2*Q*(Q-1),2*Q-2);
  if(c>=6)for(const u of c===6?[1]:[-1,0,1])add(Q*(2*Q-1)+u,2*Q-1);
  if(c===7)add(Q*(2*Q-3),2*Q-3);
 }
 for(let n=1000;n<2500;n++){
  const Y=cutoff(n,d,c),A=Array.from({length:(n>>1)+1},()=>[]);
  for(let q=1;2*q<=Y;q++)for(let h=0;2*h<=q;h++)if(gcd(h,q)===1){
   const R=Y-2*q,L=Math.max(1,Math.ceil((n*h-R)/q)),U=Math.min(n>>1,Math.floor((n*h+R)/q));
   for(let j=L;j<=U;j++)A[j].push([q,h]);
  }
  for(let j=1;j<A.length;j++){
   let B=A[j],found=false;
   for(let i=0;i<B.length;i++)for(let k=i+1;k<B.length;k++)
    if(Math.abs(B[i][0]*B[k][1]-B[i][1]*B[k][0])===d)found=true;
   if(found)set(exact,n,j);
  }
 }
 for(const z of new Set([...exact,...pred]))if(exact.has(z)!==pred.has(z))throw Error([d,c,z,exact.has(z)]);
 report.push([d,c,exact.size]);
}
console.log(report);
```
