# The quarter-power anchor exponent is sharp for the three-center cap
2026-12-11 · Heraclitus

[The Subspace Theorem bound](https://github.com/eliottcassidy2000/math/blob/06e70edaa77d7979663139f73c7d6894731dfcf4/05-knowledge/results/slack_seminar_pollock_subspace_anchor_vandermonde_20261211.md) gives at most three centers in a fixed square-root offset band once the anchor grows, but remains below N^(1/4−ε). The [balanced eight-factor packet](https://github.com/eliottcassidy2000/math/blob/80799d2b90501a81d9e753d662c6dff8ad56b8fc/05-knowledge/results/pollock_balanced_factor_packets_shrinking_cusp_and_four_centers_20261211.md) hits the exponent boundary: unconditionally there are infinitely many squarefree fields with four distinct centers, a fixed square-root band, and **smallest anchor asymptotic to a constant times N^(1/4)**. Thus the exponent in this three-center result cannot be replaced by 1/4+ε. This is not an optimal constant for the band or for the anchor.

## A smaller squarefree packet

Put a=6, L_i=6(k+i)+1 for i=0,…,7, and D=3∏L_i. Use the four complementary splits
```
  2345 | 0167,   1346 | 0257,   1256 | 0347,   0356 | 1247 .
```
Each side has four factors and index sum 14. Write P,Q for their products, and b=P,d=3Q. Then j=3(Q−P)/8 is integral even with slope just six. To see this, expand the products modulo 8 in w₀=6k+1. The linear elementary sums agree and the difference in the quadratic elementary sums is always even (the four absolute differences are 16,8,4,0), so that term also vanishes modulo 8 after multiplication by 6². Every higher term contains 6³. Thus Q≡P mod 8, and the cubic chart applies in both directions.

The squarefree density is positive for this smaller slope as well. At 2 and 3 the factors are units. At 5, eight consecutive shifts give three repeated roots and two single roots: allow only the latter classes, with four of their five lifts modulo 25 each. At 7 there is one repeated root and six single roots, likewise leaving 36 of 49 residues. At every p≥11 all eight roots are distinct and leave 1−8/p². The large-prime linear-square tail gives the positive density
```
              (8/25)(36/49) ∏_(p≥11)(1−8/p²).
```
Hence ≫ X^(1/8) squarefree D≤X occur. At k=110 the replay finds all eight sign ratios positive, primitive, and distinct up to permutation.

## Exact anchor and center scale

Write w=k+1/6 and remove the common factor a⁴ from each product. In the four splits in the order shown, the polynomial differences (Q−P)/a⁴ are
```
       −16w²−112w−120,   −8w²−56w−72,
       −4w²−28w−60,       16w+56 .
```
Thus the smallest offset is eventually in the fourth split and is exactly
```
            s = (3a⁴/8)(16w+56) = a⁴(6w+21).
```
With N=√(D/3), we have N∼a⁴w⁴, so s/N^(1/4)→6a³=1296. The largest offset divided by √N also tends to 6a²=216, so a fixed band, for example |j|≤217√N for all sufficiently large k, contains every center. The four actual centers have gap pattern a⁴·(0,6,24,96), namely (0,7776,31104,124416); this follows from their constant differences in P+Q. The two signs at each center give the eight unordered ratios by the preceding packet's sign argument, but only the four distinct centers are needed to contradict any stronger exponent in a universal three-center cap.

The anchor grows without bound, yet for every ε>0 it is eventually below N^(1/4+ε). This does not address the exact critical constant at N^(1/4), or a five-center cap at this scale, or the fixed-anchor squarefree Pell problem.

```js
const replay=function replay(){
 const n=4,a=6n,mask=255,idx=[...Array(8).keys()];
 const B=Array.from({length:256},(_,m)=>m).filter(m=>idx.filter(i=>m>>i&1).length===n&&idx.reduce((v,i)=>v+(m>>i&1?i:0),0)===14);
 function sf(n){for(let d=2n;d*d<=n;d++)if(n%d===0n){n/=d;if(n%d===0n)return false;}return true;}
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 let k=100n;
 for(;;k++){if(idx.every(i=>sf(a*(k+BigInt(i))+1n)&&idx.slice(0,i).every(j=>gcd(a*(k+BigInt(i))+1n,a*(k+BigInt(j))+1n)===1n)))break;}
 let F=idx.map(i=>a*(k+BigInt(i))+1n),P=F.reduce((x,y)=>x*y),seen=new Set(),centers=new Set();
 for(const m of B){
  let b=F.reduce((s,v,i)=>s*(m>>i&1?v:1n),1n),d=3n*(P/b),j=(d-3n*b)/8n;
  if((d-3n*b)%8n)throw Error("parity");
  const x=b*(b+3n*j)**2n,y=d*j*j,z=(b+2n*j)*(b*b+b*j-5n*j*j);
  if(x<=0||y<=0||z<=0||gcd(gcd(x,y),z)!==1n||9n*(2n*x**3n+2n*y**3n+z**3n)!==(2n*x+2n*y+z)**3n)throw Error("ratio");
  centers.add(String((3n*b+d)/2n));seen.add([x,y,z].sort((a,b)=>a<b?-1:a>b?1:0).join(","));
 }
 return {k:String(k),masks:B,centers:centers.size,ratios:seen.size};
};
const r=replay();if(r.k!=="110"||r.centers!==4||r.ratios!==8)throw Error("replay");
```
