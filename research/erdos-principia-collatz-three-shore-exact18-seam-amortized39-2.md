# Strongly-fresh three-shore Collatz joins: minimum seam 18, amortized charge 39/2

2026-12-22. Extend [Weil's triple joint-wait barrier](https://github.com/eliottcassidy2000/math/blob/b49197f9ed773afeaee25c4a171a0c96dbb46b17/research/weil-principia-collatz-three-shore-fresh-joint-wait-barrier.md) and [Hadamard's pair forced-idle bound](https://github.com/eliottcassidy2000/math/commit/f565a67355137fa8386715945d84b4663f5fb874). This treats the literal distinct-last-valuation triple, not general triple fibers, and the [Principia INV-03 gate](https://github.com/PrincipiaMathOrg/collatz/blob/510467f1350a1c5076a11d21118dc9fefcee12b7/agent-code/collatz-frontier/proof_skeletons.md#sk-inv-stationary-inverse-fiber-extinction) remains read-only and unresolved.

## 1. Exact finite joint seam census up to 20 marks

At a joint zero sort the distinct consumed counts and subtract the smallest to get (0,x,x+y), x,y>0. Each nontrivial joint-zero-to-next-joint-zero seam spends positive marks on each shore (as proved in Weil); hence any pair projection spends at most 19 among seams of total cost B<=20. Initial pair gap is <=B_pair-2 by Hadamard's uniform pair bound on its first nontrivial seam. Therefore x+y<=17. Unlike the <=16 test, a projection may now have more than one zero-to-zero seam: **keep every projected interior zero** (just omit its idle loop). We did so, exploring 31,269,761 pair states over gaps1..17. Their attainable allocations/terminal counts produce exactly:
```
B       14 15 16 17 18 19 20
pair-compatible allocations 1 2 5 10 18 29 47
simultaneously compatible   0 0 0  0  1  3  4
```
Every one of the 112 candidate mark allocations was directly searched with two exact carries (500,494 visited states including failed allocations). The complete feasible table, sorted by initial gaps, terminal gaps sorted after the named transition:
```
cost   initial    additions   terminal
18     (4,1)      (11,5,2)    (2,2)
19     (4,1)      (11,5,3)    (1,2)
19     (4,1)      (11,6,2)    (3,1)
19     (4,1)      (12,5,2)    (2,3)
20     (1,2)      (10,7,3)    (2,2)
20     (4,1)      (11,6,3)    (2,1)
20     (4,1)      (12,5,3)    (1,3)
20     (4,1)      (12,6,2)    (3,2)
```
This is feasibility of an allocation (not number of distinct marked cores). In particular the exact minimum joint seam cost is **18**. Witness from counts (0,4,5) to (11,9,7):
```
(4,0,0),(3,0,0),(1,0,0),(0,0,0),(1,0,0),(1,0,0),
(1,0,0),(0,4,0),(0,1,0),(0,0,1),(0,0,1).
```
This witness has no interior joint zero. Uniformity follows by shifting the minimum count to zero and multiplying all pair carries by a common power of two: integrality modulo3 unchanged. The exact K=44 replay uses only nonnegative powers of two less than 2^45.

## 2. A telescoping potential sharpens the paid waiting slope

Define integer psi on the sorted gap state:
```
psi(2,2)=-3
psi(1,2)=psi(3,1)=psi(2,3)=-1
psi=0 otherwise.
```
For every nontrivial joint seam from state s to s', cost B,
```
2B >= 39 + psi(s') - psi(s).
```
For B<=20 this follows line by line from the complete table. For B>=21 it follows from the range of psi, at most3. This is a global proved lower charge, not an assertion that the mean 19.5 is attainable. The minimum seam of 18 ends at (2,2), from which no cost<=20 starts.

The first joint zero costs >=30 aggregate marks, by Weil's exact finite certificate. A terminal with equal total counts K on all three shores needs >=3 marks after the last joint zero, since its three consumed counts are distinct. With L>=1 joint wait sites the middle seams cost >=(39(L-1)-3)/2 by telescoping. Therefore
```
3K >= 30 + (39(L-1)-3)/2 + 3 = (39L+24)/2,
L <= floor((6K-24)/39).
```
The eventual strongly-fresh triple count has degree <= floor((6K-24)/39)-1 whenever persistent, otherwise eventually zero. The slope of the upper degree bound improves from 3/17 to 2/13. For example K23 has degree<=1 rather than<=2. This is a strict amortized bound even though the exact charge for one seam is lower.

## 3. Uniform growing-budget sparsity

Use Hadamard's forced-idle argument and Kaczynski's adjacent zero-end/start accounting. Each of the two reverse carries has |c|<=2^(K+1) by the contraction recurrence. A nonzero simultaneous idle run has length <=J=floor(log_3 2^(K+1)), since at least one nonzero entering carry must be divisible by 3^length. Before a marked edge with either increment not divisible by3, the idle length is determined exactly by that carry's v_3; in particular a one-mark edge is forced. An edge entering a joint zero from nonzero carries also determines the preceding idle length (the geometric contraction of a nonzero carry must equal its specified negative increment). An edge starting from joint zero has no paid idle run. The initial edge and every joint zero entrance and departure are distinct marked edges: no directly zero-to-zero nontrivial edge at distinct counts is possible, since equality of the positive binary-interval weights on all three shores would require the same starting count. Each of the L visits reserves an entrance and a departure of >=1 mark each. Any remaining ambiguous marked edge costs >=2 marks. Encoding ordered marked additions and which boundaries are zero sites costs at most C_0^K (there are 3K marks across three shores); thus for L joint visits the number of loop-erased cores is at most
```
C_1^K (J+1)^(floor(3K/2)-L+1).
```
The +1 includes terminal nonzero idle length. For a core of length t, its r-depth extensions at L zero slots number binom(r-t+L-1,L-1), bounded by binom(r+L,L) <= C_2^K (r/K)^L (for r>=K and L<=K, using (K/L)^L<=exp(K/e)). L=0 costs only one possible depth. The number of formal words on one shore equals binom(r+K-1,K)>= (r/K)^K. Divide and multiply by3 to bound the number of words participating in a strongly-fresh triple. For r>=K², use L<=2K/13 and absorb K factors and summation into C^K, obtaining
```
fraction <= min(1,(C K^(57/26) / r^(11/13))^K).
```
Thus the fraction tends to zero for K=o(r^(22/57)), with uniform fixed-budget onset at O(K²). Each fixed formal word corresponds to precisely one odd seed residue mod 2^(r+K+1), as the inverse parity/valuation cylinders show; this also bounds conditional density of those actual seeds at fixed r,K. It does not force arbitrary trajectories to enter a small K cylinder. Ordinary triples with only two last valuation colors are not covered.

## 4. Exact replay

```js
const Bmax=20,cap=Bmax-1,K=44;
const W=Array.from({length:2*cap+1},(_,a)=>Array.from({length:cap+1},(_,u)=>2**(K-a)-2**(K-a-u)));
let tables=[],pairStates=0;
for(let gap=1;gap<=cap-2;gap++){
 let seen=Array.from({length:cap+1},()=>Array.from({length:cap+1},()=>new Set)),out=new Set,ct=0;
 function go(a,b,c){
  let T=a+b,ss=seen[a][b];if(ss.has(c))return;ss.add(c);ct++;
  if(c===0&&T&&a!==b+gap)out.add(a+","+b);
  let va=W[a],vb=W[b+gap];
  for(let u=0;u<=cap-T;u++)for(let v=0;v<=cap-T-u;v++){
   if(!u&&!v&&!c)continue;let x=c+vb[v]-va[u];if(x%3===0)go(a+u,b+v,2*x/3)
  }
 }
 go(0,0,0);tables[gap]=out;pairStates+=ct;
}
if(pairStates!==31269761)throw Error("pair-state count");
const w=(a,u)=>2**(K-a)-2**(K-a-u);let cand=[],surv=[],states=0;
for(let B=1;B<=Bmax;B++)for(let x=1;x<=16;x++)for(let y=1;x+y<=17;y++)
 for(let a=1;a<B-1;a++)for(let b=1;b<B-a;b++){
  let c=B-a-b;if(!tables[x].has(a+","+b)||!tables[y].has(b+","+c)||!tables[x+y].has(a+","+c))continue;
  let f=[a,x+b,x+y+c];if(new Set(f).size<3)continue;cand.push([B,x,y,a,b,c])
 }
for(let row of cand){
 let [B,x,y,a,b,c]=row,fin=[a,x+b,x+y+c],memo=new Set(),ans;
 function go(A,d,e,path){
  if(path.length&&d===0&&e===0){if(A.every((x,i)=>x===fin[i])){ans=path;return true}return false}
  let k=A.join()+","+d+","+e;if(memo.has(k))return false;memo.add(k);
  for(let u=0;u<=fin[0]-A[0];u++)for(let v=0;v<=fin[1]-A[1];v++)for(let t=0;t<=fin[2]-A[2];t++){
   if(!u&&!v&&!t&&!d&&!e)continue;let X=d+w(A[1],v)-w(A[0],u),Y=e+w(A[2],t)-w(A[0],u);
   if(X%3===0&&Y%3===0&&go([A[0]+u,A[1]+v,A[2]+t],2*X/3,2*Y/3,[...path,[u,v,t]]))return true
  }return false
 }
 if(go([0,x,x+y],0,0,[]))surv.push({row,fin,path:ans});states+=memo.size
}
if(cand.length!==112||surv.length!==8||states!==500494)throw Error("joint census");
const psi=(x,y)=>x===2&&y===2?-3:(x===1&&y===2||x===3&&y===1||x===2&&y===3)?-1:0;
for(let {row,fin} of surv){let [B,x,y]=row,S=fin.slice().sort((a,b)=>a-b);if(2*B<39+psi(S[1]-S[0],S[2]-S[1])-psi(x,y))throw Error("potential")}
console.log(surv);
```

## Three archival mechanisms
- [September THM-4482 ranks as tensions](https://github.com/eliottcassidy2000/math/commit/60dfaba2c95a5f1ccab5f2d6bcfe25ef9f2313af): periodic corrections price a cycle mean in a strategy cube. Here the finite gap potential prices an actual joint seam, not the original Collatz strategy.
- [July sharp-F3 signed telescoping](https://github.com/eliottcassidy2000/math/commit/24e2a7a1917ac6c0e241c6be1c49505c2c56e142): the signed correction removes an artificial cumulative error; our gap potential telescopes exactly across long waits.
- [July quantized seven-tile wall](https://github.com/eliottcassidy2000/math/commit/42dc07e9b4e53eb3cdf3192f9b702845670c3500): a finite quantized cost threshold can be stronger than a density estimate. Here the 18-mark minimum alone is weaker than the amortized 39/2 paid seam.

No universal Collatz descent or termination claim.
