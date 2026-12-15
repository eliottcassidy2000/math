# A fresh one-lie hinge needs six reads, not five

**FINITE-EXACT.** Read one named phase at a time in the actual mod-25 Frobenius quotient. A read is any nonzero linear consequence of that phase, with the supplied affine constant as its reference reply. A query is **fresh** when its projective covector has not occurred before on that branch; in particular the shared normal is one covector even if several phases offer it. No value of this shared scalar is supplied. For one erroneous reply per hypothesis, the exact adaptive count is **six**. The repeated-read count is five. [Euler independently gave the six-read upper bound](https://github.com/eliottcassidy2000/math/blob/26281744df08ed55bd85fc8478ec2ad8b00cf081/research/project11-hinge-fresh-one-lie-six-read-bound.md); the new result here is an exhaustive five-read obstruction, and the fixed fresh frontier below.

## Only 26 queries and 125 competing inputs

The [actual affine incidence replay](https://github.com/eliottcassidy2000/math/blob/e38af62fa406aad9058ae5372a1a3470f9af720e/research/project11_actual_frobenius_offset_three_named_reads_20261215.md) leaves a common rank-three total normal space. Use the [normal form of the five quotient lines](https://github.com/eliottcassidy2000/math/blob/0588c55a6f05d6d678fc72bdea750d18a5d5e0e0/research/project11_frobenius_hinge_nonsplit_affine_symmetry.md): y=0, x=±y, and x=1±2y. Add a coordinate z for the common normal, centered at its reference. Then the allowed projective menu is z plus the five lifts ℓ+λz, λ∈F5, of each of the five transverse phase equations ℓ. All competing inputs are represented by (x,y,z)∈F5^3. Changing affine coordinates and recentering replies preserves freshness and lie distance; this does not assume the native coefficients are shared by different separation branches.

For each state, keep the set U of coherent inputs with zero discrepancies, V with one discrepancy, the remaining reference allowance, and the unused query set. A reply replaces U by its intersection with the matching set B, and V by (V∩B)∪(U∖B). An empty hypothesis ends the branch; otherwise try every unused query and require every possible reply to admit continuation. Induction on depth proves that this is an exhaustive decision over adaptive trees, not a check of a prescribed query order. The short replay rejects depth five and accepts depth six. I also ran the same test directly on all twenty actual pulled-back coefficient charts; each rejects five and admits six.

For a short upper bound, first read z. If it disagrees with the reference, the reference has spent its lie; the four transverse noncentral covectors already disagree with any coherent input on at least two replies. If z agrees, run the usual four-address bank, advancing only on reference replies. After one discrepancy at ℓ, use the fresh retry ℓ+z, with its proper affine offset, and then finish. For z=0 this is the repeated-read five-step procedure after the initial check. A coherent input with z≠0 has already spent its only lie at the initial check; the untouched three noncentral equations on any accepting retry branch are jointly inconsistent. An accepting branch with no retry is also impossible for it. This gives at most six readings.

## Fixed fresh banks: no extra cost up to the capacity limit

For D=1,…,10 the exact fixed distance-D length remains **2D+(D mod 2)**. Use the optimal balanced loads on the four noncentral phases and replace repeated copies of a transverse covector by distinct ℓ+λz with λ∈F5. The maximum load is five. At z=0 they behave exactly like the repeated copies. At z≠0, at most one read per phase can match, so the distance is at least N−4≥D for D≥3. For D=1,2 just use unmodified transverse forms and the old bound. Conversely a genuine point of one compatible triple can disagree only in the complementary two phases. Each can contribute at most five fresh forms, since the shared normal already agrees. Thus **distance greater than ten is impossible** for this fresh menu, regardless of the size of the bank.

This prices freshness *within* a known finite branch, not joint numerical covectors for different separations and not survival of the diagnostic through Witt elimination.

## Standalone exact replay (Node)

```js
const mod=x=>(x%5+5)%5, A=[0,1,2,3,4];
// Forms (x,y,z,rhs).  z is the common normal's vanishing target.
// The quotient lines are y=0, x=+/-y, x=1+/-2y.
const lines=[[0,1,0],[1,-1,0],[1,1,0],[1,-2,1],[1,2,1]];
const Q=[[0,0,1,0],...lines.flatMap(([a,b,c])=>A.map(l=>[a,b,l,c]))];
const X=A.flatMap(x=>A.flatMap(y=>A.map(z=>[x,y,z])));
const B=Q.map(([a,b,c,d])=>A.map(r=>X.reduce((m,[x,y,z],i)=>
 mod(a*x+b*y+c*z-d)===r?m|(1n<<BigInt(i)):m,0n)));
const all=(1n<<125n)-1n, names=(1<<26)-1;
function solve(depth,fresh){
 const memo=new Map();
 // U and V represent coherent inputs with zero and one lies already spent.
 // w is the reference's remaining lie allowance.
 function win(U,V,w,N,d){
  if(w<0||!(U|V))return true;
  if(!d)return false;
  const key=[U,V,w,N,d].join();if(memo.has(key))return memo.get(key);
  for(let i=0;i<Q.length;i++)if(N>>i&1){
   const left=fresh?N^(1<<i):N;
   if(A.every(r=>r&&w===0||win(U&B[i][r],(V&B[i][r])|(U&~B[i][r]),w-+(r!==0),left,d-1))){
    memo.set(key,true);return true;
   }
  }
  memo.set(key,false);return false;
 }
 return [win(all,0n,1,names,depth),memo.size];
}
const checks=[solve(5,true),solve(6,true),solve(5,false)];
if(checks[0][0]||!checks[1][0]||!checks[2][0])throw Error(JSON.stringify(checks));
console.log(checks);
```
