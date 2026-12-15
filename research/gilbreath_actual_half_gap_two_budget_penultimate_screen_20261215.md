# Actual half-gaps: a two-budget test for the shared penultimate rail

**Proved necessary condition**, with an exact finite stress test. This answers a different version of the question from the [pinned-wall first-charge gate](https://github.com/eliottcassidy2000/math/blob/545c225cf28ddb9aeebc42dd0b3c284e213acf92/research/ramanujan_gilbreath_penultimate_first_charge_gate_20261215.md) and its [residue refinement](https://github.com/eliottcassidy2000/math/blob/e42d03a77ba81edc083039be5d9142006ad8612b/research/gilbreath_first_penultimate_rail_charge_and_mod8_screen_20261215.md). It takes actual nonnegative integer half-gaps, or any exact later row. No ceiling at 2, fixed zero pattern, or restriction to three active rails is needed. The input also includes proposed upper bounds for both parents' deficits from their all-plus ceilings. This does not determine those budgets for future prime data or prove a wall bound.

## Test

Take adjacent targets A=(K,0) and B=(K,1), in (depth,start) notation. At a tested depth j<K, the shared penultimate rail ends at leaf K and starts at n=K-j. Write S,T for the all-plus values of its left and right parents, i.e. the binomial sums of order j−1 starting at n and n+1. Let D_A,D_B be upper budgets for (all-plus ceiling minus actual height)/2. For a positive subtraction at that node, at least one of the following tests must pass:

- Find an integer q in [1,min(S,T)] with q=S mod 2, and use u=(S−q)/2, v=0.
- Find an integer q in the same interval with q=T mod 2, and use u=0, v=(T−q)/2.

In either case require both
```
(n+1)u + v + q ≤ D_A
n(n+1)u/2 + (n+1)v + nq ≤ D_B.
```
These are affine inequalities in one scalar; intersect the resulting interval with the prescribed parity, without iterating over q. The right-min branch always takes the smallest positive q of the right parity. The left-min branch takes the largest admissible q for n≥3; for n=2 its bounds can run in opposite directions. Failure at every depth in a band certifies no positive subtraction on that portion of the rail. A band 1,…,J reads only the last J+1 actual seed values relevant to the rail and needs O(J²) arithmetic to form the two Pascal diagonals; no comparison signs are computed. If a short exact initial band is already available, restart from its top exact row and recompute the two ceilings. Do not transfer the absolute deficit budgets unchanged across a reset of the ceilings.

## Proof

Allow plus or absolute difference at each node, so the ordinary prime half-gap difference table is included. At an abs node with parents L,R the local charge is min(L,R), since |L−R|=L+R−2 min(L,R); at a plus node it is zero. The half-defect at any node equals the sum of ancestor charges weighted by Pascal path counts. Let u,v first be the actual half-defects of the two parents under test. Their charges contribute at least the stated coefficient times u or v to each target: sum over paths through each intermediate parent. If an ancestor lies in both parent cones the two groups of paths are disjoint (they pass through different vertices at the same depth). The multiplicities of left parent, right parent, current gate are (n+1,1,1) in A and (binom(n+1,2),n+1,n) in B. The current gate is not counted in either parent half-defect. With q=min(S−2u,T−2v)>0, the two inequalities follow. If the left is the smaller parent, resetting v to zero preserves that ordering, keeps q, and weakens both budget inequalities; the right-min argument is symmetric. This is a relaxation of what the overlapping inputs can realize. It gives a one-sided test, not a construction or an equivalence.

## Two decisive examples

1. A raw all-plus charge screen is unsound on actual input once earlier mixed marks are allowed. The first five actual half-gaps from p=3 are (1,1,2,1,2). At K=3,j=2, S=T=3. Mark abs at depth 1 start 2 and at depth 2 start 1; take plus elsewhere. Then the tested gate reads (3,1), pays 1, and the two final heights are (7,6), versus all-plus (11,12). The budgets (2,3) reject a naive charge of 3 in A, but the test correctly allows q=1. The witness is a mixed-sign table on genuine prime input, not a claim that the whole ordinary abs table has these two heights.
2. The relaxation is not sufficient. With K=3 and seed (1,2,2,2,1), the tested parents have all-plus values (4,4). Budgets (3,4) pass via q=2, v=1. But the right parent is a gate on (2,2) and can in fact only have height 4 or 0. Likewise the left parent, also on (2,2), is 4 or 0. A positive subtraction needs both 4 and then A spends at least 4. Local attainability of the relaxed q, not Pascal multiplicity, is missing.

## Exact finite check

Exhaust all mixed tables on the union of two adjacent depth-K cones for K=3,4 and every seed in {1,2}^(K+2). Mark whether any shared penultimate gate at depths 2≤j<K has a positive subtraction. Compare every integer budget pair from zero through half the all-plus ceilings. Of 12,116 pairs the screen rejects 5,576, including no attainable pair; 208 passing pairs are not realizable. This is a check of the formula, not an arithmetic extrapolation. Replay in a JS shell (the loop over q is just for these tiny instances):

```js

function run(g,K,visit){
 const rail=(j,i)=>j>=2&&j<K&&i===K-j;
 function row(a,j,i,ds,mark){
  if(j>K){visit(a[0],a[1],mark);return;}
  if(i===a.length-1){row(ds,j+1,0,[],mark);return;}
  const l=a[i],r=a[i+1],q=Math.min(l,r);
  row(a,j,i+1,[...ds,l+r],mark);
  if(q)row(a,j,i+1,[...ds,Math.abs(l-r)],mark||rail(j,i));
 }
 row(g,1,0,[],false);
}

function screen(S,T,n,A,B){
 for(let q=1;q<=Math.min(S,T);q++) for(const [u,v] of [[(S-q)/2,0],[0,(T-q)/2]]){
  if(!Number.isInteger(u)||!Number.isInteger(v)) continue;
  if((n+1)*u+v+q<=A && n*(n+1)/2*u+(n+1)*v+n*q<=B) return true;
 }
 return false;
}
let checked=0,rejected=0,falsePos=0,strong=[], loose=[];
for(let K=3;K<=4;K++)for(let mask=0;mask<(1<<(K+2));mask++){
 const g=Array.from({length:K+2},(_,i)=>1+(mask>>i&1));
 let S=g, C=[];
 for(let j=1;j<=K;j++){
  let n=K-j;if(j>=2&&n>0)C.push([S[n],S[n+1],n]);
  S=S.slice(1).map((y,i)=>S[i]+y);
 }
 const pts=new Set();run(g,K,(a,b,m)=>{if(m)pts.add([(S[0]-a)/2,(S[1]-b)/2].join());});
 const p=[...pts].map(x=>x.split(",").map(Number));
 for(let A=0;A<=S[0]/2;A++)for(let B=0;B<=S[1]/2;B++){
   const pred=C.some(([s,t,n])=>screen(s,t,n,A,B));
   const real=p.some(([a,b])=>a<=A&&b<=B);
   const scalar=C.some(([s,t,n])=>Math.min(s,t)<=2*A && n*Math.min(s,t)<=2*B);
   if(real&&!pred)throw Error(JSON.stringify({g,A,B,C}));
   checked++;if(!pred)rejected++;if(pred&&!real){falsePos++;if(loose.length<3)loose.push({g,A,B,C})}
   if(scalar&&!pred&&strong.length<3)strong.push({g,A,B,C});
 }
}
console.log({checked,rejected,falsePos,strong,loose});
```

## Transfer and next test

The useful common structure is the first shared branch of two overlapping cones: a predecessor's charge is allocated once per actual path, not once per read. In the [two-edge wide band](https://github.com/eliottcassidy2000/math/blob/0a638af6e21fd38736305fab64693d2f5628a588/research/gilbreath_near_dyadic_two_edge_wide_band_exact_repair_20261215.md) a nonoverlap argument forces several predecessor charges to vanish; the present filter instead budgets their possible effects when actual magnitudes are unequal. Refine by imposing the two parents' attainable height sets for the first few eligible depths. The (2,2) example shows why adding another parity bit from the seed is not by itself an attainable-height theorem.
