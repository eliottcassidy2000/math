# An exact first-crossing compiler for the separated mixed bank, with exponential truncation error

2026-12-25. This strengthens the [all-budget upper bound 0.759053](https://github.com/eliottcassidy2000/math/commit/7d68928bff9cb6e28238196579435ec616e8f45a) on the [mixed-root residue compiler](https://github.com/eliottcassidy2000/each-problem/commit/449039e8d00e7daf7a40b0cc0f5d58fc5b596728). The virtual prefix from shifted zero is not merely an upper-bound device. It provides a much smaller exact union computation, with a convergent first-crossing density series. The guard still grows with the surplus budget.

## 1. Exact identity for the source set
Use U=n+1 and split flag ε∈{0,1}. For q=0 allow V=0, L=0; for q≥1 let (V,L) be the endpoint and odd count of a negative-side shifted inverse prefix from zero starting with E, ending in O, and containing q evens. Write B_{q,ε,V}(D) for those U∈Z_3 such that the integer-affine target
    U_1=2^(q+ε) U−V
admits a legal inverse word crossing S=3^d/2^h>2^(q+ε) for the first time, with d≤D reverse odds. Then the source union of the separated mixed compiler with extra odds ≤D is exactly
    B_D=∪_(ε allowed)∪_q∪_V B_{q,ε,V}(D).

The previous proof gave the forward inclusion except for making the crossing first: truncate its legal inverse suffix at the initial strict crossing, preserving its root-side prefix and giving no larger d. For the converse, concatenate the named q-even, L-odd negative prefix and the legal d-odd suffix at U_1. Applied to the virtual target (3/2)^L 2^ε U, the initial L reverse odd legality is identical to the prefix from zero and the intermediate site is exactly U_1. The entire word thus has d+L odds and p=q+(h−d) evens. Its shifted residue, after offsetting the even exponents by −L and inserting ε, is a tuple with A∈Z_3 and U≡A mod3^d exactly as in the original compiler. Indeed reverse legality is equivalent to the endpoint congruence. The strict crossing inequality implies p+ε<d log_2(3/2), as required. The original compiler's window bound for negative exponents applies to this tuple as well (cluster its extra terms, then use A∈Z_3). Hence a sufficiently separated original target word, with split allowed only when its first chronological even permits it, has the corresponding legal smaller-origin word. The q=0 case is the same with no virtual prefix. For each D the word-length and positivity guard is the source compiler's existing finite guard.

Note this is an equality of 3-adic residue unions, not an assertion that every fixed sparse word qualifies for all D simultaneously.

## 2. Exponential convergence to the all-D union
For a first-crossing word with d>D, its time h exceeds D. Under the quadratic tilt (odd probability 3/4, even 1/4), let Z_h=log S_h and μ_*=E Z_1=(3/4)log(3/2)−(1/4)log2>0. The expected legal first-hit weight of words with time >D is exactly E_tilt[S_τ^(-2) 1_(τ>D)]. Therefore for threshold 2^g it is at most
    4^(−g) P_tilt(τ_g>D) ≤ 4^(−g) P_tilt(Z_D≤g ln2),
where τ_g is its first strict crossing. If g≤c_0 D with c_0=μ_* /(2 ln2), Hoeffding bounds the last probability by exp(−c D) with absolute c>0. For g>c_0D use the trivial bound one. Sum over q and ε with g=q+ε and at most N_q≤2^(q−1)−1 actual states (N_0=1). The sum Σ N_q4^(−q) is finite, and the large-g range is bounded by a geometric tail O(2^(−c_0D)). Union bound consequently gives
    0≤ μ(B_∞)−μ(B_D) ≤ C exp(−c' D).
The constants are effective from Hoeffding and the geometric sum. This rigorous rate is not obtained by discarding rare high-index candidates on the basis of a numerical scan. It proves that the limiting compiler coverage is a computable real.

## 3. Exact finite census avoiding the enormous negative-exponent tuple lists
Enumerate the reverse first-crossing tree from a generic shifted 3-adic target. After h total reverse steps and d odd reverse steps its endpoint has form (2^h U_1−C)/3^d. The update of C is 2C+3^d on E, and 2C on O. The unique required target residue is C·2^(−h) mod3^d. For each q,ε and each reachable V in the named zero prefix bank, recover the source residue by multiplying (C·2^(−h)+V) by 2^(−q−ε) mod3^d. Keep each first crossing, remove cylinders already covered by earlier depths, and union over q and ε. To constrain d≤D, prune after h reaches floor(D log_2 3)−q−ε without crossing, because further time increases h and no additional odds beyond D can help.

The verified exact depth-14 census (all intermediates in the replay below are integers in the safe exact JavaScript range) is:
[{"d":1,"raw":1,"newCnt":1},{"d":2,"raw":2,"newCnt":1},{"d":3,"raw":0,"newCnt":0},{"d":4,"raw":5,"newCnt":2},{"d":5,"raw":0,"newCnt":0},{"d":6,"raw":19,"newCnt":7},{"d":7,"raw":85,"newCnt":30},{"d":8,"raw":0,"newCnt":0},{"d":9,"raw":332,"newCnt":110},{"d":10,"raw":0,"newCnt":0},{"d":11,"raw":1581,"newCnt":505},{"d":12,"raw":8133,"newCnt":2515},{"d":13,"raw":0,"newCnt":0},{"d":14,"raw":35675,"newCnt":10690}]
The total is 2,429,089 of 3^14=4,782,969 residues, density 0.5078621667838533. Exactly 164,378 covered residues have n≡0 mod3. Here the count is of U=n+1 satisfying U≡1 mod3, and those source roots cannot have a smaller ordinary ancestor. The earlier depth-nine bank is reproduced exactly: 9,803 of 19,683 residues, since the successive new depths contribute the listed lifted multiples. The new census crosses one-half but the all-budget upper bound remains below .759053.

Replay core (D=14; increase only while all integer products stay exact, or use BigInt):
```js
const D=14, Q=Math.floor(D*Math.log2(3/2));
const p3=Array.from({length:D+1},(_,k)=>3**k);
const p2=Array.from({length:30},(_,k)=>2**k);
const inv2=p3.map(m=>{let a=[1];for(let j=1;j<28;j++)a.push((a.at(-1)+(a.at(-1)%2)*m)/2);return a});
let prefix=[0], Vs=[[0]];
for(let q=1;q<=Q;q++){
  let nx=[],vlist=[];
  for(let v of prefix){let x=2*v+1;nx.push(x);while(x%3===0){x=2*x/3;nx.push(x);vlist.push(x)}}
  prefix=nx;Vs.push(vlist);
}
let sets=Array.from({length:D+1},()=>new Set());
for(let q=0;q<=Q;q++)for(let eps=0;eps<=1;eps++){
  let g=q+eps;if(g>Q||!Vs[q].length)continue;
  let maxH=Math.floor(D*Math.log2(3))-g;
  function dfs(h,k,C){
    if(p3[k]>p2[h+g]){
      let m=p3[k],u=(C%m*inv2[k][h])%m;
      for(let v of Vs[q])sets[k].add(((u+v)%m)*inv2[k][g]%m);
      return;
    }
    if(h>=maxH)return;
    if(k<D)dfs(h+1,k+1,2*C);
    dfs(h+1,k,2*C+p3[k]);
  }
  dfs(0,0,0);
}
let mark=new Uint8Array(p3[D]);
for(let d=1;d<=D;d++)for(let r of sets[d])if(!mark[r])
  for(let i=r;i<mark.length;i+=p3[d])mark[i]=1;
console.log(mark.reduce((a,b)=>a+b,0),
  mark.reduce((a,b,i)=>a+(i%3===1?b:0),0));
```

The initial q=0 prefix is deliberately included, and ε can be disabled for target words that do not admit the split. Strict threshold is checked before pruning, including terminal hits at the maximum permitted length. The count is in U coordinates; converting to n=U−1 only permutes the residue grid.

Archive bridges: [quadratic inverse first-shrink law](https://github.com/eliottcassidy2000/math/commit/de8acdd43a01933b1f90e1512cc75b232f243c61), [first-hit product](https://github.com/eliottcassidy2000/math/commit/663045e9d7c8cadfafcde182b0390b04d4dd05b4), and [marked factor-three splice](https://github.com/eliottcassidy2000/math/commit/2a2ef877a6541c10453ff98eca8e3c0ff73a563f) retain the actual legality and slope marks. The exact source density remains a restricted compiler quantity, not a generic Collatz basin density.
