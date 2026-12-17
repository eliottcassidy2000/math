# Adaptive physical seam reads: four clean, nine with one wrong response

Use the physical fourth-cell model in [Euler’s fixed-bank result](https://github.com/eliottcassidy2000/math/blob/7041e14071dba5f733da3d323ff5a248ae57127f/research/lonely-runner-four-coset-seam-physical-probe-budgets.md). A query chooses one of the ten unordered fourth gain pairs. Its response is either a single bit (whether this cell completes) or the exact count for that cell. The target is the whole decision signature or the whole count signature, respectively.

- Truthful adaptive optimum: **4** for either target (fixed banks need 6 or 8).
- With at most one independently corrupted response and physical rereads allowed: adaptive optimum **9** for either target. Fixed banks need **18** and **24**, respectively.
- If a physical cell cannot be reread, one-error recovery is impossible even adaptively.

## Why nine is necessary without a search

The all-zero signature is present. Four further signatures have the following pairwise disjoint supports: {00,22}, {11,33}, {01,23}, {03,12}. All their nonzero counts can be taken to be 16. A truthful all-zero path needs one read in each group. With one error, it needs two reads in each group, otherwise that nonzero signature could mimic it. Suppose an eight-read policy were sufficient. On its all-zero path the final query is the second read in one of the four groups. Instead report the corresponding nonzero value on that final query. The zero signature is consistent with one wrong answer there. The signature supported on this group is also consistent, with one wrong answer at the earlier query in the group. Both require different outputs, so eight cannot suffice. This proof treats actual probe multiplicity, not the logarithm of the number of signatures.

For fixed queries and one error every signature pair must disagree in at least three entries of the multiset of reads. Euler’s six or eight disjoint discrepancy groups thus need three reads apiece, and tripling the fixed optimal bank attains the lower bound. With no rereads the entire ten-column table contains pairs at distance one, so an adversary can give a complete transcript compatible with both; adaptive order cannot help.

## Exact constructive upper check

Use two bitsets of rows, A for no errors and B for one used error. A reply whose true-response class is C updates them to A∩C and (B∩C)∪(A\C). Identifying the row is complete when the union has at most one bit. A reply outside the printed alphabet is represented by C empty and spends the error immediately. Minimax chooses a physical column, maximizes over those response classes, and recurses with one fewer query. The code produces an optimal strategy by taking the first column for which every child returns true. The induction is on the explicit remaining query budget, not a fixed-point assumption. Allowing repeated columns in the clean case does not decrease the optimum below the disjoint-group bound.

```js
const P=[];for(let a=0;a<4;a++)for(let b=a;b<4;b++)P.push([a,b]);
function count(a){
 const w=Array(4).fill(0);
 function dfs(i){
  if(i===8)return 1;
  const j=i>>1,l=j>>1,r=2+(j&1);let z=0;
  for(let x=0;x<4;x++){
   const s=1<<x,t=1<<((x+a[i])%4);
   if((w[l]&s)||(w[r]&t))continue;
   w[l]^=s;w[r]^=t;z+=dfs(i+1);w[l]^=s;w[r]^=t;
  }
  return z;
 }
 return dfs(0);
}

const A=[];for(const a of P)for(const b of P)for(const c of P)A.push(P.map(d=>count([...a,...b,...c,...d])));
for (const decision of [true,false]) {
  const R=[...new Map(A.map(x=>{
    const y=decision?x.map(z=>+!!z):x;
    return [y.join(),y];
  })).values()];
  if(R.length!==(decision?7:17))throw Error("signature count");
  const full=(1<<R.length)-1;
  const C=P.map((_,j)=>[...new Set(R.map(r=>r[j]))].map(x=>
    R.reduce((s,r,i)=>s|(r[j]===x?1<<i:0),0)));
  const M=new Map();
  function f(d,a,b) {
    const U=a|b;
    if(!(U&(U-1)))return true;
    if(!d)return false;
    const k=`${d}|${a}|${b}`;
    if(M.has(k))return M.get(k);
    const ok=C.some(col=>[...col,0].every(c=>f(d-1,a&c,(b&c)|(a&~c))));
    M.set(k,ok);return ok;
  }
  if(!f(4,0,full)||f(3,0,full)||!f(9,full,0)||f(8,full,0))
    throw Error("probe depth");
}
```

The [three-bit physical table bank](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf) motivates pricing a first distinguishing read rather than merely decoding a final class; the [marked read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) motivates distinguishing exact labels, robust labels, and restricted queries; and the [noisy marked lattice overlap](https://github.com/eliottcassidy2000/math/commit/862b839e60b1846e3aae058d7b78e77d95feae4d) motivates the distance-three fixed-bank check. This is a finite seam theorem, not an unrestricted lonely-runner claim.

## More than one wrong response

For e wrong responses, the fixed optimum is (2e+1) times the truthful fixed budget, by the same disjoint discrepancy groups and repetitions. The adaptive lower bound is 5e+4 for either target. On the all-zero path the policy must read each of the four groups at least e+1 times. At the first moment all groups have reached that mark, the last group has exactly e earlier zero reports on its support. Change that final reply to the nonzero row's value. That row is compatible but has spent all e errors. Continuing to answer as this row keeps the zero row possible until another e queries on that same group have been made, since the changed reply spent only one error for the zero row. Thus at least e further queries are necessary.

**The adaptive optimum is exactly 5e+4 for every e≥0**, for decision and counts alike. An explicit truthful decision tree uses at most four physical queries. Try 00, 11, 01, 03 in order, stopping on the first nonzero. If that query is 00, also read 13 and 22. If it is 11, also read 02 and 33. If it is 01 or 03, the value already identifies the row. If all are zero, the row is zero. To check this tree, the nonzero signatures split into four groups with supports contained in the disjoint blocks {00,13,22}, {11,02,33}, {01,23}, and {03,12}. Each block has its listed pivot nonzero on every row in the block. In each of the last two blocks the other value is an exact copy of the pivot. The same grouping works for the Boolean table.

To execute that tree with e wrong responses, repeat each requested physical query until **one response value has occurred e+1 times**. This value must be truthful. Every stopped query uses e+1 correct responses, while all its other responses charge against the *same global* error budget. There are at most four stops, so the total is at most 4(e+1)+e. In particular it is essential not to charge the full error allowance anew at each tree vertex. This batching principle applies to any physical truthful decision tree of depth D, giving (e+1)D+e probes. In the present seam the disjoint zero supports certify that the generic compiler is sharp for every e.

The following separate replay recovers the first six upper depths by minimax, independently of this explicit tree.

```js
// Use A and P from the first replay.
for(const dec of [true,false]) {
 const R=[...new Map(A.map(x=>{const r=dec?x.map(z=>+!!z):x;return [r.join(),r];})).values()];
 const C=P.map((_,j)=>[...new Set(R.map(r=>r[j]))].map(x=>
  R.reduce((s,r,i)=>s|(x===r[j]?1<<i:0),0)));
 const full=(1<<R.length)-1;
 for(let e=0;e<=5;e++) {
  const M=new Map();
  function f(d,S) {
   const U=S.reduce((a,b)=>a|b,0);
   if(!(U&(U-1)))return true;
   if(!d)return false;
   const k=d+"|"+S.join();
   if(M.has(k))return M.get(k);
   const ok=C.some(col=>[...col,0].every(c=>
    f(d-1,S.map((x,j)=>(x&c)|((S[j-1]??0)&~c)))));
   M.set(k,ok);return ok;
  }
  if(!f(5*e+4,[full,...Array(e).fill(0)]))throw Error("upper depth "+e);
 }
}
```
