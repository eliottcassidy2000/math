# Pascal moments are the exact large-predecessor observables

The right-edge *decision* and its ability to survive older gaps are different objects. This extends [the one-predecessor transfer census](https://github.com/eliottcassidy2000/math/blob/4108f5e3fd96b153d4434bbe1cc1ed088892cc5e/research/heraclitus_gilbreath_predecessor_transfer_sum_complete_on_cap14_fibers_20261214.md) and [the same-predecessor hazard counterexample](https://github.com/eliottcassidy2000/math/blob/78faee0589e7900dc1eb0452d3b53a432535c10c/research/gilbreath_cap14_suffix_hazard_predecessor_transport_20261214.md).

## Exact transport theorem

For an incoming half-gap tape, write its left edge L=(l_0,...,l_(n−1)) from shallow to deep. Inserting a predecessor y before the tape replaces L by
```
T_y(L) = (v_0,...,v_n),  v_0=y,  v_(i+1)=|v_i-l_i|.
```
The newly appended value on the opposite (right) edge is v_n. If y≥sum L, this is in a linear chamber: v_i=y−sum_(j<i) l_j. Use the same predecessor for both words and repeat, taking each new predecessor at least as large as the current left-edge sums of **both** words. For Δ=L_A−L_B the new difference is the negative of strict prefix summation. After k such prepends the new right-edge difference, in A-minus-B order, is
```
(-1)^k M_k,  M_k = sum_(i=0)^(n−1) binom(n−i+k−2,k−1) Δ_i.
```
The count follows from repeated prefix summation, or choosing weakly ordered intermediate indices. Thus the first mark is a sum, the second a staircase weight, and later ones count higher-dimensional lattice simplices. This is an equality for the whole common chamber, not just a large-y heuristic.

Equivalently, with D(z)=sum_i Δ_i z^i,
```
sum_(k≥1) M_k t^(k−1) = (1−t)^(-n) D(1−t).
```
The two prefixed tapes first differ in the new right-edge reading at step one more than the order of the root of D at z=1. Distinct left edges can always be separated in at most n such steps. Identical left edges produce identical *future right-edge inputs* even outside the chamber; they need not have identical already-committed hazard states.

If both original label words are wheel-admissible, arbitrarily large common predecessors keeping both wheel-admissible exist at every finite step. For each odd prime each board forbids at most one half-gap residue: only an extra label filling its last missing residue causes rejection. Two forbidden classes cannot exhaust an odd prime. Prime 2 is automatic; primes exceeding the number of labels are irrelevant. Apply CRT independently each step. This proves admissible transport queries, not realization as consecutive primes.

## The capped 58-label transfer collision really takes two prepends

On the deepest seven-cell window the unique one-predecessor transfer collision (zero-based records 36,47) has M_1=0: each left edge sums to 87. Their second moments are 2591 and 2135, so in the common large-predecessor chamber the second appended edge values differ by **456**, independent of the chosen gaps. The one-predecessor functions are identical for all nonnegative integer y (finite check through 87, then the shared affine tail).

The failure is visible even in the stopped diagnostic, with small wheel-admissible gaps. Insert half-gap 7, then insert half-gap 2 *before* it, so the full gaps are 4,14 followed by the old word. The first insertion appends the same right-edge input 2 to both. The second appends 0 versus 2. Both initially have no earlier hot trials, and both successors are cold after both prepends, but the earlier-trial sets are now empty versus {1}. Both extensions are wheel-admissible; they are not a consecutive-prime pair and are not required to keep the homogeneous mode across the join.

For the other two deepest windows the first differing large-predecessor steps, by pair count, are:
```
labels    step 1   step 2   identical entire left edge
56          43        1           21
57          17        3            4
58          19        1            0
```

## A signed Sierpiński example with unbounded delay

For n=2^r, prescribe two positive left edges by split signs of the coefficient word of
```
D(z)=prod_(j=0)^(r−1) (1−z^(2^j)).
```
Specifically put 2 in A and 1 in B at positive signs, and 1 in A and 2 in B at negative signs. Such abstract edges are realizable by positive integer half-gap tapes: starting with the first desired entry, append to the right a gap equal to the next desired entry plus the sum of the current right edge. Folding stays in the linear chamber and appends exactly the desired bottom entry to the left edge; existing left entries are unchanged.

This signed dyadic mask has integer vanishing order r, hence hides the first r large-predecessor outputs and separates at r+1 by absolute difference 2^(r(r−1)/2). Modulo 2 it is (1+z)^(2^r−1), the all-ones dyadic Rule 90 row. Its root multiplicity has jumped from r over the integers to 2^r−1 in characteristic two. Parity can therefore hide much more of the transport than the integer fold does. These are unrestricted positive synthetic tapes; no prime admissibility for them is asserted.

## Exact replay

Use the [pinned finite replay](https://github.com/eliottcassidy2000/math/blob/bc9370e9d8bbbce45c0bf1f1b41886e9712517ab/research/replay_gilbreath_cap14_suffix_transfer_across_predecessor_20261214.js). Retain the definitions before its `const S=shapes(), out={};` and from `function advance` before `function first`, then append this:
```js
const S=shapes(), table=[];
const assert=x=>{if(!x)throw Error("predecessor moment certificate");};
const total=L=>L.reduce((a,b)=>a+b,0);
function left(g) {
 let a=g.slice(0,-1),L=[];
 while(a.length){L.push(a[0]);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
 return L;
}
const prepend=(L,y)=>[y,...L.map(q=>(y=Math.abs(y-q)))];
function admit(g,ys) {
 const x=[0];for(const y of [...ys,...g])x.push(x.at(-1)+2*y);
 return P.filter(p=>p<=x.length).every(p=>new Set(x.map(q=>q%p)).size<p);
}
for(const [n,k,d,j] of [[56,11,43,0],[57,10,44,1],[58,7,44,3]]){
 const {G,pairs}=haz(S,n,k,d,j), L=G.map(left),counts=[0,0,0];
 const mark=L=>L.reduce((s,v,i)=>s+v*(L.length-i),0);
 for(const [a,b] of pairs){
  const x=L[a],y=L[b];
  if(total(x)!==total(y))counts[0]++;
  else if(mark(x)!==mark(y))counts[1]++;
  else {assert(x.join()===y.join());counts[2]++;}
 }
 table.push(counts);
 if(n===58){
  assert(pairs.some(([a,b])=>a===36&&b===47));
  const g=[G[36],G[47]],u=g.map(left);
  assert(u.map(total).join()==="87,87"&&u.map(mark).join()==="2591,2135");
  for(let y=0;y<=87;y++)assert(prepend(u[0],y).at(-1)===prepend(u[1],y).at(-1));
  assert(g.every(w=>admit(w,[2,7])));
  const first=u.map(v=>prepend(v,7));
  const second=first.map(v=>prepend(v,2).at(-1));
  assert(first.map(v=>v.at(-1)).join()==="2,2"&&second.join()==="0,2");
  const q=g.map((w,i)=>read(step(step(init(w),first[i].at(-1)),second[i])));
  assert(JSON.stringify(q)==="[[0,0],[0,2]]");
 }
}
assert(JSON.stringify(table)==="[[43,1,21],[17,3,4],[19,1,0]]");
```
