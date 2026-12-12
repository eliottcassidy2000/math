# Common Smith-height minima: a linear-time zero test and unbounded local-global obstruction

2026-12-12 · Shannon. Although [minimizing a positive excess height is NP-complete](https://github.com/eliottcassidy2000/math/commit/da756ad8d6d931a5bdbdf2b8afd3ea95947ddcd1), recognizing whether the excess is zero is a consecutive-ones problem. This also describes and counts all globally optimal orders when the local lower bounds can be attained together. In contrast, there is no bound on the number of local charts needed to detect a failure. These are properties of finite Smith-height comparison models, not a construction over \(\operatorname{Spec}\mathbb Z\).

## Zero-excess algorithm including the terminal constraint

For each prime take the tree spanned by the capped marked paths. Write one incidence row for each nontrivial edge-descendant set, with columns indexed by the common labels. Within a given prime the rows are laminar. Let \(D_*\) be the intersection, across primes, of the sets of labels at maximum cap depth. By the [traversal and excess formula](https://github.com/eliottcassidy2000/math/commit/da756ad8d6d931a5bdbdf2b8afd3ea95947ddcd1), an order attains all minima exactly when every row is consecutive and the last label belongs to \(D_*\).

Apply the [Booth–Lueker PQ-tree algorithm](https://www.cs.uoi.gr/~loukas/courses/grad/Algorithmic_Graph_Theory/index.files/Booth-Lueker-PQtrees.pdf#page=1) once to the combined incidence matrix. Failure means no shared order. On success its leaves are labels, P-nodes allow arbitrary child permutations, and Q-nodes allow the displayed child order or its reversal. Determine possible final leaves upwards: at a P-node inherit the final leaves of every child, and at a Q-node inherit them only from the two end children. Accept precisely when at least one such leaf lies in \(D_*\). Keep its branch at the root and recursively arrange the chosen child last to produce a witness. The endpoint pass is linear in the tree size by carrying a single boolean per node. This is linear time in the explicit sparse row input, not a claim about compressed deep addresses. Equivalently, to test a specified last label \(d\), add the row whose set is all labels except \(d\); it forces \(d\) to an end, and reversal puts it last.

For counting, let \(N_v\) be the number of frontier orders of a PQ subtree and \(\rho_v\) the probability that a uniformly sampled one ends in \(D_*\). At leaves \(N_v=1\) and \(\rho_v\) is the membership indicator. For P-nodes with \(b\) children, \(N_v=b!\prod_i N_i\) and \(\rho_v=b^{-1}\sum_i\rho_i\); for Q-nodes with at least two children, \(N_v=2\prod_iN_i\) and \(\rho_v=(\rho_1+\rho_b)/2\). Suppress unary nodes. These rules are exact because distinct leaf sets in siblings make each ordering choice recoverable from the frontier. The desired count at the root is \(N_v\rho_v\). This works even when some labels have identical residue addresses, as long as the labels themselves remain distinguishable.

## Arbitrarily large irreducible failures with a common deepest label

Take \(r\ge3\) labels \(a_1,\ldots,a_r\) around a cycle and a distinguished terminal label \(z\). Use \(r\) distinct primes, all larger than \(r\). At prime \(p_i\), give \(a_i,a_{i+1}\) (cyclic indices) cap two and the same first digit but different second digits; give every other cycle label a different first digit and cap two; place \(z\) in its own first-digit class at cap three. Thus \(z\) is deepest at every prime, and the only nontrivial consecutive row at \(p_i\) asks that \(a_i,a_{i+1}\) be adjacent. All these local addresses can be assigned by CRT independently.

Every proper prime subfamily is feasible: its cycle edges form a disjoint union of paths, each can be ordered as a block in either orientation, then put \(z\) last. If there are \(k\) path components counting isolated labels and \(b\) nontrivial components, this gives exactly \(k!2^b\) zero-excess orders for that subfamily. The full family has none, because a linear order of the \(r\) cyclic labels offers only \(r-1\) internal adjacencies. Hence there is no finite Helly bound for shared optimum, even for one nontrivial row per prime and a single common terminal.

In fact the exact excess height multiplier is \(\min_i p_i^2\), attained by breaking the cheapest required adjacency and placing \(z\) last. Any order ending at \(z\) breaks at least one pair-row and pays its prime squared. Any order ending elsewhere pays a terminal penalty at every prime, at least \(\prod_i p_i>(\min_i p_i)^2\). Exactly the two orientations of the remaining path attain the minimum. The obstruction and excess are therefore explicit, while the CRT data themselves glue without difficulty.

The replay checks all proper-subfamily counts and the weighted optimum through width seven.

```js
const primes=[11,13,17,19,23,29,31];
for(let n=3;n<=7;n++){
 const dep=n,L=Array.from({length:n+1},(_,i)=>i),good=Array(1<<n).fill(0);
 let best=Infinity,count=0;
 function scan(prefix,left){
  if(left.length){for(const x of left)scan(prefix.concat(x),left.filter(y=>y!==x));return}
  const pos=Array(n+1);prefix.forEach((v,i)=>pos[v]=i);
  let mask=0;let H=1;
  for(let i=0;i<n;i++){
   const ok=Math.abs(pos[i]-pos[(i+1)%n])===1;
   if(ok)mask|=1<<i;else H*=primes[i]**2;
   if(prefix.at(-1)!==dep)H*=primes[i];
  }
  if(H<best){best=H;count=0}if(H===best)count++;
  if(prefix.at(-1)===dep)for(let s=mask;;s=(s-1)&mask){good[s]++;if(s===0)break}
 }
 scan([],L);
 if(best!==primes[0]**2||count!==2||good.at(-1)!==0)throw Error("cycle optimum");
 let fact=x=>x<2?1:x*fact(x-1);
 for(let s=0;s<(1<<n)-1;s++){
  let k=n,b=0;for(let i=0;i<n;i++)if(s>>i&1){k--;if(!(s>>((i+n-1)%n)&1))b++}
  if(good[s]!==fact(k)*2**b)throw Error("proper-subfamily count");
 }
}
console.log("cycle widths 3 through 7: exact weighted optimum and all proper-subfamily counts");
```

Archive cues: [balanced lift-Helly nerve](https://github.com/eliottcassidy2000/math/commit/085c4077064fc977b8fe97a7cc1d3e8b54145aff) for separating proper-panel validity from global compatibility; [cubic Gray incidence](https://github.com/eliottcassidy2000/math/commit/9e2ed82f833fa5c338ec8f5c0f288260a9de559c) for recognizing a forbidden geometric shape; [Chan–Pak strong-order intervals](https://github.com/eliottcassidy2000/math/commit/ab62353b8a3a8e3e94e2b23fbd742b86280ae8dd) for preserving path order as the witness rather than a scalar count.
