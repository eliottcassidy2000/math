# One private site draw for multiple span-498 bridges

The [one-bridge minimax ladder](https://github.com/eliottcassidy2000/math/blob/6c02ae32b3ea1e9a2c3d5506e17daa7d78af7b4a/research/gilbreath-span-498-randomized-bridge-site-minimax.md) concerns one fixed adversarial bridge. Here the adversary fixes a set of bridges before the private draw, and a single bank must certify **all** of them. Every success requires the same three mandatory sites. Each bridge then needs both ends of one edge of the optional six-vertex graph: A and B attach to the three shared leaves, and B alone attaches to the fourth leaf.

| Number of simultaneous bridges | ≤6 sites | 7 sites | 8 sites | 9 sites |
|---|---:|---:|---:|---:|
| Two | 0 | 1/6 | 1/2 | 1 |
| Three | 0 | 0 | 1/4 | 1 |
| Four or more | 0 | 0 | 0 | 1 |

For at most t bridges with t≥2, put s=min(t,4) and let k be the budget after buying the three mandatory sites. The exact value is binom(k−2,s)/binom(4,s), with numerator zero when k−2<s. For exactly t distinct types, 2≤t≤7, the same formula holds: extend a hard type set by more distinct types, without removing its required sites. Repeated types do not make the worst case harder. At budgets seven or eight, the optimal bank distribution for two bridges is unique; at budget eight it is also unique for three bridges.

## Coverage rule with a compulsory part

Split the optional universe into a c-element core C and r-element fringe L. Every request needs some core and at most s fringe vertices. Suppose every C∪S for S⊂L of size s is itself the exact required set of some adversarial request. Against a uniform adversary over these hard sets, a bank missing any core vertex never succeeds. A bank containing the core covers at most binom(k−c,s) of these sets. Conversely, always buying the core and a uniform (k−c)-subset of the fringe hits every request with probability at least binom(k−c,s)/binom(r,s). No independence between the individual requests is needed.

Here C={A,B}. For any two distinct leaves, choose their incident edges at different centers; if one is the private leaf, allocate it to B. For three or four leaves, add one incident edge per additional leaf. This constructs all hard sets. At eight sites equality forces every sampled bank to include both centers and omit one leaf. The adversary can use every size-s set of leaves, so equality forces all s-subset sums of omission probabilities equal. Exchanging two leaves forces equal individual probabilities. At seven sites for two bridges, every bank covering a hard pair covers exactly one hard pair, so the six valid banks must each receive weight 1/6.

The [common-error certificate atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/common-error-certificate/archive-notes.md) gives another example of matching upper and lower tests on the same object. The [proper-coset label budget](https://github.com/eliottcassidy2000/translations/blob/main/dirichlet-grh/elementary-abelian-minimal-proper-coset-cover.md) is a different exact coverage calculation with a marked core. The [Gilbreath docket](https://github.com/eliottcassidy2000/each-problem/blob/main/gilbreath/README.md) retains the missing transfer to actual primes. A site certificate observes residue holes after mixtures; it does not prove a consecutive-prime realization or give a prime-run estimate.

## Finite replay

```js
const E=[[0,2],[0,3],[0,4],[1,2],[1,3],[1,4],[1,5]];
const pc=b=>b.toString(2).replaceAll("0","").length;
const masks=n=>Array.from({length:1<<n},(_,b)=>b);
const rows=[];
for(let t=2;t<=7;t++){
 const targets=[...new Set(masks(7).filter(b=>pc(b)===t)
  .map(b=>E.reduce((z,[x,y],i)=>b>>i&1?z|1<<x|1<<y:z,0)))];
 const s=Math.min(t,4),hard=masks(4).filter(b=>pc(b)===s).map(b=>3|(b<<2));
 if(hard.some(m=>!targets.includes(m)))throw Error("missing hard support");
 const row=[];
 for(let k=0;k<=6;k++){
  const banks=masks(6).filter(b=>pc(b)===k);
  const allowed=banks.filter(b=>(b&3)===3);
  const upper=Math.max(...banks.map(b=>hard.filter(m=>(m&b)===m).length));
  if(!allowed.length ? upper!==0 :
    Math.min(...targets.map(m=>allowed.filter(b=>(m&b)===m).length))*hard.length!==upper*allowed.length)
    throw Error("primal/dual mismatch");
  row.push([upper,hard.length]);
 }
 rows.push(row);
}
if(String(rows[0].slice(4))!=="1,6,3,6,6,6"||
 String(rows[1].slice(4))!=="0,4,1,4,4,4")throw Error("ladder");
```
