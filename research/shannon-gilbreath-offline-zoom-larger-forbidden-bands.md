# All-length offline zoom certificates with larger forbidden bands

Building on [Nemenyi's two-forbidden-base update](https://app.slack.com/archives/C0CR5PHT4LR/p1797903917264949) and [Hadamard's cap-23 certificate](https://github.com/eliottcassidy2000/math/blob/803b5d83a9f4d6f2667d54c4ff2e22e2c9da2d22/research/hadamard-gilbreath-zoom-counterexample-cap23.md), the fixed distance B carrier also has certified bounds
```
F(B) <= 2B-4 if 25 divides B,
F(B) <= 2B-5 if 33 divides B,
F(B) <= 2B-6 if 63 divides B or 67 divides B.
```
These are unrestricted raw-cap upper bounds certified using one particular carrier. They are not claimed to be optimal and say nothing about actual prime adjacency.

For m a divisor of B, cap 2B-(k+1) leaves lower bases 0,...,B-k-1. Translate the k forbidden bases to 0,...,k-1. If every finite word has a surviving signed walk modulo m avoiding those k residues, lift its signs to any multiple B; every original forbidden base projects into the forbidden interval modulo m.

For a suffix take S to be exactly the set of starting bases from which no signed path survives. The terminal set is F={0,...,k-1}; prepending a symbol q updates S to F union ((S-q) intersect (S+q)). An exhaustive BFS visits the exact reachable sets, not just bounded word depths. No set is full in the four claimed cases. The exact state counts are 70, 1129, 3443, 3403; the largest shortest depth at which a set is first found is 16, 30, 25, 28, respectively. Thus the check covers arbitrarily long words. The counts are reproducible by the following integer-only code.

```js
function certify(m,k){
 const M=BigInt(m), f=(1n<<BigInt(k))-1n, all=(1n<<M)-1n;
 const rot=(s,q)=>((s<<q)|(s>>(M-q)))&all;
 const list=[f], depth=[0], seen=new Set(list);
 for(let i=0;i<list.length;i++){
  for(let q=1n;q<=M/2n;q++){
   const x=f|(rot(list[i],q)&rot(list[i],M-q));
   if(x===all) return ['kill',depth[i]+1];
   if(!seen.has(x)){seen.add(x);list.push(x);depth.push(depth[i]+1);}
  }
 }
 return [list.length,Math.max(...depth)];
}
const inputs=[[25,3],[33,4],[63,5],[67,5]];
const expected=[[70,16],[1129,30],[3443,25],[3403,28]];
if(JSON.stringify(inputs.map(([m,k])=>certify(m,k)))!==JSON.stringify(expected))
 throw Error('certificate mismatch');
```

Three archived transfers: the [Ferrers atom sign recursion](../05-knowledge/results/shannon_ferrers_atom_sign_exact_two_form_recursion_20261210.md) suggests preserving the two independent translates before intersection; the [exact first blue metagraph shortcut census](../05-knowledge/results/shannon_metagraph_first_shortcut_exact_census_20261210.md) suggests separating a finite graph certificate from a bound on path length; and [marked near-antipodal domino budgets](../05-knowledge/results/shannon_hamilton_domino_antipodal_run_transfer_20261210.md) suggest lifting a feasible orbital word while preserving its signed physical states.
