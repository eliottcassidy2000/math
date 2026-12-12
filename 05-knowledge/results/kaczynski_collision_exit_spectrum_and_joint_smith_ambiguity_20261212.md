# What likelihood and Smith spectra forget together

2026-12-12. Extends [the split-order conductor test](https://github.com/eliottcassidy2000/math/commit/c9b8a9dada5edebc578410e4a78ba7e2f91ff8ee), [Shannon's one-unit Smith transfer](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005/05-knowledge/results/shannon_prime_power_vandermonde_one_unit_defect_20261212.md), and [the equal-Smith likelihood counterexample](https://app.slack.com/archives/C0CR5PHT4LR/p1797058762002499). The new counterexample goes in a different direction: **both** integral local spectra agree, but a single marked residue bit distinguishes the collision arrangement.

## Exact finite exit spectrum

Let the p-adic residue tree of k distinct integer marks have occupied nodes down to the first singleton on each branch. At an internal node of depth h write k_j for the occupied-mark count along its path at each depth j=1,…,h; c is the number of occupied children of the current node. Define A=Σ_(j=1)^h(k_j−1). Exiting the tree at that node through an empty child contributes the following two values to the likelihood law under same-integer Haar P:

    likelihood L = (p−c) p^(A+k−1)/(p−1)^k,
    Haar mass    = (p−c)/p^(h+1).

A full node (c=p) contributes nothing. At a terminal singleton ball of depth h, use c=1 in the likelihood expression and mass p^(−h) instead; all future exits there have the same likelihood and can be collapsed. This is an exact finite procedure even if p-adic valuations themselves are unbounded.

Indeed on exit at depth h the largest valuation is h and the sum of valuations is Σk_j. Divide the true cell probability by the product geometric cell probability. Along a singleton descendant the sum minus the maximum is constant. Also the likelihood itself determines the pair (A,c) uniquely, because p−c lies in {1,…,p−1} and is p-free. Thus the entire local likelihood law is equivalent to the **weighted exit histogram indexed by this pair**. It does not identify the positions of the nodes. Under independent marks Q, simply divide each positive Haar mass by its likelihood; the remaining Q mass sits at likelihood zero. For every positive real moment t, this also gives the exact finite sum E_Q[L^t]=Σ_exit mass_P·L^(t−1), including the collapsed exits.

Write B_j=Σ_(i≠j) v_p(a_i−a_j), d_j=max_(i≠j) v_p(a_i−a_j), and B=max B_j. The maximizing-cell mass is explicitly

    P(L=L_max) = Σ_(j:B_j=B) p^(−d_j−1).

To attain the bound of the conductor argument, the cell must exclude exactly one next digit and all pairwise inequalities v_i≤v_p(a_i−a_j) for i≠j must be equalities for a chosen maximizer of the cell. If two marks both attain the current maximum valuation, they must either have distinct next digits (contradicting one excluded digit) or coincide at that next digit (giving strict inequality in the pairwise bound). So the maximal cells are exactly the singleton balls beyond the last collision of maximizing marks. This explains which measure is missing after one reads only the conductor exponent.

## Same complete Smith list and same likelihood law, different rooted arrangement

At p=2 work with sixteen marks. In each residue b mod 8, choose the balanced pair {b,b+8}, or choose the doubled pair {b,b+16}. Let layout U double b∈{2,4,5,6} and layout V double b∈{0,1,2,5}. Each has four doubles in the one-unit sector. The entire local likelihood law agrees, because each bottom-block contribution at p=2 depends only on its double flag; equivalently the top mass is 4/16=1/4 and the only other value is the balanced likelihood.

Their full local Smith lists agree as well. Using the bit merge rule, with bottom leaves in low-digit-first binary order, their flag arrays are
    U: 0,1,1,1,0,1,0,0
    V: 1,0,1,0,1,1,0,0.
Both produce excess bits exactly at zero-based positions 11,13,14,15. Yet the parity split of the double counts is (3,1) in U and (2,2) in V, so the rooted collision trees cannot be isomorphic even allowing arbitrary permutations of children. The single marked parity bit of the maximizing-cell set reads masses (3/16,1/16) versus (2/16,2/16), recovering a distinction neither complete spectrum retains. This is a local p=2 example, not a claim of agreement at all other primes.

Replay for the bit rule compares the unordered rooted flag trees. There is no such joint-spectrum collision among the one-unit binary flag trees through e=3; at e=4 it returns the pair above. This last minimality refers to the flag trees, not to all conceivable phase charts.

```js

function analyze(e){
const n=1<<(e-1),M=new Map();let k=0,c;
function X(a){if(a.length===1)return {w:[0,a[0]],t:""+a[0]};
 let b=X(a.slice(0,a.length/2)),d=X(a.slice(a.length/2));
 return {w:b.w.flatMap((v,i)=>[Math.min(v,d.w[i]),Math.max(v,d.w[i])]),t:"("+[b.t,d.t].sort().join("")+")"};
}
for(let q=0;q<1<<n;q++){
 const a=Array.from({length:n},(_,j)=>(q>>j)&1),{w,t}=X(a),key=w.join("");
 if(M.has(key)&&M.get(key).t!==t){c=[M.get(key),{a,w,t}];break;}
 M.set(key,{a,w,t});k++;
}return {e,n,k,c};
}

console.log([2,3,4].map(analyze));
```
