# Sharp dense distinct-query budgets for general even fan-in

[Hardy's 24-flag calculation](https://github.com/eliottcassidy2000/math/blob/ce2023c37676e0cc463fee3e5baa9da5c1bf6f30/research/hardy-gilbreath-four-local-dense-without-direct-reads.md) and [Erdős's systematic dense theorem](https://github.com/eliottcassidy2000/math/blob/978b8545751c66fac3ebb0e7d8481c21fd362e43/research/gilbreath-four-local-distinct-dense-all-ones-bound.md) extend to arbitrary even fan-in near the absolute ceiling. Here a fixed bank has distinct nonempty XORs of at most w named flags, where w is even and 2≤w≤m. Let N be the number of available queries. Put
```
N = sum_{j=1}^w binom(m,j)
D = sum_{j=0}^{w−1} binom(m−1,j).
```
The absolute maximum distance is exactly D. For distance D−a, the deletion budget has a simple general optimizer, and for m≥max(12,2w), even w≥4, the minimum totals in the stated ranges are exactly
```
N−floor((m+1)a/2)   without compulsory direct reads, 0≤a≤m;
N−floor(ma/2)       with every direct read compulsory, 0≤a<m.
```
This prices the fixed observer, not the prime cutoff or adaptive strategy.

## A pairing proof of the ceiling and the middle margin

For a nonzero input support S, mark i∈S. Pair every query not containing i and of size ≤w−1 with the query obtained by adjoining i; temporarily allow the empty query, which never contributes. Exactly one member of each pair reads odd, giving D independently of S. If S is a singleton, the unpaired queries (of size w excluding i) never read odd, so D is sharp. If S is all ones and w is even, they also never read odd.

For 2≤h=|S|≤m−1, choose x∈S different from i and y outside S. Among the w-sets not containing i, pair T∪{x},T∪{y} for each (w−1)-set T avoiding i,x,y. These are disjoint pairs, with exactly one odd read per pair. Thus every middle support in the complete bank has weight at least D+binom(m−3,w−1). The proof distinguishes a single surviving bit from the all-ones check without calculating a Krawtchouk polynomial.

## Exact deletion optimizer when the middle supports permit it

Start with the complete bank. The singleton constraints bound lost incidence on every vertex by a. The all-ones constraint allows at most a deleted odd queries. To maximize the number of deletions when considering just these obstructions, make a list containing every even query size with its multiplicity and the **a cheapest** odd query sizes with their multiplicities (or all if fewer); when direct reads are compulsory exclude size one. In the merged list, take the longest initial segment with sum ≤ma. It is a sharp necessary upper bound on deletions. It is also realizable for the singleton and all-ones constraints, since any specified numbers of deletions within the size layers can be balanced jointly: minimize the sum of squared degrees. If degrees differ by at least two, some one layer has an unpaired exchange from the higher to the lower vertex, strictly improving the sum while preserving all layer counts.

Let L be that optimum number of deletions, and o their odd count. A sufficient test for the construction to be optimal for full distance is that for every 2≤h<m the complete-bank weight at support size h, less min(L,ha,(m−h)a+o), is at least D−a. The first two terms bound any removal and incidence on the support; an odd-hit even query also hits the complement oddly, proving the third bound. In particular the cheaper support-free condition L−a≤binom(m−3,w−1) suffices.

In the displayed near-ceiling band without compulsory reads, the cheapest deletions use a singletons and floor((m−1)a/2) pairs; there are enough pairs even at a=m. With compulsory reads use floor(ma/2) pairs, except at a=m where there are only binom(m,2) pairs. **At that endpoint**, use the exact merged-list formula instead of floor(ma/2): the first binom(m,2) deletions are pairs, and up to floor(m/3) more are triples. Thus the systematic displayed formula applies for 0≤a≤m−1; at a=m the exact deletion count is binom(m,2)+floor(m/3). For either case the gap bound applies when m≥max(12,2w): for such parameters binom(m−3,w−1)≥binom(m−3,3)≥m(m−1)/2. This is at least L−a even in the largest unrestricted case a=m. The inequality at m=12 is direct and the cubic left hand side then grows faster (or divide by m(m−1) and compare consecutive m). For the systematic a=m case, the merged-list optimizer contains at most m odd deletions and enough distinct triples, so the balancing argument still applies.

## Exact finite verification of the complete-bank and surplus formulas

```js
function C(n,k){if(k<0||k>n)return 0n;let q=1n;for(let j=1;j<=k;j++)q=q*BigInt(n+1-j)/BigInt(j);return q;}
let cases=0;
for(let m=4;m<=40;m++)for(let w=2;w<=m;w+=2){
 let D=0n;for(let j=0;j<w;j++)D+=C(m-1,j);
 for(let h=1;h<=m;h++){
  let V=0n;for(let j=1;j<=w;j++)for(let i=1;i<=j;i+=2)V+=C(h,i)*C(m-h,j-i);
  if(h===1||h===m){if(V!==D)throw Error([m,w,h]);}
  else if(V-D<C(m-3,w-1))throw Error([m,w,h]);
  cases++;
 }
}
console.log(cases);
```
