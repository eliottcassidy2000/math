# One order-21 midpoint table admits two different Hamilton-path totals

The [order-21 midpoint table](https://github.com/eliottcassidy2000/math/blob/a6c9bdd7a4e6a141a8a0ae433f420c1b9dbe3097/research/project04-frobenius-midpoint-lexicographic-tournaments-and-automorphisms.md) reverses sixteen labelled tournaments, in two isomorphism types: a directed triangle of seven-vertex Paley layers, or a directed triangle of the other cyclic seven-vertex layers. The report table alone does not determine Hamiltonian path count. Here are their exact counts, obtained without enumerating 21! permutations.

For a single seven-label layer and its orientation, let A_j count ordered covers by j nonempty directed paths, with order of the paths retained and with every vertex in exactly one path. Compute A_j by summing over permutations of the seven labels. If a permutation has b adjacent nonarcs, every cut cover must include those b cuts; the remaining j−1−b cuts can be selected among 6−b true arcs. Thus each permutation contributes binom(6−b,j−1−b) to A_j.

In the 21-vertex product, break a Hamiltonian path into its maximal consecutive layer-runs. The runs must cycle through the three layers. A layer may of course be visited more than once, so using only the layer Hamilton count is insufficient. For 3j runs, each layer uses j paths. For 3j+1 or 3j+2, one or two layers use j+1, respectively. The starting layer has three choices, and every ordered cover combination assembles uniquely. Thus, setting A_8=0,
```
H = 3 Σ_(j=1)^7 (A_j³ + A_(j+1) A_j² + A_(j+1)² A_j).
```
This identifies the sufficient gluing record as the full ordered-cover vector, not a scalar.

```js
function calc(S){
 const n=7,h=Array(n).fill(0);
 function visit(mask,last,b){
  if(mask===127){h[b]++;return;}
  for(let y=0;y<n;y++)if(!(mask>>y&1))
    visit(mask|1<<y,y,b+(last>=0&&!S.includes((y-last+n)%n)?1:0));
 }
 visit(0,-1,0);
 function C(n,k){
  if(k<0||k>n)return 0;
  let z=1;for(let j=1;j<=k;j++)z=z*(n-j+1)/j;return z;
 }
 const A=Array.from({length:9},(_,j)=>h.reduce((z,w,b)=>z+w*C(6-b,j-1-b),0));
 let H=0n;
 for(let j=1;j<=7;j++){const x=BigInt(A[j]),y=BigInt(A[j+1]);H+=3n*(x*x*x+y*x*x+y*y*x);}
 return [h,A.slice(1,8),String(H)];
}
console.log(calc([1,2,4]),calc([1,2,3]));
```
No assertion about the Chan–Pak full spectrum follows from these two finite examples. They isolate a named tournament statistic lost by the common optimal compressor.

## The hidden change is only in the one-path coordinate

The two ordered-cover vectors are (189,1638,6678,15120,20160,15120,5040) and (175,1638,6678,15120,20160,15120,5040). They agree at every path-cover order except one. The 21-vertex totals are 122621733302733 and 122621591397459, differing by 141905274. More generally the entire layer difference polynomial is 14(1−z)^6: here coefficient b counts seven-label permutations with b adjacent nonarcs, and the displayed replay returns those coefficients. Passing to ordered covers multiplies by (1+t)^6 and substitutes z=t/(1+t); the difference becomes the constant 14, explaining exactly why every higher cover count agrees. This is a cancellation at the combinatorial seam, not an approximation.
