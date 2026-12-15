# The first higher binomial Roth graph has a Euclidean Smith law

The [matching calculation](https://github.com/eliottcassidy2000/math/blob/2177a2341c506a41b99de8dccb944a18f0fffe26/research/roth_binomial_first_witt_graph_exact_smith_matching.md) produces every Smith loss by dynamic programming on one cycle. Integral unit pivots give a stronger description: the entire list is produced directly by the Euclidean algorithm on (d,−p mod d). It is a calculation on the discounted binomial graph F=X^d−Y^d at p>d, with both higher donors retained over the field k(u,v), not membership in the terminal Roth rows or a second proof of the head obstruction.

Subtract the common m=p(d−1) from the Smith exponents. For coprime d,j with 1≤j<d the sorted normalized list S(d,j) satisfies
```
S(1,0) = [0]
S(d,j) = [−j repeated d−j times] concatenated with [d−j + S(j,d mod j)].
```
For instance S(13,5) consists of eight copies of −5 followed by a residual block given by S(5,3)=(-3,-3,0,2,4): shifted by 8, so the last five are (5,5,8,10,12). They are not all determined by the last layer or the total determinant.

## Why the Euclidean remainder appears

In the known d×d cyclic graph matrix, factor out y^(m−j). The diagonal now has exponent j. A nonwrapping shift i→i+j has exponent 0, and a wrapping shift has exponent d. The d−j nonwrapping shifts are disjoint unit pivots, pairing columns 0,…,d−j−1 with rows j,…,d−1. The pivot block is invertible: after indexing row i+j by i, the extra diagonal terms in that block strictly lower the row index. Eliminate it integrally; no division by y is involved.

Index the j remaining columns by their old labels t=d−j,…,d−1 and rows by 0,…,j−1. Each column has a direct wrapping contribution to row t+j−d at exponent d. Its diagonal path propagates through pivot inverses and consecutive diagonals, reducing the old row index by j at each step, until reaching row t modulo j. The only path gives exponent j(1+floor(t/j)); its factor is a unit with nonzero sign. Put d=qj+r. Reindex t=d−j+s, 0≤s<j, so the direct edge is diagonal in s. The path ends at (s+r) mod j and has weight d−r in the first j−r columns and d+j−r in the rest. Thus the residual support is exactly the original two-edge setup at (j,r), with common exponent d in the factored matrix, or m+d−j relative to the original coordinates. This proves the recursive step by the same unit elimination, regardless of the scalar unit factors on the surviving edges. When j=1 the two paths coincide; the full determinant has the known valuation dm (distinct u,v monomials), so the final scalar has just the predicted valuation. The recursive blocks are already in sorted order: the smallest exponent in the deeper block is d−j−r in normalized coordinates, >−j. The result depends only on the integer remainder chain, not on a fresh choice of donor variables.

The [axis-factor head obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cd233e9e662fba7525dc333a34918d0aafb9330a/notes/roth-head-obstruction-including-axis-factors.md) explains why keeping a common ordinary matrix was not enough. The [marked-lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice) asks to retain all Smith stages. This recursion specifies those stages with both higher donors intact, but the [weighted staircase](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md) still has to show that a named surviving direction lies in the original stage caps. Integer diagonalization by itself does not preserve every marked row or pay for it.

## Replay

The explicit recursion agrees with independent weighted-cycle matching for all 1,259 coprime pairs with d≤64.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function euclid(d,j){
 if(d===1)return [0];
 return Array(d-j).fill(-j).concat(euclid(j,d%j).map(x=>x+d-j));
}
function cycle(d,j){
 const w=[];for(let t=0,i=0;t<d;t++,i=(i+j)%d)w.push(i-(i+j)%d,0);
 function path(A){let a=[0],b=[0];for(const z of A){let c=[];for(let t=0;t<=d;t++)c[t]=Math.min(b[t]??Infinity,z+(a[t-1]??Infinity));a=b;b=c;}return b;}
 const a=path(w.slice(1)),b=path(w.slice(2,-1)),m=[0];
 for(let t=1;t<=d;t++)m[t]=Math.min(a[t],w[0]+(b[t-1]??Infinity));
 return m.slice(1).map((x,i)=>x-m[i]);
}
let n=0;for(let d=2;d<=64;d++)for(let j=1;j<d;j++)if(gcd(d,j)===1){
 const a=euclid(d,j),b=cycle(d,j);if(a.some((v,i)=>v!==b[i]))throw Error([d,j]);n++;
}console.log(n);
```
