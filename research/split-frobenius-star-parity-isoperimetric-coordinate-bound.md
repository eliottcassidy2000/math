# Parity-isoperimetric bounds for high-order split Frobenius obstructions

In the two-block split-order model, take a support C in the k-cube. The [star criterion](https://github.com/eliottcassidy2000/math/blob/1cc2a2cf7c508ae80404b1f845d271969d8e52c1/research/hardy-split-frobenius-hamming-stars-unbounded-compatibility-obstructions.md) says that a set of marked primes can choose commuting lifts on the full ring exactly when some vertex of C has its neighbors in all requested directions. We seek supports for which every proper subset works but the full set fails.

For k>=3, the number of coordinates satisfies
```
binom(k,2)+1 <= |C|.
```
The [uniform two-weight construction](https://github.com/eliottcassidy2000/math/blob/a34e8e5c5348288929ad82b218882df1eb57461c/research/littlewood-split-frobenius-unbounded-choice-helly-number.md) gives binom(k,2)+k coordinates. For odd k a new construction gives **binom(k,2)+(k+1)/2**. Thus the leading coefficient 1/2 in the quadratic cost is forced. This does not determine the exact coordinate minimum for all k.

## Lower bound from separating the center parities

Choose one center per missing direction: it has exactly k−1 neighbors in C and is missing precisely the named direction. All k centers are distinct. If a of the chosen centers have even parity and b have odd parity, a+b=k.

For any a>0 centers in one parity of Q_k, their open neighborhood in the opposite parity has size at least
```
F(a) = 1+binom(k,2)−binom(k−a,2),  1<=a<=k.
```
Indeed, use the first k−1 bits to identify each parity class with Q_(k−1). Flipping the last bit maps to the same address, and flips of the remaining bits map to adjacent addresses. The open neighborhood becomes a closed one-step neighborhood on Q_(k−1). By [Harper's vertex-isoperimetric theorem](https://yuvalfilmus.cs.technion.ac.il/Manuscripts/Harper.pdf), an initial simplicial segment minimizes this neighborhood. At these sizes choose the origin and a−1 singletons; the neighborhood contains every vertex of weight at most one, and all pairs meeting those a−1 named coordinates. This gives the formula.

At most a points from the even centers' neighborhood are missing from C, since every even center is missing exactly one neighbor. The same holds for the odd centers. When a,b>0 the two neighborhoods live on opposite parities, hence
```
|C| >= F(a)+F(b)−k = binom(k,2)+2+ab−k.
```
As ab>=k−1 this proves the general lower bound and adds a stronger penalty when the chosen centers are parity-balanced. If b=0, count the k even centers plus at least F(k)−k odd neighbors, giving the same general bound. The case a=0 is symmetric. For example a,b>=2 forces at least binom(k,2)+k−2 coordinates.

## Odd construction by sharing omitted leaves in pairs

Write d=k−1, even. Keep 0, the d singletons e_1,...,e_d, and all weight-two words except those from one perfect matching on {1,...,d}. Do not keep e_k. The center 0 misses exactly direction k. At center e_i the flip in direction i reaches 0, the flip in its matched direction j is missing, and every other neighbor—including the flip in direction k—is present. Hence every missing direction is witnessed exactly where needed. Any weight-two vertex sees at most two kept singleton neighbors and cannot be a full star. Every direction occurs on an edge; consequently the coordinate bipartitions are distinct and nonconstant as required by the selector dictionary.

This construction removes d/2 shared leaves and uses k+binom(k,2)−d/2=binom(k,2)+(k+1)/2 coordinates. It gives 5 at k=3, 13 at k=5 and 25 at k=7, consistent with the [exact low-arity census](https://github.com/eliottcassidy2000/math/blob/d26abdd22e1b4bee96ebf2bbd6d3415ecdb5a3b0/research/gauss-split-frobenius-two-weight-sharp-low-arity-helly.md). This is a finite-coordinate lower bound for a split congruence order, not for arbitrary arithmetic descent.

## Replay of the odd construction

```js
for(let k=3;k<=101;k+=2){
 const C=new Set([0n]),E=Array.from({length:k},(_,j)=>1n<<BigInt(j));
 for(let i=0;i<k-1;i++)C.add(E[i]);
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)
   if(!(j<k-1&&i%2===0&&j===i+1))C.add(E[i]^E[j]);
 if(C.size!==(k*k+1)/2)throw Error('count');
 const names=new Set();
 for(const x of C){
  const missing=E.filter(e=>!C.has(x^e));
  if(!missing.length)throw Error('full star');
  if(missing.length===1)names.add(missing[0]);
 }
 if(names.size!==k)throw Error('missing maximal subfamily');
}
```
