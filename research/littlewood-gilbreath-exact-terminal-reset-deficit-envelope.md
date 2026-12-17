# Exact terminal-height envelope at a fixed prime-2 prefix

Fix an authentic initial prime prefix whose current wall height is 1. Let its right edge be c₀,…,c_(d−1), where c₀ is the odd last prime, c₁,…,c_(d−2) are nonnegative even, and c_(d−1)=1. An appended odd integer q produces the next wall height F(q) by folding q through these drivers in order. Set S=sum_j c_j. The [terminal reset interval](https://github.com/eliottcassidy2000/math/blob/86af65ed470e68d5c3633e74d04f8a54315475a8/research/gilbreath-anchored-terminal-reset-interval-and-single-marked-eight-bit-test.md) gives a sufficiency test for height 1 below S+1. The same suffix data give an **exact maximum**, and characterize full reset.

Over odd terminal choices c₀≤q≤S+1 the attainable heights are exactly the odd integers from 1 to

```
M = max(1, max_{i>=1} (c_i − sum_{j>i} c_j)).
```

For **strict appends** q>c₀, assuming d≥3 and c₁>0 as on the actual edge, replace the i=1 contribution by **c₁−2−sum_{j>1} c_j**; all other terms are unchanged. The difference comes solely from forbidding the duplicate endpoint q=c₀. Every odd q≥S+1 gives F(q)=q−S. Thus (without restricting q to primes) every suffix inequality is necessary as well as sufficient for full reset on its designated interval, with a two-unit relaxation for the first even driver if duplicates are forbidden.

## Proof and a maximizer

For the tail starting at i, write S_i=sum_{j>=i}c_j and M_i=max(1,max_{j>=i}(c_j−S_(j+1))). With nonnegative even entrance x, backwards induction gives
```
F_i(x) ≤ max(M_i, x−S_i).
```
The last fold is |x−1|. For the induction use |x−c_i|−S_(i+1) = max(x−S_i,c_i−x−S_(i+1)) and x≥0. In the strict-append version x=q−c₀≥2 at i=1, giving exactly the claimed subtraction of two in that term.

A positive defect at i is attained by appending the odd number q=sum_{j<i}c_j. The earlier folds only subtract, hit zero immediately before driver i, and the oversized c_i then survives all later subtractions. If i=1 and q must be strictly larger, use q=c₀+2; a positive corrected defect still guarantees that every later subtraction is nonnegative. When the maximum is 1, use q=S+1. In all cases F(S+1)=1. Each fold is 1-Lipschitz on the line, so consecutive odd q have output differences of at most two. Between a maximizer and S+1 every intermediate odd height occurs. Once q≥S+1, only subtraction occurs through the whole edge.

## Restricted next-gap intervals, without global suffix completeness

If a separate argument bounds the next prime in an odd-lattice interval, one can propagate that *whole* interval through the edge and get its exact maximal possible height. Each of the first d−1 folds maps the current lattice interval [L,U] to another step-two interval: the upper endpoint is max(|L−c|,|U−c|), and the lower endpoint is the minimum distance from c to that lattice interval. The last fold uses the same rule when it changes parity. Contiguity follows from the same 1-Lipschitz property. This takes one pass and can succeed even when the full reset envelope fails. It also provides a monotone predicate for finding the first bad odd endpoint by searching over interval upper endpoints. The [curried Pascal defect horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) is the analogous reason to carry a whole interval rather than cherry-pick one predecessor.

The maximizing odd inputs need not be prime, and a full reset deficit need not affect the next actual prime. The remaining proof problem is to control the true gap and the edge arithmetic jointly, not to identify a prime-valued subsequence with the genuine continuation.

## Exact small-word replay

```js
console.log((()=>{
const fold=(C,x)=>C.reduce((y,k)=>Math.abs(y-k),x);
function maxLaw(C,strict){
 const S=C.reduce((x,y)=>x+y,0);
 let tail=0,M=1, bad=null;
 for(let j=C.length-1;j>=1;j--){
   const defect=C[j]-tail-(strict&&j===1?2:0);
   if(defect>M){M=defect;bad=C.slice(0,j).reduce((x,y)=>x+y,0)+(strict&&j===1?2:0);}
   tail+=C[j];
 }
 const H=new Set();
 for(let q=C[0]+(strict?2:0);q<=S+1;q+=2)H.add(fold(C,q));
 if(Math.max(...H)!==M||H.size!==(M+1)/2||bad!==null&&fold(C,bad)!==M)throw [C,strict,M,bad,[...H]];
 for(let q=S+1;q<S+40;q+=2)if(fold(C,q)!==q-S)throw [C,q];
}
let ct=0;for(let len=2;len<=7;len++){
 const E=[29];function rec(i){if(i===len-1){const C=E.concat(1);maxLaw(C,false);if(C[1]>0)maxLaw(C,true);ct++;return;}
 for(let a=0;a<=10;a+=2){E.push(a);rec(i+1);E.pop();}}
 rec(1);
}
return ct;
})());
```
