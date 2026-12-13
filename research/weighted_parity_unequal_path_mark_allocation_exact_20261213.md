# Exact mark allocation across unequal paths

[The equal-path allocation theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/c9ba5a16bfbb116b8c8b0a68f1559887ba97eae2) concentrates all added marks on one path. For unequal paths that can fail. Here is an exact test for every set of path prices, and a rounding theorem: the optimal integer surcharge is the ceiling of the continuous one, even when the optimal placement is not globally geometric.

The greedy word test and denominator bound were also derived independently by [Hadamard](https://github.com/eliottcassidy2000/math/commit/99c1fddf5f5c25c1025f4ed5dae9a7b916ea16fe). The additions here are the affine-envelope form, the general integer ceiling, and a strict fractional example.

## Feasibility of a surcharge

Let W₁,…,Wₖ>0 be the prices of disjoint paths, and allow at most n=k+h positive pieces in total. Existing marks can be retained by treating each old edge as a separate target. For e lies with e>0 the [exact adaptive price of a fixed subdivision](https://github.com/eliottcassidy2000/math/commit/cf4e0ee172822c66df1375e61a7ba85a28f062d9) is (e+1)ΣWᵢ+eD, where D is the maximum of a piece price minus the sum of all cheaper preceding pieces in nondecreasing order (equal prices can be ordered arbitrarily).

Equivalently, the surcharge is at most d iff the pieces can be appended one by one so that each new price is at most d plus the sum of prices already appended. Forward implication uses the nondecreasing ordering. Conversely, any inverted adjacent pair a>b can be swapped: if a was affordable against the earlier sum, b is affordable, and a is still affordable after b. Sorting this way never creates a violation.

For a prescribed word of path labels, start with x=0 and greedily apply at label i
```
x_i := min(W_i, x_i + d + sum_j x_j).
```
This saturates the selected path as much as possible. The map is coordinatewise monotone, and an alternative legal step on the same path is bounded by this update. Thus by induction the greedy vector dominates **every** feasible partial allocation for that word. The word works iff it reaches x=W. Take the union over words of length at most n; zero steps after exhaustion may be skipped. This is an exact finite search on path labels, with memoization and state dominance at a common remaining budget if desired. It does not claim polynomial time.

## Exact real optimum and integer ceiling

To avoid any real-number tolerance, write the greedy load in every coordinate as a lower envelope of finitely many affine functions a·d+b. Begin with zero. The update uses only sums and minima, which preserve this representation. If input prices are integers then a,b are nonnegative integers. Each coordinate has the constant upper bound Wᵢ, so its terminal equality to Wᵢ is equivalent to every affine term being at least Wᵢ. A word either is impossible (a constant term is too small) or has an exact threshold, the largest nonnegative bound (Wᵢ−b)/a over its positive slopes. Minimize these thresholds over words. Keep only the smallest intercept per slope. Over t slots the sum of maximum available slopes is at most 2ᵗ−1: the slot adds to that sum at most the previous sum plus one. Hence for integer prices a reduced denominator no larger than 2ⁿ−1 suffices. Rational prices can first be cleared to integers.

If Wᵢ are integers, evaluate the greedy procedure at the ceiling of the attained real optimum. The same winning word still works by monotonicity in d, and every greedy increment is an integer. Conversely any integer design has an integer surcharge no smaller than the continuous optimum. Thus **the integer optimum is exactly its ceiling**. If exactly n positive pieces are required, increasing their count by splitting any piece does not increase the surcharge: append the two smaller prices in its original slot, since their sum was already affordable. This works in integer prices as long as n≤ΣWᵢ.

## Obstruction to the total-mass bound: 7 and 4 with two added marks

The total of 11 gives the coarse geometric bound 11/15, but the optimum is 4/5. The four pieces can be 4/5, 8/5, 16/5, 27/5 in this order, with the first and third forming 4 and the rest forming 7. All steps are affordable at d=4/5.

For d<4/5, sorted pieces x,y,z,w are bounded by d,2d,4d,8d, respectively. The 7-path cannot have just one piece. An unsplit 4-path would need w and leave at most 7d<7 elsewhere. So both paths must split into pairs. The 4-path's pair cannot be x+y, nor x+z as 5d<4. If it is y+z=4, affordability gives x+w≤4+2x+d≤4+3d<7. If it contains w, its complement is a pair among x,y,z, totaling at most 6d<7. These cases exhaust all possible allocations. The integer optimum for the same paths and marks is 1; one design is (1,2,3,5), with 1+3=4 and 2+5=7.

The noisy read model concerns independent primitive path edges and a single shared lie budget. None of this shows that marks of these prices exist in an actual prime-gap array or proves a statement about the value of the Gilbreath apex.

## Integer replay

The greedy word decision matches direct enumeration of all integer partitions of each separate price in 1,059 small instances (two or three targets, at most seven pieces). The direct comparison does not assume that the rising order groups pieces by their original paths.

```js
const sum=a=>a.reduce((x,y)=>x+y,0);
function greedy(W,D,n){
 const seen=new Set();
 function visit(x,t){
  const s=sum(x);if(s===sum(W))return true;if(!t)return false;
  const k=x.join(',')+';'+t;if(seen.has(k))return false;seen.add(k);
  for(let i=0;i<W.length;i++)if(x[i]<W[i]){
   const y=x.slice();y[i]=Math.min(W[i],x[i]+s+D);
   if(visit(y,t-1))return true;
  }
  return false;
 }
 return visit(W.map(()=>0),n);
}
function* parts(w,n,min=1){
 if(n===1){if(w>=min)yield [w];return;}
 for(let x=min;x*n<=w;x++)for(const xs of parts(w-x,n-1,x))yield [x,...xs];
}
function brute(W,n){
 let best=Infinity;
 function go(i,left,a){
  if(i===W.length){
   if(left)return;
   let S=0,D=0;
   for(const x of a.slice().sort((x,y)=>x-y)){D=Math.max(D,x-S);S+=x;}
   best=Math.min(best,D);return;
  }
  for(let r=1;r<=Math.min(W[i],left-(W.length-i-1));r++)
   for(const p of parts(W[i],r))go(i+1,left-r,a.concat(p));
 }
 for(let m=W.length;m<=Math.min(n,sum(W));m++)go(0,m,[]);
 return best;
}
let checks=0;
for(let a=1;a<=9;a++)for(let b=1;b<=a;b++)for(let c=0;c<=b;c++){
 const W=c?[a,b,c]:[a,b];
 for(let n=W.length;n<=Math.min(7,sum(W));n++){
  const d=brute(W,n);
  if(!greedy(W,d,n)||greedy(W,d-1,n))throw Error([W,n,d]);checks++;
 }
}
console.log({checks,split:[brute([10,5],4),brute([6,4],3),brute([7,4],4)]});

```
