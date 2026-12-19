# Exact approximation price of unsupported reads on the capacity-24 path

Take capacity 24 and endpoint pins 7 and 14 on a path of d edges.
The [exact projected frontier at primes 2 and 3](https://github.com/eliottcassidy2000/math/blob/210f7e251ced75ccecc841b604ffb53e2f621fd1/research/erdos-pinned-path-strictly-unsupported-corridor-frontier.md) alternates:

```
A_k=(4k,   2d−2k)    0≤k≤d
C_k=(4k+3, 2d−2k−1)  0≤k<d.
```

The A's are the scalar-supported reads (nonzero nonnegative linear
objectives, ties allowed); the C's are strictly unsupported. A finite
physical read set is called an ε-cover if every attainable vector v
has a representative r≤(1+ε)v coordinatewise.

**Exact result.** An individual unsupported read C_k is compulsory
in *every* ε-cover iff
```
ε < 1/max(4k+3, 2d−2k−1).
```
There is a cover using exactly the compulsory unsupported reads and
no others, although it need not minimize the total number of reads.
In particular, a cover containing only scalar-supported reads exists
iff ε≥1/W_d, where for d=3q+r,
```
W_d = 4q+1 if r=0, and 4q+3 if r=1 or 2.
```
This shows precisely how much error is needed to dispense with the
physical unsupported points in this two-prime same-edge example.
The [general approximate Pareto algorithm](https://github.com/eliottcassidy2000/math/blob/4b71f5df84de5ea15748fc97ae34bc0041445176/research/cauchy-pinned-tree-approximate-pareto-borrow-banks.md)
allows only one scoring prime on each edge, so does not already
give an algorithm for this same-edge case.

## Neighbors decide whether the read is compulsory

Let C_k=(x,y). Its left neighbor A_k has second coordinate y+1;
its right neighbor A_(k+1) has first coordinate x+1. Every
frontier point strictly to its left is at least as bad in the
second coordinate, and every point to its right is at least as
bad in the first. These two neighbors cover C_k at tolerance
1/y and 1/x respectively. Below both thresholds the integer
budgets for C_k are exactly x and y, so no attainable vector
other than C_k itself can cover it, by undominatedness. At or
above either threshold one of the two scalar-supported neighbors
works. This proves both directions and the assertion about the
minimum number of unsupported reads. Dominated targets need not
be examined because covering an undominated vector also covers
everything it dominates.

Minimizing max(4k+3,2d−2k−1) gives W_d by checking the two
integers around k=(d−2)/3, clipped to the allowed range.
With ε=c/d and fixed c>0, the fraction of the d unsupported
points that are compulsory tends to

```
max(0, min(1,1/(4c)) − max(0,1−1/(2c))).
```

In particular this fraction is 1 for c≤1/4, and vanishes for
c≥3/4. Thus a constant multiplicative tolerance and a tolerance
on the order of an individual layer lead to different read sets.

## Smallest total cover when unsupported reads are allowed

Order the 2d+1 frontier points by increasing first coordinate.
For any representative, the set of target indices it covers is
one interval: its first-coordinate test cuts off a prefix and
its second-coordinate test cuts off a suffix. Both interval
ends are nondecreasing as the representative index increases.
Start at the leftmost uncovered target and use the rightmost
representative that covers it, then skip all newly covered
indices. This is the exact minimum-cardinality interval cover:
replacing any competing representative that covers the leftmost
target by the greedy one cannot shorten coverage to its right.
Two pointers suffice for linear time, or binary search in the
explicit coordinate formulas finds each next chosen index
without scanning every skipped target. Replacing a dominated
representative by one of its Pareto dominators cannot hurt.

## Replay

The following checks 6,480 rational tolerances against the full
frontier and compares the greedy bank size with interval-cover
dynamic programming.

```js
function test(d,h,g) {
 const X=Array.from({length:2*d+1},(_,i)=>[2*i+i%2,2*d-i]);
 const cover=(r,t)=>X[r].every((v,j)=>v*g<=X[t][j]*(g+h));
 const forced=X.flatMap(([a,b],i)=>i%2&&h*Math.max(a,b)<g?[i]:[]);
 const obs=X.flatMap((_,i)=>X.every((v,j)=>j===i||!cover(j,i))&&i%2?[i]:[]);
 if(JSON.stringify(forced)!==JSON.stringify(obs))throw Error("forced");
 const scalar=X.every((_,i)=>X.some((_,j)=>j%2===0&&cover(j,i)));
 const q=Math.floor(d/3),W=4*q+(d%3===0?1:3);
 if(scalar!==(h*W>=g))throw Error("threshold");
 let greedy=0;
 for(let t=0;t<X.length;){
  let j=X.length-1;
  while(!cover(j,t))j--;
  do{t++;}while(t<X.length&&cover(j,t));
  greedy++;
 }
 const memo=Array(X.length+1).fill(Infinity);memo[X.length]=0;
 for(let i=X.length-1;i>=0;i--)for(let j=0;j<X.length;j++)if(cover(j,i)){
  let t=i+1;while(t<X.length&&cover(j,t))t++;
  memo[i]=Math.min(memo[i],1+memo[t]);
 }
 if(greedy!==memo[0])throw Error("greedy");
}
let n=0;
for(let d=1;d<=20;d++)
for(let g=1;g<=24;g++)
for(let h=0;h<=g;h++){test(d,h,g);n++;}
console.log(n);
```
