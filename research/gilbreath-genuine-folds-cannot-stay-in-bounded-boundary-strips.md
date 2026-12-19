# Genuine folds escape both fixed boundary strips on consecutive primes

Let g_i=(p_(i+1)−p_i)/2 for the consecutive odd primes starting at 3. Write a^(t)=D^t g, where D takes adjacent absolute differences. A strict drop a^(t)_i>a^(t)_(i+1) is a genuine fold in constructing the output cell at depth t+1 and column i, since the subtraction right-parent minus left-parent is negative.

**In every pair of consecutive depth rows t,t+1, at least one has infinitely many strict drops.** Every depth row has infinitely many strict rises. Consequently genuine folds occur arbitrarily far from *both* the top and left boundary: for every pair of fixed strip widths, infinitely many genuine folds lie outside their union. This does not assume that the left apices stay binary.

## An arithmetic nonconstancy input

No fixed row is eventually constant. If a^(t) became a constant c>0, take q=c+1. [Shiu's strings of consecutive congruent primes](https://doi.org/10.1112/S0024610799007863) give arbitrarily far blocks of t+2 odd primes all congruent to 1 modulo 2q (use longer strings to pass any finite starting point). Their half-gaps are divisible by q, so their depth-t cell is divisible by q, contradicting c. If a^(t) were eventually zero, then for t>0 the previous row would be eventually constant. Descending would give either a positive constant at a fixed depth, already ruled out, or eventually-zero half-gaps, impossible. A row with only finitely many rises would be eventually nonincreasing in nonnegative integers, hence eventually constant.

## Adjacent monotone rows are incompatible

Each entry is bounded by the maximum of its source half-gaps (absolute differencing of nonnegative heights never raises that maximum). Hence
```
Σ_(i≤n) a^(t)_i ≤ (t+1) Σ_(j≤n+t) g_j = O_t(n log n),
```
using the standard prime-count estimate p_n=O(n log n). If row t has only finitely many drops, it is eventually nondecreasing; compare its value at n with the average over n,…,2n to get a^(t)_n=O_t(log n). Each later strict rise uses at least one unit, so row t+1 has at most O_t(log n) nonzero cells through column n. It has infinitely many nonzero cells, since row t is not eventually constant. It also has infinitely many zeros. Hence row t+1 has infinitely many strict drops (and rises). If row t already has infinitely many strict drops there is nothing to prove.

Since t can be arbitrarily large and an infinite set of columns is unbounded, this rules out confined folding outside either boundary separately or outside their union. It strengthens the [entirely nonfolding-tail obstruction](gilbreath-binary-nonfolding-tail-cannot-be-consecutive-primes.md) geometrically. It does not prove a positive asymptotic density of drops in each fixed row or control whether a fold heats an apex.

## Integer check, primes through 99,991

For example, there are 2,246 rises and 2,246 strict drops in depth row 127; the last drop there is at column 9,454, zero-based. The finite census checks seven preselected depths and is separate from the infinite argument.

```js
const N=100000, mark=new Uint8Array(N+1),P=[];
for(let p=3;p<=N;p+=2)if(!mark[p]){
 P.push(p);for(let v=p*p;v<=N;v+=2*p)mark[v]=1;
}
let a=P.slice(1).map((p,i)=>(p-P[i])/2), records=[];
for(let t=0;t<=128;t++){
 let rise=0,fall=0,flat=0,lastFall=-1;
 let next=[];
 for(let i=0;i+1<a.length;i++){
  const d=a[i+1]-a[i];if(d>0)rise++;else if(d<0){fall++;lastFall=i;}else flat++;
  next.push(Math.abs(d));
 }
 if([0,1,7,15,31,63,127].includes(t))records.push([t,rise,fall,flat,lastFall]);
 a=next;
}
const want=[[0,4612,4543,434,9588],[1,3976,3926,1686,9586],
 [7,3113,3177,3292,9579],[15,2499,2529,4546,9572],
 [31,2327,2323,4908,9557],[63,2303,2304,4919,9524],
 [127,2246,2246,4970,9454]];
if(P.at(-1)!==99991||JSON.stringify(records)!==JSON.stringify(want))throw Error("fold census");

```
