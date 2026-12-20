# Exact erasure failure counts through two lines in integral boxes

Use [Euler's support theorem](https://github.com/eliottcassidy2000/math/blob/1579e2f5a338a133636fad44768493686ea976ae/research/euler-integral-box-support-through-two-lines.md) for equal shore lengths n≥5. Unlike the word enumerator, this counts masks, not values. It holds uniformly over any nontrivial abelian coefficient group, despite the group-dependent hole at weight 2n−1.

Let r be the number of shores, N=n^r, L=r n^(r−1), I=C(r,2)N, and J=C(L,2)−I. With out-of-range binomials zero, the exact count of failing t-erasure masks for t≤2n is
```
L C(N−n,t−n)
− I C(N−2n+1,t−2n+1)
− J C(N−2n,t−2n)
+ I C(N−2n+1,t−2n+2).
```
Divide by C(N,t) for the uniform failure probability.

Proof: by the support theorem, an ambiguity either contains a whole line, or contains the two arms of an intersecting pair with the center omitted. The masks containing lines are counted by the first term. No three lines can fit because their union has size at least 3n−3>2n. The next two terms subtract the intersections for distinct lines that do and do not intersect. If the center of a cross is included, it yields two full lines and has already been counted. With the center excluded, no full line fits: the two defining lines are incomplete and any other line meets the cross in at most two cells, so the union with that line has size at least 3n−4>2n. Likewise two distinct incomplete crosses cannot fit: if they share no defining line their intersection has size at most four; if they share one, the intersection is at most n (at most n−1 on that line and one elsewhere). In either case their union exceeds 2n. The last term therefore counts all remaining masks exactly. Opposite nonzero labels always exist, so the last term has no dependence on the coefficient alphabet beyond being nontrivial.

At n=5, r=2, exhaustive counts for t=8,9,10 are 11,425, 48,825, and 157,620. This is the erasure-budget counterpart of the first two comparison shells, not the BSD arithmetic height comparison.

```js

const n=5,N=n*n,R=[],C=[];for(let i=0;i<n;i++){let a=0,b=0;for(let j=0;j<n;j++){a|=1<<(i*n+j);b|=1<<(j*n+i);}R.push(a);C.push(b);}
const support=R.concat(C,R.flatMap(a=>C.map(b=>a^b)));
const S=[];
for(let t=8;t<=10;t++){
 let total=0,bad=0;
 for(let M=(1<<t)-1;M<1<<N;){if(support.some(v=>(M&v)===v))bad++;total++;const x=M&-M,y=M+x;M=y|((M^y)>>>2)/x;}
 S.push([t,total,bad]);
}
console.log(S);if(S.map(x=>x[2]).join()!=="11425,48825,157620")throw Error(S);
```
