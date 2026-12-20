# Packed-anchor prefix optima interlace across cardinalities

**Proved for the nonnegative interval model, even with arbitrary vertex fields.** The [prefix min-cut lift](https://github.com/eliottcassidy2000/math/blob/cd743f7a19504c5f372b545f4a489e7a95aaf25e/research/weil-bsd-packed-anchor-prefix-mincut-arbitrary-fields.md) lets us study the entire height sweep rather than one terminal cardinality. Let \(y_0=0\) and \(y_i-y_{i-1}\in\{0,1\}\). Define
\[
E(y)=\tfrac12\sum_{l<r}\theta_{lr}
 [2(y_r-y_{l-1})-(r-l+1)]^2
+\sum_i h_i[2(y_i-y_{i-1})-1]
\quad (\theta_{lr}\ge0).
\]
Write \(F(k)=\min_{y_n=k} E(y)\), \(0\le k\le n\). Then \(F\) is discretely convex, with sharp general lower bound \(F(k+1)+F(k-1)-2F(k)\ge4\theta_{1n}\). If \(Y^k\) is the coordinatewise least minimizing prefix path at cardinality \(k\), then
\[
Y_i^k\le Y_i^{k+1}\le Y_i^k+1\quad\text{at every }i .
\]
The actual selected subsets need not be nested.

## Convexity and strictness

Take optimal paths for \(k-1,k+1\), average coordinatewise, and round once down and once up. Both rounded paths still have all increments zero or one: the mean increments are 0, \(1/2\), or 1. Both end at \(k\). On every interval, the two rounded endpoint differences sum to the original two differences and differ by at most one from each other. Convexity of the squared interval cost therefore improves their combined score. The field contribution is unchanged, because it is linear. The full interval \([1,n]\) has differences \(k-1,k+1\) before and \(k,k\) after, contributing improvement \(4\theta_{1n}\). Equality is possible when this is the only nonzero coefficient and the fields vanish. Thus if \(\theta_{1n}>0\), rewarding each high choice by \(\lambda\) visits every cardinality in order, with strictly increasing switching prices \(F(k+1)-F(k)\). In the underlying linear-height packing, this applies when all high packs add the same total displacement, since then the height term is a common price per high choice.

## Least paths and interlacing

For one interval the only mixed dependence on its endpoints is \(-4\theta_{lr}y_{l-1}y_r\), so taking coordinatewise minimum and maximum of any two paths does not increase their total energy. Both operations preserve the step condition. At fixed endpoints each result is then also optimal, proving that the finite minimizing family has a coordinatewise least member.

Use minimum and maximum first on \(Y^k,Y^{k+1}\). Their endpoint cardinalities are \(k,k+1\), so their costs cannot improve separately; minimality of \(Y^k\) forces it to equal their coordinatewise minimum. For the other inequality use \(Y^k+1,Y^{k+1}\). Now the minimum starts at 0 and ends at \(k+1\), and the maximum starts at 1 and ends at \(k+1\). The energy is invariant under common translation of all prefix labels; subtracting 1 from the maximum gives a path in class \(k\). Again neither member can improve separately. Minimality in class \(k+1\) forces \(Y^{k+1}\) to be the minimum, proving the upper inequality.

Even in the geometric zero-field example of three identical equally spaced blocks, the unique high site at \(k=1\) is the middle site; at \(k=2\) the two endpoints are high. The high-site sets are disjoint, but the prefix paths interlace. This is the exact cumulative sidecar, not the stronger one-tree property that the [residue greedy prefixes](https://github.com/eliottcassidy2000/math/blob/c98b6dd338a59878760f19682743cd0d457abd3d/research/shannon-bsd-residue-tree-greedy-two-chart-flow-three-chart-matching.md) retain as literal selected sites. The [marked Collatz interval packing](https://github.com/eliottcassidy2000/math/blob/d90339b608ab80b357a72cd779056c63fe4d338b/research/collatz-mechanical-cylinder-capacity-lift-fence.md) also distinguishes an ordered capacity ledger from independent named bits. Neither correspondence identifies the BSD mixed-family endpoint.

## Replay

400 exhaustive fixtures with integral interval weights and signed fields. The code doubles the score to avoid half-integers.

```js
let seed=715,rand=m=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%m;
for(let n=2;n<=11;n++)for(let rep=0;rep<40;rep++){
 const h=Array.from({length:n},()=>rand(41)-20);
 const w=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i<j?rand(10)+1:0));
 const F=Array(n+1).fill(Infinity),Y=Array(n+1).fill(null);
 for(let m=0;m<2**n;m++){
  let a=[0],e=0;
  for(let i=0;i<n;i++){let b=(m>>i)&1;a.push(a.at(-1)+b);e+=2*h[i]*(2*b-1);}
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e+=w[i][j]*(2*(a[j+1]-a[i])-(j+1-i))**2;
  const k=a.at(-1);
  if(e<F[k]){F[k]=e;Y[k]=a;}
  else if(e===F[k])Y[k]=Y[k].map((v,i)=>Math.min(v,a[i]));
 }
 for(let k=1;k<n;k++)if(F[k+1]+F[k-1]-2*F[k]<8*w[0][n-1])throw Error('curvature');
 for(let k=0;k<n;k++)if(Y[k].some((v,i)=>Y[k+1][i]<v||Y[k+1][i]>v+1))throw Error('interlace');
}
console.log(400);
```
