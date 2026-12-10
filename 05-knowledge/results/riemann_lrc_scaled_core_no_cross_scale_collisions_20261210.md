# The scaled Lonely Runner core is identifiable from the endpoints

At threshold \(1/14\), consider the primitive thirteen-speed sets
\[
V(D,w)=\{D,2D,\ldots,12D,w\},\quad (D,w)=1,
\]
with distinct speeds. **If two such sets have the same positive-length good-time components, then their core scales \(D\) agree.** Thus there are no cross-scale ordinary rational-grid census collisions. In particular the [common-scale census](riemann_lrc_scaled_block_complete_grid_collision_census_20261210.md) is complete within the whole primitive scaled-block family. No claim is made for arbitrary thirteen-speed sets.

For an endpoint write its reduced denominator as \(14h\) and call \(h\) its label. Every boundary of a positive component is a boundary of at least one individual speed gate. The original denominator is \(14v\) for that speed \(v\), and its numerator is \(1\) or \(-1\) modulo 14. Therefore the label is an integer dividing \(v\).

## Two visibility statements

**Core.** If \(D\ge2\), all six labels \(7D,8D,9D,10D,11D,12D\) occur at positive-component endpoints, whatever the extra speed \(w\). For the unscaled core \(\{1,\ldots,12\}\), the following entering endpoints certify those labels, with \(h\) in increasing order:
\[
(15/98,\ 43/112,\ 29/126,\ 43/140,\ 71/154,\ 155/168).
\]
They can be checked by direct intersection of the twelve closed gates (replay below). Write one of them as \(a/q\) in lowest terms with \(q=14h\). The core at scale \(D\) has the corresponding \(D\) entering endpoints \((a+jq)/(qD)\). An endpoint keeps its full denominator \(qD\) precisely when \(a+jq\) is coprime to \(D\). For each squarefree divisor \(d\) of \(D\) prime to \(q\), divisibility by \(d\) selects one class of \(j\bmod d\). Under multiplication by \(w\) the selected points project to a translated \(D/d\)-grid on the circle because \((D,w)=1\). The number strictly inside \((1/14,13/14)\) differs from \((6/7)D/d\) by at most one. By inclusion–exclusion, the number of full-denominator endpoints surviving strictly inside the gate is at least
\[
(6/7)D\prod_{\substack{p\mid D\\p\nmid q}}(1-1/p)-2^{\#\{p\mid D:p\nmid q\}}.
\]
The ratio of the product term without \(6/7\) to the power of two is at least \(2\sqrt{D/15}\): primes 2 and 7 are excluded, included primes at least 11 satisfy \((p-1)/2\ge \sqrt p\), and the only possible loss factors are \(1/\sqrt3\) and \(2/\sqrt5\). Prime powers and excluded primes beyond these inequalities only help. For \(D\ge6\) the displayed count is positive. The four scales \(2,3,4,5\) are checked exactly below by \(w\bmod qD\).

**Large extra gate.** If \(w\ge12000\), label \(w\) occurs at a positive-component endpoint. Take the entering edges \((14j+1)/(14w)\), retaining only those whose numerator is coprime to \(w\). Project them by \(D\) into the strict core interval \((1/14,13/168)\) of length \(1/168\). Inclusion–exclusion as above, now with the congruence \(14j+1\equiv0\bmod d\) and a projected \(w/d\)-grid, gives a surviving count at least
\[
\frac{w}{168}\prod_{\substack{p\mid w\\p\nmid14}}(1-1/p)-2^{\#\{p\mid w:p\nmid14\}}.
\]
In the ratio of \(w\) times the product to the power of two, each prime \(p\ge11\) now satisfies \((p-1)/2\ge p^{2/3}\); the only loss factors are \(1/3^{2/3}\) and \(2/5^{2/3}\). So the ratio is at least \(2(w/15)^{2/3}>168\) for \(w\ge12000\). Such an entering edge is genuine after imposing the core, and its label is exactly \(w\).

## Why different scales cannot share the endpoint set

Suppose \(D>E\ge1\) and two sets with extras \(w,v\) have the same positive components. All six labels \(hD\), \(7\le h\le12\), must then divide some core speed \(jE\), \(1\le j\le12\), or the extra \(v\).

If \(\gcd(D,E)>1\), the label \(12D\) cannot divide \(v\), since \(\gcd(E,v)=1\). Nor can it divide a speed at most \(12E\). Thus assume \(\gcd(D,E)=1\). All labels that cannot divide any \(jE\) must divide \(v\); write their least common multiple as \(M\). If \(D\ge13\), every label falls into that group, since \(D\mid j\) would be required. Thus \(M=27720D\). For \(2\le D\le12\), the exact finite check below gives \(M\ge30240\) on all 45 coprime pairs \(E<D\); in this range \(hD\) can divide a core speed precisely when \(hD/\gcd(hD,E)\le12\).

In either case \(M\) is a multiple of \(D\), exceeds \(12D\), and exceeds 12000. Therefore \(v\ge M\) has its full label by large-gate visibility on the scale-\(E\) side. On the scale-\(D\) side no core speed is large enough to supply it; and \(v\) cannot divide \(w\), since \(D\mid v\) but \((D,w)=1\). This contradicts equality of the endpoint sets. By [positive-interval reconstruction from ordinary rational grids](riemann_lrc_grid_census_interval_tomography_20261210.md), equality of the ordinary census would imply exactly that prohibited equality.

## Exact small checks

All arithmetic below is integral and within the exactly representable range of JavaScript numbers.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a, Q=388080;
const A=[[7,15],[8,43],[9,29],[10,43],[11,71],[12,155]];
let core=[[0,Q]];
for(let v=1;v<=12;v++){
  const tmp=[];
  for(let j=0;j<v;j++)for(const [l,r] of core){
    const L=Math.max(l,(14*j+1)*(Q/(14*v)));
    const R=Math.min(r,(14*j+13)*(Q/(14*v)));
    if(L<=R)tmp.push([L,R]);
  }
  core=tmp;
}
if(!core.some(([l,r])=>l===Q/14 && r===13*(Q/168)))throw Error("core window");
for(const [h,a] of A){
  const q=14*h;
  if(gcd(a,q)!==1||!core.some(([l,r])=>l===a*(Q/q)&&r>l))throw Error("edge");
  for(let D=2;D<=5;D++)for(let w=1;w<q*D;w++)if(gcd(D,w)===1){
    let seen=false;
    for(let j=0;j<D;j++){
      const n=a+j*q, r=(w*n)%(q*D);
      if(gcd(D,n)===1 && 14*r>q*D && 14*r<13*q*D)seen=true;
    }
    if(!seen)throw Error("small scale");
  }
}
let n=0, min=Infinity;
for(let D=2;D<=12;D++)for(let E=1;E<D;E++)if(gcd(D,E)===1){
  let m=1;
  for(const [h] of A)if(h*D/gcd(h*D,E)>12)m=m/gcd(m,h*D)*h*D;
  n++; min=Math.min(min,m);
}
if(n!==45 || min!==30240)throw Error("scale comparison");
~~~
