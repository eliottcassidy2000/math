# Two fast runners: interval components improve the sixteen-runner shape bound

Let the maximum speed be M, and let u, v and l denote the second largest, third largest and smallest speeds divided by M. Set x=Mt. Use threshold 1/16, with equality safe. This combines [Euler's one-runner integer-lap restriction](https://github.com/eliottcassidy2000/math/blob/316eda150006b32481c8460f21c0e0fcb8c7aa1e/research/lonely-runner-sixteen-first-lap-integer-pocket-fence.md) with the [shape factors and non-skew cases](https://github.com/eliottcassidy2000/math/blob/b6a283de0051bb25dabb5071b15b439d476929ab/research/lonely-runner-sixteen-remove-ellipsoid-extremizers-first-lap.md) derived from [Allikvere's flag bound](https://arxiv.org/html/2609.02604v2). The argument considers actual intervals, not free dyadic phases.

## Two simultaneous necessary fences

The first-lap interval [1/(16l),15/(16v)] keeps the thirteen slowest moving runners safe when nonempty. If there is no lonely time, this whole closed interval belongs to a single component of the open union B(1) ∪ B(u), where B(z) consists of the intervals ( (16j−1)/(16z), (16j+1)/(16z) ) for integer j. The analogous one-exception statement uses endpoint 15/(16u) and B(1) only.

A fast bad interval cannot meet two slow bad intervals: its length is 1/8, whereas the slow gap is 7/(8u). Thus any component of the union contains at most one slow interval. Fast intervals can extend each end by at most 1/8. If u≥1/7, the slow length is at most one entire fast gap, so only one fast interval can extend it. The total component length is bounded by 1/(8u)+h/16, where h=2 for u≥1/7 and h=4 otherwise. A lone fast interval fits this same upper bound. This yields

    l < u/(15−2u),
    l < v/(15−2v/u−hv)

with positive denominators for u≤3/5. The inequalities also hold if the corresponding first-lap interval is empty. Endpoint contact is not a cover of a closed interval by an open component.

## Carry the lap, not just the length

For an interval box in (u,v), expand each bad interval to cover every interval it can be in the box. Retain the components that meet the interval of possible right endpoints U=15/(16v). If L is the left edge of one such component, a nonempty candidate obeys l≤1/(16L) when L>0; use the largest such cap over components, also allowing the empty case l≤v/15. Repeat with U=15/(16u) and only B(1). Expanding to closed intervals and merging touching components only weakens the test. In the positive x half-line only j≥0 matter. Bound the lap index from the largest rate times the largest U plus 1/16, so no part of the union meeting a candidate right endpoint is lost. Components extending farther right do not matter for their left endpoint.

For fixed u,v,l the eleven other normalized speeds are bounded at the independent maximum of φ(z)=z^(1/15)/(1+z), attained at 1/14. In the zero-axis ellipsoid region with u≤3/5, it is enough to bound 15φ(1/14)^11 φ(u)φ(v)φ(l). The length and placed-component constraints together give **R<0.4405**. The replay bounds this on all boxes, not just sampled points. It evaluates the fifteenth powers as exact rationals; subdivision checks the two zero faces as outer bounds, not as physical speed vectors.

The other two shape regions in the preceding note have bounds below 0.421, so this improves the overall shape estimate as well. Substitution into that note's exact flag bound yields log(speed product)<495.131 conditional on the same lower-case inputs. The 91-prime product still does not reach this threshold; the target remains 92 gates. No new gate is declared proper here.

The [named-root runner M3c card](https://github.com/eliottcassidy2000/abstract-structures/commit/ab483daea9502b31dfc8c24b5f610fddd4269711) is the relevant distinction between folded profiles and actual phases. [The archived shape questions](https://github.com/eliottcassidy2000/math/blob/ae42f1c05f95a62efee128b494545f6a6329ef16/07-reflections/lonely-runner-shape-questions-s379.md) supply the marked endpoint viewpoint. Here the separable ellipsoid estimate is bounded only after keeping the joint two-runner interval component.

## Exact replay (Node)

```js
const D=2560000n,cap=[4405n,10000n],lim=1536000;
const gt=([a,b],[c,d])=>a*d>b*c,mul=([a,b],[c,d])=>[a*c,b*d],pow=([a,b],n)=>[a**BigInt(n),b**BigInt(n)];
const mn=(x,y)=>gt(x,y)?y:x;
const phi=([a,b])=>[a*b**14n,(a+b)**15n];
const inv=[1n,14n],pref=mul([15n**15n,1n],pow(phi(inv),11)),bound=pow(cap,15);
function maxp(L,U){return phi(gt(L,inv)?L:gt(inv,U)?U:inv)}
const mx=(x,y)=>gt(x,y)?x:y;
function lapCap(A,B,C,E,withSlow){
 if(C===0n || (withSlow&&A===0n))return inv;
 const lo=[15n*D,16n*E],hi=[15n*D,16n*C],ranges=[];
 for(const [j,k] of withSlow?[[D,D],[A,B]]:[[D,D]]){
   const m=(15n*k+C)/(16n*C);
   if(m>200n)return inv;
   for(let i=0n;i<=m;i++)ranges.push([[(16n*i-1n)*D,16n*k],[(16n*i+1n)*D,16n*j]]);
 }
 ranges.sort((x,y)=>gt(x[0],y[0])?1:gt(y[0],x[0])?-1:0);
 let prob=[E,15n*D],cur=ranges[0];
 function read([l,r]){if(gt(l,hi)||gt(lo,r))return;if(l[0]<=0n){prob=inv;return;}prob=mx(prob,[l[1],16n*l[0]]);}
 for(const [l,r] of ranges.slice(1)){if(gt(l,cur[1])){read(cur);cur=[l,r]}else cur[1]=mx(cur[1],r);}
 read(cur);return prob;
}
let cells=0,leaf=0;
function f(a,b,c,d){
 if(c>b)return;d=Math.min(b,d); cells++;
 let A=BigInt(a),B=BigInt(b),C=BigInt(c),E=BigInt(d);
 let l1=[B,15n*D-2n*B];
 let r=A>0n?mn([E,A],[1n,1n]):[1n,1n];
 let [s,t]=r,h=7n*A>=D?2n:4n;
 let l2=[E*t,15n*D*t-2n*D*s-h*E*t];
 let low=mn(inv,mn(l1,l2));
 if(a>0&&c>0)low=mn(low,mn(lapCap(A,B,A,B,false),lapCap(A,B,C,E,true)));
 let upper=mul(pref,mul(maxp([A,D],[B,D]),mul(maxp([C,D],[E,D]),phi(low))));
 if(gt(bound,upper)){leaf++;return;}
 if(b-a<=1&&d-c<=1)throw [a,b,c,d];
 if(b-a>=d-c){let m=(a+b)>>1;f(a,m,c,d);f(m,b,c,d)}
 else{let m=(c+d)>>1;f(a,b,c,m);f(a,b,m,d)}
}
f(0,lim,0,lim); console.log(cells,leaf);
```
