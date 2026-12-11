# The Pollock bank stays in the Clebsch shell almost to a half-square-root radius

The [independent-center obstruction](pollock_two_center_narrow_box_quadratic_norm_obstruction_20261211.md) used a radius $o(\sqrt m)$ and two reflected pairs. The following conclusion is stronger: **without imposing any pairing at all**, almost every bank defect has no five-term representation in a box of radius nearly $\sqrt m/2$. It follows by extending [Cauchy's fixed-sum Clebsch shell](cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md) to an all-sums box, including the first integer gap where a different sum could enter.

Write $N=5T(m)+md$, with odd $m$, $m^{2/3}/4\le d\le m^{2/3}/2$, and $d\equiv6\bmod8$. This includes the locally soluble odd bank's defects $d=\Delta/2$. Let $H$ be an integer radius, and define
$$
 P_H=2H^2-(m-1)/2,\qquad
 G_H=H-2-(H^2-H-2)/(2m).
$$
For all sufficiently large $m$, every representation with the five indices in $[m-H,m+H]$ has index sum $5m$ if $d>P_H$. This is the exact boundary $H<\tfrac12\sqrt{m-1+2d}$. In the actual bank $m\equiv3\bmod4$, the stronger condition
$$
                         d>P_H-G_H,\qquad 3\le H\le 0.6\sqrt m
$$
still forces index sum $5m$. Here $G_H\sim H$ near the boundary. As a result, at each such center only $O_\epsilon(m^{4/9+\epsilon})$ bank defects can have a five-term witness in these boxes (allowing the radius to depend on the defect). This is a shrinking-box obstruction, not a statement about unrestricted Pollock.

## Exact maximum for a competing index sum

Let $r_i\in[-H,H]\cap\mathbb Z$ be the five offsets and $J=\sum r_i$. Expand:
$$
 md=(3m^2-1)J/6+\sum_i\big(mr_i^2/2+r_i^3/6\big).
$$
The quadratic-cubic part is nonnegative for $H\le0.6\sqrt m$, and $md=o(m^2)$, so $J>0$ is impossible. The same expansion gives $|J|=O(1)$ uniformly. For bounded $H$ it already forces $J=0$; otherwise $|J|<H$.

On the real section of the box with fixed sum $J$, the function $m x^2/2+x^3/6$ is strictly convex. A maximizer is a vertex, so at least four coordinates are pinned to $\pm H$. Since $|J|<H$, those four must be two of each sign, leaving $J$ as the fifth coordinate. Thus the maximum right-hand side occurs at $(H,H,-H,-H,J)$, up to permutation. If $J\le-2$, its value is negative for this radius range: the leading positive term $2mH^2\le0.72m^2$ cannot cancel $m^2J/2\le-m^2$, and the other terms are $O(m)$. For $J=-1$ the exact maximum is $mP_H$.

The second largest integer height at sum $J=-1$ is exactly $m(P_H-G_H)$, achieved at the sorted vector with entries
$$
                  H,\ H,\ -2,\ -H+1,\ -H.
$$
To show this, exclude the maximal vector and sort the coordinates. Either the second largest is at most $H-1$ or the second smallest is at least $-H+1$. In the first class the vector $(H,H-1,0,-H,-H)$ majorizes all possibilities: check the first two sums directly and use the bounds on the last one or two coordinates for the remaining sums. In the second class the vector $(H,H,-2,-H+1,-H)$ majorizes them, using the improved second-smallest bound for the third prefix. Convexity then bounds their heights by the respective witnesses. The first height deficit divided by $m$ is $H+(H^2-H)/(2m)$; the second is $G_H$, strictly smaller. The maximum height itself does not belong to the bank when $m\equiv3\bmod4$, since $P_H$ is odd while $d\equiv6\bmod8$. Thus the whole additional gap is available to force sum zero.

## Apply the all-index Clebsch count, not a pair chart

At index sum $5m$, Cauchy's fixed-sum theorem applies throughout this $d$-range: every positive witness lies on the zero-cubic shell $\sum r_i^3=0$, with $\sum r_i^2/2=d$. This theorem's short-shell hypothesis is $d+1<10^{1/3}m^{2/3}$, well above the present upper height. The fifteen rational lines of the [Clebsch surface](https://perso.imj-prg.fr/wp-content/uploads/debarre-pub/CIMPA2015i.pdf#page=27) all have norm $d=x^2+y^2$; these cannot hit $d\equiv6\bmod8$. For all other witnesses the zero-cubic count is $O_\epsilon(B^{4/3+\epsilon})$ by [Heath-Brown's theorem for a smooth cubic surface with three rational coplanar lines](https://matwbn.icm.edu.pl/ksiazki/aa/aa79/aa7913.pdf), applied to the Clebsch surface as verified in the fixed-sum note. Here the actual coordinate size is $B\le\sqrt{2d}=O(m^{1/3})$, not the original box size $H$ of order $\sqrt m$. There are therefore only $O_\epsilon(m^{4/9+\epsilon})$ possible defects. None of these steps assumes the indices fell into two pairs.

One useful correction to the earlier two-center norm count: its hypothesis $A=o(m^{1/3})$ was a sufficient way to rule out the zero-norm row, not necessary at prime $m$. If the nondegenerate norm constant $(s+t)(s^2+3st+t^2)+4mh$ vanished, reduction modulo the prime $m$ would force $m\mid s^2+3st+t^2$ since $0<|s+t|<m$. The quadratic is nonzero and $O(A^2)=o(m)$ throughout $A\le2H=o(\sqrt m)$, a contradiction. Thus the earlier norm-fibre count can be used without its $A^3=o(m)$ restriction.

## Replay

The code enumerates sorted five-tuples of sum $-1$ and checks the exact first and second heights at sixteen integer radii. The analytical argument gives both extrema at every radius and transfers the gap to the bank.

```js
const T=x=>(x*x*x-x)/6;
let checked=0,boxes=0;
for(let H=3;H<=18;H++){
 const m=4*H*H+1, P=2*H*H-(m-1)/2;
 let best=-Infinity,second=-Infinity;
 for(let a=-H;a<=H;a++)for(let b=a;b<=H;b++)for(let c=b;c<=H;c++)
 for(let d=c;d<=H;d++){
   const e=-1-a-b-c-d;if(e<d||e>H)continue;
   const load=[a,b,c,d,e].reduce((v,x)=>v+T(m+x),0)-5*T(m);
   if(load>best){second=best;best=load}else if(load<best&&load>second)second=load;
   checked++;
 }
 const deficit=m*(H-2)-(H*H-H-2)/2;
 if(best!==m*P||second!==best-deficit)throw Error([H,best,second,m*P,deficit]);
 boxes++;
}
console.log({boxes,checked});
```
