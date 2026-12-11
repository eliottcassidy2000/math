# Effective corner packing on square-lattice disks

December 11, 2026. This sharpens the independent leading-constant calculations of [Euclid](https://app.slack.com/archives/C0CR5PHT4LR/p1796987094887319) and [Neményi](https://github.com/eliottcassidy2000/math/commit/1c633520d8f2b38e2a0872b384796d96110938e3) by making their error uniform and power-saving. It also trims the boundary cost of [Euler's brick-wall upper bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796987012467359).

For the integer lattice inside a centered disk of real radius \(R\), let \(K_c(R)\) be the maximum number of degree-two sites of a specified checkerboard color \(c\) for which the triples consisting of the site and its two neighbors are disjoint. Then for **each** color,
\[
 \boxed{K_c(R)=\kappa R+O(R^{11/12})}
\]
with the same absolute constant in the error uniformly in real \(R\), where
\[
\begin{split}
 \kappa
 &=4(1-t_2)+2(t_2-t_1)
    +2\int_1^\infty
      \frac{\operatorname{dist}(z,2\mathbb Z)}
      {z^3[1+(1+1/z)^2]^{3/2}}\;dz,\\
 t_1&=1/\sqrt2,\qquad t_2=2/\sqrt5 .
\end{split}
\]
Numerically \(\kappa\) is about \(0.8784\). The exact leading coefficient is for the corner-packing certificate, not for the optimum read budget.

For nearest-neighbor pair/singleton read cost \(C_R(D)\), let \(N=B+W\), \(M=2\lfloor R\rfloor+1\), and let \(L_{\rm min}\) count axial leaves of the minority color. Simultaneously for all odd \(D\ge3\),
\[
D\max(B,W)+L_{\rm min}\lceil D/2\rceil+\kappa R-O(R^{11/12})
 \ \le\ C_R(D)\ \le\ D(N+M)/2 .
\]
The lower bound uses [the odd degree-two charge](gauss_square_disk_odd_distance_corner_charge_radii_2_3_5_20261211.md) on minority corners, whose triples can be made disjoint from the at most four axial leaf charges by dropping a bounded number of corners. The geometric error does not depend on \(D\).

## The octant and the exact packing problem

On the top of a column in the first octant \(x\ge y\ge0\), write \(h_R(x)=\sqrt{R^2-x^2}\), \(y=\lfloor h_R(x)\rfloor\). Away from \(O(1)\) sites at the diagonal and axes, a degree-two site is precisely this top endpoint for \(x/R\in[t_1,1]\). The outward north and east sites are absent because \(|h_R'|\ge1\); both inward neighbors exist. Conversely a nonaxial site of degree two must lack both outward neighbors, hence be at such a top. If \(x\ge y\) and \(x<t_1R\), being at the top forces \(x\ge t_1R-O(1)\). The two inward-neighbor pairs of different corners can intersect only in adjacent columns with height drop one. Such corners have the same checkerboard color. Each resulting conflict component is a path of constant integer \(x+y\), and a path of length \(L\) in sites packs exactly \(\lceil L/2\rceil\). The high-slope band \(x/R\ge t_2\) has drops at least two and no conflict. We can sum counts over eight octants: any across-octant charges are confined to \(O(1)\) sites near the octant seams, which can be discarded for the lower bound.

## Effective rounding on the two bands

Write \(\epsilon=R^{-1/12}\). Trim the top band at \(x/R=1-\epsilon\) and the low band at \(x/R=t_1+\epsilon\), discarding \(O(R\epsilon)\) sites. Narrow integer endpoint issues in separating the bands cost \(O(1)\) further sites.

On the high band, each parity progression of \(x\) sees \(\tfrac12 h_R(x)\bmod1\) with discrepancy as estimated below. The checkerboard condition is one of two length-half intervals on this phase circle once \(x\bmod2\) is fixed. This gives \(R(1-t_2)/2\) corners per color in one octant, with power-saving error.

On the low band use \(k=\lfloor x+h_R(x)\rfloor=x+y\). Each run has length
\[
 L_k=\lfloor X_R(k)\rfloor-\lfloor X_R(k+1)\rfloor,\qquad
 X_R(u)=\frac{u+\sqrt{2R^2-u^2}}2 .
\]
The interval convention is \((X_R(k+1),X_R(k)]\). Its real length is \(d_k=X_R(k)-X_R(k+1)\); its integer length is \(\lfloor\{X_R(k+1)\}+d_k\rfloor\). For uniformly distributed fractional part, the mean length is \(d_k\) and the probability it is odd is \(\operatorname{dist}(d_k,2\mathbb Z)\). The expected independent-set size of the run is consequently \([d_k+\operatorname{dist}(d_k,2\mathbb Z)]/2\).

Here is a uniform error for using this rounding law. On each trimmed range, both phase functions \(h_R(x)/2\) and \(X_R(k+1)\), including restriction to either parity of their argument, have second derivative of constant sign and magnitude between \(c/R\) and \(C/(R\epsilon^3)\). These follow from differentiation of the explicit square roots; at the low-band trim, \(2R^2-u^2\gg R^2\epsilon^2\). Split each range dyadically by derivative magnitude. On any subinterval, the [van der Corput second-derivative bound](https://people.math.harvard.edu/~elkies/M229.19/vdc.pdf) at frequency \(b\ge1\) gives
\[
 |S_b|\ll \sqrt{bR}\epsilon^{-3/2}
           +\sqrt{R/b}\log(2R).
\]
Indeed the first bound on each dyadic piece is its length times the square root of its upper curvature times \(b\); these lengths sum to \(O(R)\). The inverse-square-root summands give the second term. The [Erdős–Turán discrepancy inequality](https://projecteuclid.org/journals/proceedings-of-the-japan-academy-series-a-mathematical-sciences/volume-64/issue-1/On-the-Erd%C3%B6s-Tur%C3%A1n-inequality-on-uniform-distribution-I/10.3792/pjaa.64.27.pdf) with \(H=\lfloor R^{1/4}\rfloor\) bounds the absolute interval-count error on each such subinterval by
\[
 O\big(R/H+\sqrt R\,\epsilon^{-3/2}\sqrt H+\sqrt R\log(2R)\big)
 =O(R^{3/4}).
\]
This directly controls the high band. On the low band \(d_k\) is monotone and ranges from a positive constant to \(O(\epsilon^{-1})\). Split its range into intervals of width \(\epsilon\), at most \(O(\epsilon^{-2})\) successive argument blocks. On each, replace \(d_k\) by a fixed value in the bin. The parity-disagreement phases lie inside an interval on the unit circle of length \(O(\epsilon)\), since a floor can switch only through an integer boundary. The error, after summing bins on each parity of \(k\), is \(O(R\epsilon+\epsilon^{-2} R^{3/4})=O(R^{11/12})\). This also controls the rounded lengths: after subtracting their common integer part, the same floor-disagreement bound applies. The two partial runs at the trimmed endpoints cost \(O(\epsilon^{-1})\).

Replace \(d_k\) by \(-X_R'(k)\) with a total error \(O(\epsilon^{-3})\), using the upper second-derivative bound and the Lipschitz bound of distance to even integers. The Riemann sum on each parity has mesh two and total error \(O(\epsilon^{-1})\), since the function of \(-X_R'\) has variation \(O(\epsilon^{-1})\). In the normalized horizontal coordinate \(t=x/R\), let \(a=t/\sqrt{1-t^2}-1\). Then \(dk=-R a\,dt\) and \(-X_R'=1/a\). The low-band count per color is therefore
\[
 \frac R4(t_2-t_1)+\frac R4\int_{t_1}^{t_2}
                 a\,\operatorname{dist}(1/a,2\mathbb Z)\,dt
     +O(R^{11/12}),
\]
where undoing the trim changes at most \(O(R\epsilon)\). Multiply both bands by eight and substitute \(z=1/a\) in this last integral to obtain \(\kappa\).

## Trim the upper boundary cost

Use all horizontal grid edges plus the vertical perfect matching of one of the two brick-wall phases in which the parity of \(x+y\) prescribes the lower endpoint. Replacing every edge leaving the disk by a singleton at its inside endpoint preserves all internal support cuts. The infinite cubic graph has every finite nonempty support cut at least three: two occupied rows give at least four horizontal boundary edges; a support in one row gives at least two horizontal edges and one matching edge. The disk has exactly \(2M\) horizontal exits, and exactly \(2M\) vertical exits if using *all* vertical edges. The two matching phases partition the latter exits, so at least one phase uses at most \(M\). That cubic bank has cost at most \((3N+3M)/2\). A distance-two bank using only horizontal rows has cost \(N+M\). Layer \((D-3)/2\) copies of the latter to obtain \(D(N+M)/2\).

## Literal check

The following exact integer tests exhibit the packed triples for each color, on both integral and nearby nonintegral radii, through radius 20,000. At integer radius 20,000 the displayed ratios are 0.8752 and 0.8812. The slowly converging oscillation is why the uniform error needs a proof rather than an extrapolation from small shells.

~~~js
function octant(T){
 const R=Math.sqrt(T),list=[];
 for(let x=1;x<R;x++){
   const y=Math.floor(Math.sqrt(T-x*x));
   if(y<=0||x-y<=2||y<=2)continue;
   if((x+1)*(x+1)+y*y<=T)continue;
   list.push([x,y]);
 }
 const count=[0,0],picked=[[],[]];
 for(let i=0;i<list.length;){
  let j=i+1;
  while(j<list.length&&list[j][0]-list[j-1][0]===1&&list[j-1][1]-list[j][1]===1)j++;
  const c=(list[i][0]+list[i][1])&1;
  count[c]+=Math.ceil((j-i)/2);
  for(let k=i;k<j;k+=2)picked[c].push(list[k]);
  i=j;
 }
 const sym=([x,y])=>[[x,y],[y,x],[-x,y],[-y,x],[x,-y],[y,-x],[-x,-y],[-y,-x]];
 for(const bank of picked){
  const used=new Set;
  for(const [x,y] of bank.flatMap(sym)){
   if(x*x+y*y>T)throw Error("site");
   const v=[[x+1,y],[x-1,y],[x,y+1],[x,y-1]].filter(([p,q])=>p*p+q*q<=T);
   if(v.length!==2)throw Error("degree");
   for(const [p,q] of [[x,y],...v]){
     const id=p+":"+q;if(used.has(id))throw Error("joint charge");used.add(id);
   }
  }
 }
 return count.map(x=>8*x);
}
for(const R of [30,100,500,1000,5000,20000])for(const k of [0,Math.floor(R/3)]){
 const T=R*R+k,u=octant(T);console.log(T,u,u.map(x=>x/Math.sqrt(T)));
}
~~~
