# The rare winding-one wrap has an explicit count–work law

2026-12-10. The [stopped Farey solution](https://github.com/eliottcassidy2000/math/tree/c979a899f89d968fdac6c26244367fb46e31f6e4/05-knowledge/results/hamilton_macroscopic_depth_one_twelfth_20261210) says when the shallow optimum attains the maximal possible count \(r\): both neighboring reciprocal slopes must be legal. This special branch becomes rare at low relative depth, but it has an explicit limiting **conditional** law, including its optimal swap work. The same law holds in the simultaneous limit on integer boards with \(B\to\infty\), \(B=o(q)\), without primality. It is distinct from the unconditional sublinear Haar law.

## The event and its exact macroscopic mass

Write \(\alpha=r/q\in[0,1/2]\), \(\beta=B/q\); sample the shorter wrap uniformly. Call \(E_\beta\) the event \(\alpha>\beta\) and \(C_{\max}=r\). In the continuous macroscopic law, \(\alpha\) is uniform with density 2. For \(\alpha\in(1/(l+1),1/l)\), \(l\ge2\), winding one can attain the optimum exactly if both endpoints of the interval are within \(\beta\). Put \(\Delta_l=1/[l(l+1)]\). The excluded length in that interval is
\[
 \min\{\Delta_l,\ 2(\Delta_l-\beta)_+\}.
\]
If the interval meets the point \(\beta\), then \(\Delta_l\le\beta\), so no excluded length is accidentally counted in the deep branch. Let \(m\) be the largest \(l\ge2\) with \(\Delta_l>\beta\), and \(n\) the largest with \(\Delta_l>2\beta\), using 1 if a set is empty. Sum the excluded lengths telescopically. For \(0<\beta\le1/2\) the exact result is
\[
 \Pr(E_\beta)=
 \frac4{m+1}-\frac2{n+1}+4\beta(m-n)-2\beta.
\]
In particular put \(A=4-2\sqrt2\). Since \(m=\beta^{-1/2}+O(1)\), \(n=(2\beta)^{-1/2}+O(1)\),
\[
 \Pr(E_\beta)=2A\sqrt\beta+O(\beta).
\]
For a finite \(q\)-grid the excluded parts occupy only \(O(\beta^{-1/2})\) intervals. Endpoint rounding changes the probability by \(O(1/(q\sqrt\beta))\), which is \(o(\sqrt\beta)\) once \(B\to\infty\). Reciprocal endpoints themselves may be assigned to either neighboring chart; they satisfy the winding-one condition.

## The scaled location and work

On this event set \(X=\alpha/\sqrt\beta\) and \(U=\{1/\alpha\}\). Conditionally on \(E_\beta\), as \(\beta\downarrow0\), these converge to the uniform area law on
\[
 \mathcal D=\{(x,u):0<u<1,\quad 0<x<1/\sqrt{\max(u,1-u)}\},
 \qquad |\mathcal D|=A.
\]
Indeed \(\alpha=1/(l+u)\) and the reciprocal distances are \(u/[l(l+u)]\) and \((1-u)/[(l+1)(l+u)]\). Dividing them by \(\beta\) gives \(ux^2\) and \((1-u)x^2\), with vanishing error away from \(x=0\). The change of variable in each interval gives \(|d\alpha|/\sqrt\beta=\sqrt\beta\,du/(l\sqrt\beta+u\sqrt\beta)^2\). Summing over \(l\) is a Riemann sum in \(l\sqrt\beta\); then \(x=1/(l\sqrt\beta)\) produces flat \(dx\,du\). The contribution from \(x<\epsilon\) is bounded by \(2\epsilon\) in units of \(\sqrt\beta\), and there is no tail beyond \(x=\sqrt2+o(1)\) since the bracket gap must be at most \(2\beta\).

The same Riemann argument applies on the finite boards: on \(x\ge\epsilon\) each reciprocal interval in the relevant scale contains order \(B\) grid locations before clipping, with phase mesh \(O_\epsilon(1/B)\). Conditional clipping keeps one interval of phase values. For a Lipschitz test function in \((x,u)\) the error per reciprocal interval is \(O_\epsilon(1/q)\), by monotonicity of \(u\) there and bounded variation; summing over \(O_\epsilon(\beta^{-1/2})\) charts is negligible compared with \(\sqrt\beta\). The near-zero region is bounded as before. Thus no prime-board equidistribution is needed for this rare branch.

The maximum cycle count in units \(\sqrt{qB}\) is \(X\). Writing \(s=q-lr=rU\), the optimal number of swaps is \(s(r-s)\) by the winding-one work certificate. In units \(qB\), its limit is therefore \(V=X^2U(1-U)\). It is supported on \([0,1/2]\), with
\[
 \Pr(V>w)=
 \frac{
 4(\sqrt{1-w}-1/\sqrt 2)
 -2\sqrt w\,(\pi/2-2\arcsin\sqrt w)}{4-2\sqrt2},
 \qquad 0\le w\le1/2.
\]
Indeed, for work greater than \(w\) the area integral is
\(2\int_w^{1/2}[(1-u)^{-1/2}-\sqrt{w/(u(1-u))}]\,du\).
Integration of \(x^2u(1-u)\) over \(\mathcal D\) gives the conditional mean
\[
 E V=\frac{3-\sqrt2}{18}.
\]
Boundedness of the scaled work on the event (the pair is legal) also yields convergence of the conditional finite-board means. The results do not describe the much more common branch where a higher-winding type is needed.

## Integer replay

For example on \(q=1{,}000{,}000\), \(B=100\), directly test each reciprocal bracket using integers; the predicted limiting mass coefficient is \(2A\simeq2.34315\) and the predicted conditional scaled mean work is \(0.08810\ldots\).

~~~js
function check(q,B){
 let n=0,W=0;
 for(let r=B+1;r<=Math.floor(q/2);r++){
  const l=Math.floor(q/r),s=q-l*r;
  if(s!==0&&(s>B*l||r-s>B*(l+1)))continue;
  n++;W+=s*(r-s)/(q*B);
 }
 return [n/(Math.floor(q/2)+1)/Math.sqrt(B/q),W/n];
}
for(const [q,B]of [[100000,100],[1000000,100],[2000000,200]])
 console.log(q,B,check(q,B));
~~~
