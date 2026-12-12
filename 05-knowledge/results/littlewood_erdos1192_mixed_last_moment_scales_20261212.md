# Varying the last-moment scale does not evade the splitting-menu barrier

For fixed $r\ge 3$ and sufficiently large $p$, write
\[
 S_{a,v}=v+\left\{\sum_{i=1}^r(t_i,t_i^2,\ldots,t_i^{r-1},a t_i^r):
                     t_i\in\mathbb F_p\right\},
 \qquad a\in\mathbb F_p^\times,\quad v\in\mathbb F_p^r .
\]
For any $j$ distinct $(a,v)$ with $j=O_r(\log p)$,
\[
 \left|\bigcap_{i=1}^j S_{a_i,v_i}\right|
 =\frac{p^r}{(r!)^j}+O_r\!\left(jp^{r-1/2}+j^2p^{r-1}\right).
\]
The $a_i$ and all translation coordinates are arbitrary and can depend on $p$. Thus the existing moment-cover certificates that use only this intersection estimate apply unchanged to this enlarged family. In particular the quartic signed witness still excludes menus below $1.626949848\ldots\log p-O(\log\log p)$. These sets take all $r$ summands from one selected curve per menu entry; the result does not cover arbitrary sums mixing curves *within* an entry, or settle [Erdős #1192](https://conjectures.io/problems/erdos1192-erdos-1192).

## The two coefficients that separate scales

Let $\Delta(s_1,\ldots,s_r)$ be the discriminant of the monic polynomial constructed by Newton identities from its root moments. It is absolutely irreducible and weighted homogeneous of weight $r(r-1)$, giving weight $i$ to $s_i$. Irreducibility follows in elementary symmetric coordinates from the irreducible repeated-root locus, whose discriminant is generically reduced (at a single double root the local symmetric coordinate is the square of the root difference); Newton's invertible triangular change applies when $p>r$.

For the scaled translated curve the discriminant equation is
\[
 \Delta(s_1-v_1,\ldots,s_{r-1}-v_{r-1},a^{-1}(s_r-v_r)).
\]
Its top weighted component is $D_a=\Delta(s_1,\ldots,s_{r-1},a^{-1}s_r)$. To be associate for different $a$, even these top components must be proportional. Use $x=s_1,z=s_{r-1},w=s_r$ and set all other moments zero. There are three relevant coefficients:
* $w^{r-1}$ is nonzero, because the constant moment enters the polynomial as $-w/r$ and the derivative does not involve $w$.
* $z^r$ is nonzero, because at $x=w=0$ the polynomial is $Y^r-zY/(r-1)$ and is square-free for $z\ne0$.
* The ratio of the $xz w^{r-2}$ coefficient to the $w^{r-1}$ coefficient in $\Delta$ is $-(r-1)$.

For the last identity write the polynomial as $g_x(Y)-w/r$. The discriminant as a polynomial in $w$ is, up to a constant independent of the moments, the product over the $r-1$ critical roots $\zeta$ of the factors $g_x(\zeta)-w/r$. Thus the ratio of the immediate subleading to leading $w$ coefficient is $-r\sum_\zeta g_x(\zeta)$. At $x=0$ the critical roots satisfy $\zeta^{r-1}=z/[r(r-1)]$ and are distinct when $z\ne0$. The elementary symmetric generating series
\[
 \sum_{i\ge0}e_i u^i=\exp\!\left(\sum_{i\ge1}(-1)^{i-1}s_i u^i/i\right)
\]
read to degree $r$ gives $\left.\partial_x g_x(Y)\right|_{x=0}=-Y^{r-1}+z/(r-1)$. When differentiating a critical value the root-motion term drops out because $g'_x(\zeta)=0$. Its derivative is therefore $z/r$, and the ratio claims follow.

Comparison of the $z^r$ coefficients makes the proportionality scalar between $D_a$ and $D_{a'}$ equal to one. Then the two other coefficients demand $(a/a')^{r-1}=(a/a')^{r-2}=1$, forcing $a=a'$. This avoids mistaking ordinary root dilation for dilation of only the final moment. When the scales agree, the change of coordinates reduces to the previous [no nonzero translation stabilizer](https://github.com/eliottcassidy2000/math/commit/3010446ad64f3d54ba1a5048a52d035f4a0e48a7). Consequently all distinct pairs in the menu have distinct absolutely irreducible discriminant hypersurfaces.

## One-coordinate slicing survives the deformation

Fix the first $r-1$ moments and use the last as the line variable. The $i$-th polynomial has form $A_i(Y)-w/(ra_i)$, and each discriminant has degree $r-1$ in $w$ with constant nonzero leading coefficient. Irreducibility and distinctness make their self-discriminants and mutual resultants nonzero over the fraction field of the first coordinates. These tests have degree bounded only by $r$. Their combined zero sets remove $O_r(j^2 p^{r-2})$ slices.

The proof on remaining slices is precisely the [uniform ordered-root argument](https://github.com/eliottcassidy2000/math/commit/c7fb8473d272e5a6ff4a44a42b5c16db4426b610): the simple, disjoint finite branch points give transposition inertia in just one $S_r$ factor at a time. Each factor is transitive and generated normally by finite inertia because a tame cover of the projective line branched only at infinity is trivial. The geometric group of the tuple is therefore $S_r^j$. The ordered-root curve of degree $(r!)^j$ has genus $O_r(j(r!)^j)$ by tame Riemann–Hurwitz. Apply the [Weil curve bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) and divide by the number $(r!)^j$ of ordered lifts of a completely split unramified tuple. This leaves $p/(r!)^j+O_r(j\sqrt p)$ per good line. Count the finitely many branch points per line trivially and sum over good and bad lines to obtain the stated estimate.

Finally, the [signed tapered quartic witness](https://github.com/eliottcassidy2000/math/commit/532a54c19abd07e3e0506268b98fdee72095614b) depends only on the uniform estimate for intersection monomials and the independent reference density $1/r!$. Neither has changed. Hence varying this entire coordinate scale, even differently in every menu entry, leaves the same quartic logarithmic barrier.

## Exact coefficient replay

The following evaluates the Sylvester determinant at integer values of the last moment and extracts the leading two coefficients by finite differences. It verifies the mixed coefficient and both nonvanishing witnesses for 40 characteristic-degree pairs.

~~~js
const output=[];
for(const p of [23,29,53,101]){
 const mod=x=>(x%p+p)%p;
 const inv=x=>{for(let i=1;i<p;i++)if(mod(i*x)===1)return i;throw Error("zero inverse");};
 function det(A){
  let ans=1;
  for(let j=0;j<A.length;j++){
   let k=j;while(k<A.length&&!A[k][j])k++;
   if(k===A.length)return 0;
   if(k!==j){[A[j],A[k]]=[A[k],A[j]];ans=-ans;}
   ans=mod(ans*A[j][j]);const v=inv(A[j][j]);
   for(let k=j+1;k<A.length;k++){
    const c=mod(v*A[k][j]);
    for(let l=j;l<A.length;l++)A[k][l]=mod(A[k][l]-c*A[j][l]);
   }
  }return ans;
 }
 function discr(r,x,z,w){
  const s=Array(r+1).fill(0);s[1]=x;s[r-1]=z;s[r]=w;
  const e=[1];
  for(let k=1;k<=r;k++)e[k]=mod(inv(k)*e.slice().reverse().reduce((v,c,i)=>mod(v+(i%2?-1:1)*c*s[i+1]),0));
  const f=e.map((c,i)=>mod(i%2?-c:c)), g=f.slice(0,-1).map((c,i)=>mod(c*(r-i)));
  const N=2*r-1,M=Array.from({length:N},()=>Array(N).fill(0));
  for(let i=0;i<r-1;i++)f.forEach((c,j)=>M[i][i+j]=c);
  for(let i=0;i<r;i++)g.forEach((c,j)=>M[r-1+i][i+j]=c);
  return det(M); // disc times a sign, which cancels in the ratio
 }
 function leading(r,x,z){
  const n=r-1; let a=Array.from({length:r},(_,w)=>discr(r,x,z,w)), lead=0, sub=0, fact=1;
  for(let k=0;k<=n;k++){
   if(k===n-1)sub=mod(a[0]*inv(fact));
   if(k===n)lead=mod(a[0]*inv(fact));
   a=a.slice(1).map((v,i)=>mod(v-a[i]));fact=mod(fact*(k+1));
  }
  return [lead,mod(sub-lead*n*(n-1)*inv(2))];
 }
 for(let r=3;r<=12;r++){
  const [a,b]=leading(r,1,1),[a0,b0]=leading(r,1,0);
  if(!a||a!==a0||mod((b-b0)*inv(a))!==mod(1-r)||!discr(r,0,1,0))throw Error("coefficient");
 }
 output.push([p,10]);
}
return output;
~~~
