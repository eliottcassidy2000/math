# Rule 30's two rare rank events have the same tilted zero law

[Hardy's boundary theorem](./hardy_rule30_boolean_jacobian_boundary_rank_20261212.md) shows that one-step single-bit response is typically singular on a zero-right-wall strip but invertible on a ring. The opposite, rare events not only have the same counting exponent. They have the same **full exponential moment law for the number of input zeros**. In either rare ensemble, about **61.2674%** of input sites are zero; there is a Gaussian limit with variance asymptotic to **0.172675 times the width**. By [the two-step chain-defect rank formula](./lagrange_rule30_two_step_boolean_chain_defect_jordan_20261212.md), the same conditional limit holds for its rank (which differs from the zero count by at most one). These are laws under uniformly chosen finite inputs conditioned on a rank event, not under the single-seed orbit.

## Exact weighted enumerators

Let $A_w(u)$ be the sum of $u^{\#\mathrm{zeros}}$ over invertible zero-right-wall strips of width $w$, with either fixed left bit. Let $C_w(u)$ be the corresponding weighted sum over singular rings ($w\ge3$). Define
\[
 H(u,z)=1-u z^2-(u^3+u)z^3-(u^3+u^2)z^4.
\]
Then
\[
 \sum_{w\ge0} A_w(u) z^w=\frac{(1+z)(1+uz)}{H(u,z)},\qquad
 C_w(u)=[z^w]\left(-z\,\frac{\partial_z H(u,z)}{H(u,z)}
                      -\frac{2u^3z^3}{1-u^3z^3}\right)\quad(w\ge3).
\]

For the strip, weight a backward step by $u$ when the chosen input bit is zero, and by one otherwise. In Hardy's backward states $(y,s,t)$ group the two states with $(s,t)=(0,1)$ (their outgoing transitions are identical). The four counts $a,b,c,d$ are for $(0,1,0)$, that group, $(0,1,1)$ and $(1,1,1)$. The update is
\[
 (a,b,c,d)\mapsto (ub,\;uc+d,\;u(a+d),\;a+c).
\]
It starts at $(1,0,0,0)$ and acceptance reads $a+c+d$. The characteristic reciprocal polynomial is $H$: the first four coefficients of the numerator are $1,1+u,u,0$. No regrouping of states requiring equal weights has been assumed.

For the ring, keep Hardy's cyclic gap states and charge a gap of $g$ zeros by $u^g z^{g+1}$. Its two-state matrix is
\[
 W=\begin{pmatrix}
 0&(uz^2+u^2z^3)/(1-u^3z^3)\\
 z&(uz^2+u^3z^4)/(1-u^3z^3)
 \end{pmatrix}.
\]
Its determinant $\det(I-W)$ is $H/(1-u^3z^3)$. The logarithmic derivative counts the marked words as in Hardy's proof; the all-zero singular input adds $(uz)^w$ precisely when $3\mid w$. This yields the asserted correction term.

## Common exponential moments and Gaussian limit

For $u>0$, the four-state strip matrix is primitive (its positive-transition graph is strongly connected and has cycles of lengths 2 and 3). Let $\lambda(u)$ be its positive Perron root, equivalently the largest positive root of
\[
 \lambda^4-u\lambda^2-(u^3+u)\lambda-(u^3+u^2)=0 .
\]
It exceeds $u$, as substitution of $\lambda=u$ makes the polynomial negative. The strip enumerator is a positive Perron amplitude times $\lambda(u)^w$, up to an exponentially smaller error. The first term of the ring enumerator is the trace of the same four-state matrix to power $w$, and the remaining correction is $O(u^w)$. Thus **both** conditional logarithmic moment-generating functions, divided by $w$, tend to
\[
 f(t)=\log\lambda(e^t)-\log\lambda(1),
 \qquad u=e^t.
\]
Primitivity gives the same asymptotic with an analytic, nonzero multiplier in a neighborhood of $t=0$ and a uniform exponential error. Taylor expanding at $t/\sqrt w$ yields the Gaussian limit after centering by $\mu w$, where $\mu=f'(0)$ and the variance parameter is $f''(0)>0$; the analytic multipliers contribute only bounded corrections to the mean and variance. At $u=1$, $\lambda=\lambda(1)$ is the positive root of $\lambda^3-\lambda^2-2=0$, and
\[
 \mu=\frac{\lambda^2+4\lambda+5}{\lambda(4\lambda^3-2\lambda-2)}.
\]
Twice differentiating the same polynomial gives $\mu\in(0.61267,0.61268)$ and $f''(0)\in(0.17267,0.17268)$ (substitution of the root interval $(1.69562076955986,1.69562076955987)$ into the derivative formulas suffices). The unconditioned fair-input zero fraction tends to $1/2$, so the shift is macroscopic.

## Literal weighted replay

Run for widths through 12 with weights 1,2,3 (including the originally reported unweighted law). Each checked rank uses literal single flips.

```js
function rank(v){
 const piv=[];let n=0;
 for(let z of v)while(z){let j=31-Math.clz32(z);if(piv[j])z^=piv[j];else{piv[j]=z;n++;break}}
 return n;
}
const pop=x=>x?1+pop(x&(x-1)):0;
const I=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>+(i===j)));
const mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,x,i)=>s+x*B[i][j],0)));
for(const u of [1,2,3]){
 const M=[[0,u,0,0],[0,0,u,1],[u,0,0,u],[1,0,1,0]];
 let S=I;
 for(let w=1;w<=12;w++){
  S=mul(S,M);
  const n=1<<w,mask=n-1;
  for(const ring of [false,true]){
   if(ring&&w<3)continue;
   function F(x){
    let L=(x<<1)&mask,R=x>>1;
    if(ring){L|=x>>(w-1);R|=(x&1)<<(w-1);}
    return L^(x|R);
   }
   let actual=0;
   for(let x=0;x<n;x++){
    const full=rank(Array.from({length:w},(_,i)=>F(x^(1<<i))^F(x)))===w;
    if(full!==ring)actual+=u**(w-pop(x));
   }
   const want=ring?S.reduce((s,r,i)=>s+r[i],0)-2*u**w*+(w%3===0):
    S[0][0]+S[2][0]+S[3][0];
   if(actual!==want)throw Error([w,ring,u,actual,want]);
  }
 }
}
```
