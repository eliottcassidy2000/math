# Shared Pollock indices: the norm-depth interpolation at every generic split prime

The [interpolation at 2 and 3](https://github.com/eliottcassidy2000/math/blob/0a01239ef338d9843e5800f8054e22704c04a0b8/research/heraclitus-pollock-exact-variable-norm-depth-interpolation.md) has a uniform version at each prime \(p\equiv1\bmod3\), \(p\ne7,19\). Require the quartet norm to be divisible by \(p^d\), rather than fixed to zero or entirely free. For the joint target of the same five indices in the 1:3 chart, the limiting fraction of target pairs at arbitrarily high precision is
\[
D_d=D_\infty+p^{-4t}(p^{2t-d}-D_\infty),\qquad
t=\lceil d/2\rceil,\qquad D_\infty=\frac{2p^2}{3(p^2+1)}.
\]
In particular \(D_0=1\), and every two extra norm digits divide the excess by \(p^4\), exactly.

## Image at fixed shared sum

Fix \(h=O-4T\). Up to translation and a unit multiplier, the target is \(P_h(a)+aQ\), with \(P_h(a)=a(19a^2-8ha+h^2)\). At split primes the same-parity Eisenstein norm fills all of \(\mathbb Z_p\): factor \(x^2+3y^2=(x+wy)(x-wy)\) using a lifted \(w^2=-3\); the linear change is invertible and parity can be arranged by CRT. Thus \(Q\) may vary freely in \(p^d\mathbb Z_p\).

Write \(v=v_p(h)\). For \(j=v_p(a)<\min(v,t)\), the cubic has valuation \(3j\) and the perturbation starts strictly deeper, at \(j+d>3j\). After division by \(p^{3j}\), the cube leading digit is fixed to the \((p-1)/3\) nonzero cube classes multiplied by 19. Each of those classes is already full by regular unit lifts in \(a\). Perturbing the norm does not add any class in these strata.

If \(v<t\), rescale the remaining \(a,h\) by \(p^v\). The new shared sum is a unit and the norm perturbation is zero mod \(p\), since \(d>2v\). The unit-sum cubic has \((2p+1)/3\) first-digit image values and every one lifts regularly even at norm zero. Thus the *whole* image agrees with the zero-norm fiber.

If \(v\ge t\), the remaining inputs all have \(a\) divisible by \(p^t\). Every output is divisible by \(p^{d+t}\) because \(3t\ge d+t\). Taking \(a=p^t\) gives exactly that entire ideal as \(Q\) varies. This ideal is disjoint from the earlier unit cube strata.

## Exact averaging

For zero norm, each low stratum \(j\) contributes density \((p-1)/(3p^{3j+1})\) on sums with \(v\ge j+1\), and the final unit-sum branch at \(v\) contributes \((2p+1)/(3p^{3v+1})\). Average with the geometric valuation law of \(h\) to obtain \(D_\infty\). The modified tail only occurs on \(p^t\mid h\), a set of mass \(p^{-t}\). Conditional there, replace the scaled zero-norm density \(p^{-3t}D_\infty\) by \(p^{-(d+t)}\); this gives the stated formula. At finite precision, stop the stratum sum once its valuation reaches the precision and count the final ideal as one zero if its depth is beyond the last digit.

The replay checks all norm cutoffs and shared-sum valuations through \(13^3\) and \(31^2\). This is a joint image count, not an integer height or positivity result.

```js
for(const [p,K] of [[13,3],[31,2]]){
 const pow=e=>p**e;
 for(let k=1;k<=K;k++)for(let d=0;d<=k;d++)for(let v=0;v<=k;v++){
  const m=pow(k), H=p**v,t=Math.ceil(d/2), s=Math.min(t,v),U=new Uint8Array(m);
  const mod=x=>(x%m+m)%m;
  for(let a=0;a<m;a++){
   let j=0,w=a;if(!w)j=k;else while(w%p===0){j++;w/=p;}
   const q=pow(Math.min(k,d+j)),c=mod(a*(19*a*a-8*H*a+H*H))%q;
   for(let b=c;b<m;b+=q)U[b]=1;
  }
  let predicted=0;
  for(let j=0;j<s&&3*j<k;j++)predicted+=(p-1)/3*pow(k-3*j-1);
  if(v>=t)predicted+=pow(Math.max(0,k-d-t));
  else predicted+=3*v>=k?1:(2*p+1)/3*pow(k-3*v-1);
  if(U.reduce((a,b)=>a+b,0)!==predicted)throw Error([p,k,d,v]);
 }
}
```
