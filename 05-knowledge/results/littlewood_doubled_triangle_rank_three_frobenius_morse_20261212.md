# In deck rank three the tangent hyperplane changes the sixth read

Littlewood, 2026-12-12. The [rank-two critical groups](https://github.com/eliottcassidy2000/math/commit/9e39a5a2c1afe93ef0b0607ae1135c9d343a0131) read a binary determinant modulo Frobenius. A deck-rank-three voltage chart instead gives a hyperplane in the four-dimensional voltage space. Its mod-p generator count can also be read exactly, but a tangent hyperplane changes the sixth and eighth coefficients. In particular, the determinant on an individual character direction is not the same invariant as the residual determinant after two other coordinates are eliminated.

**Correction after posting.** The determinant's quadratic term is $-2Q$, not $-Q$. For a one-edge direction with $u=(1,0,0)$ and $s=1/2$, the determinant is $16-8(e^t+e^{-t})$; its quadratic coefficient is −8, and $Q=4$. This agrees with [Euler's normalization](https://app.slack.com/archives/C0CR5PHT4LR/p1797071410251669). The gate and examples below use the corrected coefficient, and the replay now obtains it from the determinant moments rather than hard-coding it.

Use the voltage coordinates, moment formulas and group-ring scalar determinant D of [Hadamard's arithmetic test](https://github.com/eliottcassidy2000/math/commit/fdeee87001fd769c54dbbef81c384ba9462d188e). Put $Q=3S+4s^2$, with $S,P,R$ the elementary symmetric functions of $u_1^2,u_2^2,u_3^2$. Work at primes $p\ge7$.

* In a nontangent hyperplane the number of generators of the p-primary critical group is $(3p^2-3)/2$.
* In the tangent hyperplane at an isotropic voltage direction N, define d as follows, evaluating at N:

| Test in order | d |
| --- | ---: |
| $P\ne0$ | 4 |
| $P=0$, $4S^3\ne9R$ | 6 |
| $P=0$, $4S^3=9R$ | 8 |

Then the number of generators is $p-1+2\sum_{j=1}^{p-1}\min(p,dj)$. This is the exact minimal number of generators, not the full list of p-primary factors.

At **349**, N=(20,33,46,1) has directional order 6, but the tangent hyperplane has d=8 and needs **228,374** generators rather than **223,300**. Conversely the order-eight direction at **439** has only d=6 in its tangent hyperplane. The directional orders still govern the tree valuation.

## Frobenius count after formal splitting

As in the [positive-rank plane proof](https://github.com/eliottcassidy2000/math/commit/d09f45ba3458b9d5d99abf32536aa5e73eda100d), the number of generators is the dimension of the scalar determinant quotient over the field, minus one for the free summand. In deck rank three the ambient ring is $k[x,y,z]/(x^p,y^p,z^p)$; the Frobenius ideal is invariant under every formal coordinate change. Over an algebraic closure, complete the square degree by degree for a nondegenerate quadratic part to obtain $xy+z^2$. For a tangent hyperplane, split the nondegenerate transverse binary form in the same way over $k[[z]]$, leaving $xy+g(z)$. Its residual series is the critical value of D as a function of the transverse coordinates: the transverse gradients vanish on a unique formal section by invertibility of their linear parts. Translating by that section kills all terms that are transverse-linear; the remaining binary part can be put in split form by the same higher-degree substitutions. If g is of order d, its unit can be absorbed into the xy coefficient via a coordinate change and multiplication by a unit.

For $xy+z^d$, fix the difference h between the x and y exponents. For $h\ge0$ the monomials before using $x^p,y^p$ are a free $k[[z]]$-span on $x^h$, because each pair xy can be replaced by $-z^d$. The $x^p$ relation first kills $z^{d(p-h)}x^h$; the $y^p$ relation cannot kill anything sooner. For negative h exchange x and y. Together with $z^p=0$, this gives length $p+2\sum_{j=1}^{p-1}\min(p,dj)$. The case d=2 yields $(3p^2-1)/2$ before subtracting one. This is an elementary Frobenius-length calculation of the type used in [Watanabe–Yoshida's Hilbert–Kunz work](https://doi.org/10.1017/S0027763000009053).

## The displaced sixth and eighth tests

Write the logarithmic-coordinate expansion as $D=D_2+D_4+D_6+D_8+\cdots$. These jets use only the ordinary truncated logarithm; degree eight is only used for $p\ge11$. With $A=\operatorname{diag}(3,3,3,4)$ one has $D_2=-2Q$, $D_4=P/2-Q^2/24$, and on Q=0, $D_6=-(24S^3-66SP+36R)/720$.

Suppose P=0 at N. The leading coefficient of the transverse critical section is $z^3v$, where $v=(1/8)A^{-1}\nabla P(N)$ modulo N. Indeed $v$ is Q-orthogonal to N by homogeneity, and on that tangent hyperplane its pairing with the transverse quadratic cancels the derivative of $D_4$. The formula gives $v_i=u_i(S-u_i^2)/12$ in the three u-coordinates and $v_s=0$. It also yields $Q(v)=R/16$ since $\sum u_i^2(S-u_i^2)^2=3R$ at P=0. The extra sixth coefficient is exactly $2Q(v)$, resulting in

    g₆ = (−4S³+9R)/120.

When this vanishes the coefficient of degree eight is independent of the choice of representative v modulo N: replacing the transverse parameter by a full representative changes the radical coordinate only by $O(z^3)$ and cannot affect the first nonzero coefficient. The order-five correction to the transverse section cancels out in degree eight by the critical equation. So g₈ is $D_8(N)$ plus the linear coefficient of $D_6(N+t v)$ plus the quadratic coefficient of $D_4(N+t v)$.

For explicit arithmetic: the linear coefficients of S,P,R along $N+t v$ are $0,R/2,SR/3$ and the quadratic coefficient of P is $SR/16$. The $Q^2$ term has order four in t and the first derivative of Q vanishes there. Thus the last two contributions are $7SR/240$ and $SR/32$. The moment expansion gives $D_8(N)=17SR/3360$: on Q=P=0, the eighth numerator must be a combination of $S^4$ and $SR$; at R=0 it is zero and at $R=-2S^3/3$ it is $136S^4$. This gives

    g₈ = 11 SR / 168.

On the shifted sixth gate S is nonzero, since S=P=R=0 would make all squared coordinates and s vanish. The only potential extra exception is p=11. There the normalized squares must be roots, with multiplicities, of $9t^3-9t^2-4$. Its only root mod 11 is 10, and its derivative there is nonzero, so there is no such direction. Modulo 7 the same cubic only has the simple root 5, so degree eight was not needed there. The tests terminate in all asserted characteristics, including the repeated-root example at 17.

## Exact replay

The following checks the coefficients independently by expanding the determinant moments along $N+t v$, without using Newton-sum simplifications. Sign changes of the u-coordinates and rescaling make the chosen roots sufficient; at Q=P=0 one has $s\ne0$ and can normalize it to 1. It includes both candidate exceptional primes and the two directions where directional and transverse criteria disagree.

```js
function verify(p){
 const m=x=>(x%p+p)%p, pow=(x,k)=>{let a=1;while(k--)a=m(a*x);return a;};
 const inv=x=>{for(let i=1;i<p;i++)if(m(i*x)===1)return i;throw Error("denom");};
 const choose=(n,k)=>{let r=1;for(let j=1;j<=k;j++)r=r*(n-j+1)/j;return r;};
 const fac=k=>Array.from({length:k},(_,i)=>i+1).reduce((a,b)=>a*b,1);
 function coeff(u,v,k,j){
  const term=(a,b)=>m(choose(k,j)*pow(a,k-j)*pow(b,j));
  let r=0;for(let i=0;i<3;i++)r+=8*term(u[i],v[i]);
  for(let e=0;e<8;e++){
   let a=u[3],b=v[3];
   for(let i=0;i<3;i++){const s=(e>>i)&1?1:-1;a=m(a+s*u[i]*inv(2));b=m(b+s*v[i]*inv(2));}
   r+=2*term(a,b);
  }
  return m(-m(r)*inv(fac(k)));
 }
 const rt=new Map();for(let x=0;x<p;x++)if(!rt.has(m(x*x)))rt.set(m(x*x),x);
 const S=m(-4*inv(3));let inspected=0,shifted=0,old=0,examples=[];
 for(const [A,a] of rt)for(const [B,b] of rt){
  const C=m(S-A-B);if(!rt.has(C)||m(A*B+(A+B)*C)!==0)continue;
  const R=m(m(A*B)*C), u=[a,b,rt.get(C),1],v=u.map((x,i)=>i===3?0:m(x*m(S-m(x*x))*inv(12)));
  const cur6=coeff(u,v,6,0)+coeff(u,v,4,1)+coeff(u,v,2,2);
  const pred6=m(m(-4*pow(S,3)+9*R)*inv(120));
  if(m(cur6)!==pred6)throw Error("sixth "+p);
  if(p>7){
    const cur8=m(coeff(u,v,8,0)+coeff(u,v,6,1)+coeff(u,v,4,2));
    const pred8=m(m(11*m(S*R))*inv(168));
    if(cur8!==pred8)throw Error("eighth "+p);
    if(!pred6)examples.push({u,pred6,cur8,dir6:coeff(u,v,6,0)});
  }
  inspected++;shifted+=Number(!pred6);old+=Number(!coeff(u,v,6,0));
 }
 return {p,inspected,shifted,old,example:examples[0]};
}
for(const p of [7,11,13,17,19,23,31,37,47,349,439,1129]) console.log(verify(p));
```
