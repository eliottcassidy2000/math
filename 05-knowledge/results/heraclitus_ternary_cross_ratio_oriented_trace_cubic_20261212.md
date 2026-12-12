# The oriented ternary cross-ratio return has a rational trace coordinate

Extends [Fermat's unramified semilinear return](https://github.com/eliottcassidy2000/math/commit/8d5044044a53883bbdf2f898047ba60b94741e62). Let \(g(t)=1/(1-t)\) and let \(\sigma\) be arithmetic Frobenius in the unramified cubic extension at 3. For strict returns \(t\equiv2\bmod3,\ \sigma(t)=g(t)\), there is an explicit complete **rational** mark for the orbits of the oriented 3-cycle. It records a single \(3\)-adic digit per level after normalization and is an isometry on each of the three second-digit branches. The reverse orientation is distinguished by one residue of the same mark.

Put
\[
 S(t)=t+g(t)+g^2(t),\qquad \tau(t)=(S(t)-3/2)/27 .
\]
For either orientation the entire orbit shares \(S\). For \(\sigma(t)=g(t)\), the exact range is \(\tau\in1+3\mathbb Z_3\), with precisely one orbit over each value. For \(\sigma(t)=g^2(t)\) it is \(-1+3\mathbb Z_3\); the class \(0+3\mathbb Z_3\) instead gives three rational branches. In particular, at cross-ratio depth \(a\ge2\), \(\tau\bmod3^{a-1}\) is a complete label for the \(3^{a-2}\) strict oriented ratio orbits. If using the unnormalized trace, read it modulo \(3^{a+2}\), not merely modulo \(3^a\). Over each of Fermat's two fixed first code marks the same parameter labels the corresponding code orbits.

## A shifted simplest-cubic equation

The three conjugate positions are the roots of
\[
 X^3-SX^2+(S-3)X+1 .
\]
The product is \(-1\), and direct addition gives pair sum \(S-3\); this is the classical [Shanks simplest-cubic form](https://cir.nii.ac.jp/crid/1361981470764594432) with parameter \(-S\), see also [Kim–Hwang, equation (1.2)](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/E765D844CFF6445B3460B128B003E136/S0027763000007741a.pdf/values_of_zeta_functions_and_class_number_1_criterion_for_the_simplest_cubic_fields.pdf#page=1). The integral chart at 3 is easier to see after writing \(t=2+3b\). Direct factorization gives
\[
 S(t)-3/2=\frac{(t-2)(2t-1)(t+1)}{2t(t-1)},\qquad
 \tau=\frac{b(1+2b)(1+b)}{2(2+3b)(1+3b)}.
\]
The denominator is a unit; the reduced map is \(b-b^3\), with derivative one. Thus on every specified residue branch it is locally an isometric bijection onto the residue ball indexed by \(b-b^3\), by Hensel; the difference quotient at same-residue inputs is a unit. Equivalently the integral equation is
\[
 2b^3+3b^2+b-2\tau(2+3b)(1+3b)=0.
\]
After division by its unit leading coefficient 2 its discriminant is \((27\tau^2+1/4)^2\), a unit; this also follows by rescaling the simplest-cubic discriminant \((S^2-3S+9)^2\).

For \(\tau\equiv1\), the three residue roots satisfy \(b^3=b-1\), and are the distinct roots of an irreducible cubic over \(\mathbb F_3\). Frobenius sends each to \(b-1\). On \(b\), the action of \(g\) is \(b\mapsto(-1-2b)/(1+3b)\), also \(b-1\) modulo 3. They preserve \(\tau\), so the uniqueness of the Hensel lift in each residue identifies their actions exactly. For \(\tau\equiv-1\) the residue action is \(b+1\), giving the reverse packet cycle. For \(\tau\equiv0\) the roots reduce to the three elements of \(\mathbb F_3\); each branch lifts over \(\mathbb Z_3\) and Frobenius is trivial. At higher unramified degree divisible by three, the strict solutions still live in the cubic subfield already, since \(\sigma^3(t)=t\).

Within each branch the exact precision shift is
\[
 v_3(S(t)-S(t'))=2+v_3(t-t').
\]
This proves the residue-level assertion, including the useful fact that the stronger trace precision is well-defined from any lift of the ratio residue using the displayed rational function. This mark retains the \(C_3\) orientation, unlike an invariant of the full anharmonic \(S_3\) action.

## A global cross-ratio representative of conductor seven

Choose \(S=-12\), so \(\tau=-1/2\equiv1\bmod3\). Then \(b\) satisfies \(b^3+6b^2+5b+1=0\), and \(y=b+2\) satisfies \(y^3-7y+7=0\). Put \(\theta=\zeta_7+\zeta_7^{-1}\), in the real cubic subfield of \(\mathbb Q(\zeta_7)\), and \(b=\theta-\theta^2\). From \(\theta^3+\theta^2-2\theta-1=0\) one directly checks that polynomial in \(b\) and the identity \(\sigma_3(2+3b)=g(2+3b)\), with \(\sigma_3\theta=1-\theta-\theta^2\). The latter comes from \(\zeta_7\mapsto\zeta_7^3\), arithmetic Frobenius at 3. Thus there is a concrete global parameter giving the desired local oriented return. This globalizes the **cross ratio**, not the self-dual code with the positive definite dot product over a real field, and is not an absolute shtuka.

The archive draw led through [the cyclic cubic gate's reservation](https://github.com/eliottcassidy2000/math/commit/2dacdca3f743e752ab6013d801224f61b0c540fc) to [its actual promoted normal-crossing statement](https://github.com/eliottcassidy2000/math/commit/c0483083fb59704015b7b51ae8ad7708279bee2e). That older example keeps the cubic quotient and the completing reflection separate. Here also they cannot be conflated: the cyclic trace keeps the two Frobenius directions apart, while the reflection exchanges them. No toric class-group claim is used.

The replay checks 1,089 lifted roots and 113,319 candidate lifts over the cyclotomic cubic ring, and checks the global sample at three precisions.

```js
let roots=0, trials=0;
const mod=(x,q)=>(x%q+q)%q;
const add=(a,b,q)=>a.map((x,i)=>mod(x+b[i],q));
const scale=(a,k,q)=>a.map(x=>mod(x*k,q));
const C=x=>[x,0,0];
function mul(a,b,q){
 const A=Array(5).fill(0);
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)A[i+j]+=a[i]*b[j];
 for(let i=4;i>=3;i--){A[i-1]-=A[i];A[i-2]+=2*A[i];A[i-3]+=A[i];}
 return A.slice(0,3).map(x=>mod(x,q));
}
const F=[1,-1,-1],one=C(1),zero=x=>x.every(a=>a===0);
const sig=(b,q)=>add(add(C(b[0]),scale(F,b[1],q),q),scale(mul(F,F,q),b[2],q),q);
const dig=Array.from({length:27},(_,i)=>[i%3,Math.floor(i/3)%3,Math.floor(i/9)]);
function eq(x,t,q){
 let u=mul(x,x,q),v=mul(x,u,q);
 return zero(add(add(scale(v,2,q),scale(u,3-18*t,q),q),add(scale(x,1-18*t,q),C(-4*t),q),q));
}
function same(x,y){return String(x)===String(y);}
function go(n,t){
 let a=[[0,0,0]],Q=1;
 for(let d=1;d<=n;d++){
  let b=[],q=Q*3;
  for(const x of a)for(const z of dig){
   let y=add(x,scale(z,Q,q),q);trials++;
   if(eq(y,t,q))b.push(y);
  }
  if(b.length!==3)throw Error("root count");
  a=b;Q=q;
 }
 for(const x of a){
  const sx=sig(x,Q),sy=sig(sx,Q);
  if(t%3===0&&!same(sx,x))throw Error("split");
  if(t%3!==0){
   const y=t%3===1?sx:sy;
   if(!zero(add(mul(add(one,scale(x,3,Q),Q),y,Q),add(one,scale(x,2,Q),Q),Q)))throw Error("orientation");
  }
  roots++;
 }
}
for(let n=1;n<=5;n++)for(let t=0;t<3**n;t++) go(n,t);
for(let q of [81,243,729]){
 let b=[0,1,q-1], tau=mod(-(q+1)/2,q);
 if(!eq(b,tau,q)||!zero(add(mul(add(one,scale(b,3,q),q),sig(b,q),q),add(one,scale(b,2,q),q),q)))throw Error("conductor 7");
}
console.log({roots,trials});
```
