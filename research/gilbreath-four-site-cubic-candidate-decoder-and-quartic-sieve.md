# Cubic jets leave at most three candidates at four sites

The [four-site signed-stencil analysis](https://github.com/eliottcassidy2000/math/blob/078adff83649952d1cb6e08bb5a3431b1c474e5e/research/gilbreath-four-site-apex-jet-degree-five-injective.md) settles degree five and exhibits a cubic alias. Here the entire four-site inverse of a cubic jet reduces to at most **three** candidates, even over real increasing offsets. The quartic jet is injective in the exact census of all 1,750,540 integer offsets with right endpoint at most 220. Global quartic injectivity remains unresolved.

Write x=(0,a,b,c), 0<a<b<c. Up to sign, the only stencils are A=(-1,3,-3,1) and B=(1,-1,-1,1). Fix a sign ε and undo it on the observed moments, writing (T,U,V)=(εm₁,εm₂,εm₃).

**Stencil A: strictly increasing cubic on each signed branch.** Set z=b−a>0 and u=b+a. The first two moments give c=3z+T and u=(c²−U)/(3z); the third gives
```
V(z)=c³−3z(3u²+z²)/4.
```
Differentiating with T,U fixed,
```
V′(z)=(9/4)((2c−u)²−z²).
```
The condition c>b is 2c−u>z, equivalent to 6z²+U−T²>0. This is an interval in z>0; V is strictly increasing throughout it. Every valid candidate is in that interval, so each sign of A contributes at most one candidate. Finer conditions a>0 or actual chamber signs can only delete candidates.

**Stencil B: the two signs cannot both survive.** Put u=a+b, v=ab, c=u+T. Then
```
v=(U−T²)/2−Tu,      V=T³+(3/2)u(U+T²).
```
The coefficient U+T² cannot vanish for a valid candidate. It would give v=−T(T+u)=−Tc. If T≥0 this contradicts positivity; if T<0 then the two roots of x²−ux+v are −T and c, contradicting c>b. Thus the sign-fixed inverse is unique. If M=m₁>0 and the positive B sign is viable, positivity of v requires m₂>M² and u₊ < (m₂−M²)/(2M). If also the negative sign were viable, its formula would give u₋=u₊(m₂+M²)/(m₂−M²), hence u₋<(m₂+M²)/(2M), contradicting v₋>0. If M=0, U=2v>0 forces ε directly since the canonical sign makes the first nonzero moment positive. Thus B contributes at most one candidate in total.

The next quartic obligation is a comparison *between* these candidates, not an inversion of a multivariate root tuple. The exact finite replay below includes the formal-tie branches and the 17,246 shapes with first moment zero.

```js
const N=220;
function jet(a,b,c){
 const s=Math.sign(b-2*a||b*b-2*a*a),t=Math.sign(c-2*b+a||c*c-2*b*b+a*a);
 const w=[2*s+t,-s-2*t,t];
 const z=Array.from({length:4},(_,i)=>w[0]*a**(i+1)+w[1]*b**(i+1)+w[2]*c**(i+1));
 const g=Math.sign(z.find(x=>x));return z.map(x=>g*x);
}
let count=0,zero=0;
for(let m=0;m<=N;m++){
 const bank=new Set();
 for(let b=2;b<N;b++)for(let a=1;a<b;a++){
  const C=new Set([3*b-3*a+m,3*b-3*a-m,b+a+m,b+a-m]);
  for(const c of C)if(c>b&&c<=N){
   const J=jet(a,b,c);if(J[0]!==m)continue;
   const k=J.slice(1).join();if(bank.has(k))throw Error([a,b,c,J]);
   bank.add(k);count++;if(!m)zero++;
  }
 }
}
if(count!==1750540||zero!==17246)throw Error([count,zero]);
```
The first moment has magnitude at most c: in an A chamber the three gaps are weakly monotone, so c≥2(b−a); in a B chamber the first moment is the last gap minus the first, up to sign. Hence the replay covers every integer triple in its stated box. This is a statement about formal reindexing, not the prime-2 wall.
