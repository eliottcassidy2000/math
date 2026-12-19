# Two angular hits suffice for four distinct Pollock terms

The [three-transfer 7·13·127 bank](https://github.com/eliottcassidy2000/math/blob/b6b2ef186909b744cc3e355f01102dda1488464b/research/hardy-pollock-four-transfer-cover-beyond-27.md) reaches the 27¼ endpoint for strict positivity, not by itself for distinctness. The [previous explicit distinctness bank](https://github.com/eliottcassidy2000/math/blob/f4ce7c53359f4e75f095d25a8b69bf2971de554f/research/pollock-explicit-mixed-split-banks-above-27.md) required the norm to be divisible by 7⁷·13⁴. Requiring **7⁶·13³** is sufficient instead, at the same radius, with no lower bound on the center other than those implied by the norm.

The key is that only **one**, not two, of the admissible directions in our band can collide for any fixed Q. In the positive quadrant inside x<a and y<3a, collisions occur on y=2a−x or y=2a+x, since y>x throughout the band and x,y are nonzero. On the first line,
`Q=4x²−12ax+12a²` decreases strictly for 0<x<a and is below 12a². On the second,
`Q=4x²+12ax+12a²` increases strictly and is above 12a². Thus the two collisions cannot occur at the same shell, and each line contributes at most one.

Use the same angular band as before, with tangent endpoints 67√3/1200 and √3/9. The two-step cyclic gaps of the (6,3) bank are all less than its width, whose tangent is 199√3/3667. So there are two choices in the band for every input direction, at least one without collision. For a≥7250 the same upper bounds `x²/a²<109/112` and `y²/a²<156960000/17441604` give x<a−1 and y<3a−1: all shifted indices are at least 2.

For smaller a, the divisibility and the same-parity condition imply that Q is a multiple of 4M, with M=7⁶·13³. The only possible nonzero multiple below the radius for a<7250 is Q=4M=1033899412, with a≥6160. In that entire range (x,y)=(3185,18473) is admissible and has y−x>2a, so neither collision occurs.

This concerns represented norms in one fixed split-center chart. It does not prove that arbitrary tetrahedral or octahedral targets have such a center.

```js
function verify(m,n,jump) {
  const mul=([a,b],[c,d])=>[a*c-3n*b*d,a*d+b*c];
  const rot=([a,b])=>[a-3n*b,a+b];
  let P=[];
  for(let i=0,A=[1n,0n];i<=m;i++,A=mul(A,[13n,3n]))
    for(let j=0,B=A;j<=n;j++,B=mul(B,[23n,7n])) {
      let [a,b]=B;
      while(!(a>0n && b>=0n && b<a)) [a,b]=rot([a,b]);
      P.push([a,b]);
    }
  P.sort(([a,b],[c,d])=>b*c<a*d?-1:b*c>a*d?1:0);
  const N=P.length;
  P.push(...P.slice(0,jump).map(rot));
  for(let i=0;i<N;i++) {
    const [a,b]=P[i], [c,d]=P[i+jump];
    const cross=a*d-b*c, dot=a*c+3n*b*d;
    if(!(cross>0n && dot>0n && 3667n*cross<199n*dot))
      throw Error([m,n,jump,i]);
  }
}
verify(6,3,2);
const M=7n**6n*13n**3n,Q=4n*M;
if(!(156960000n*7250n**2n<17441604n*21749n**2n))throw Error("margin");
if(!(109n*6159n**2n<4n*Q && 109n*7249n**2n<8n*Q))throw Error("small shell");
if(!(3185n**2n+3n*18473n**2n===Q && 3n*6160n-18473n>=2n &&
  6160n-3185n>=2n && 18473n-3185n>2n*7249n))throw Error("small witness");
```
