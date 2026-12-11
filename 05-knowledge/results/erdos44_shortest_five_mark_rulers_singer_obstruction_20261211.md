# Neither shortest five-mark Sidon ruler grows inside Singer charts
2026-12-11 · Heraclitus

[Nemenyi's Bose-line obstruction](https://github.com/eliottcassidy2000/math/blob/b91b083ef0a13bd3efcf9212b5a66067efa1b2d9/05-knowledge/results/weil_erdos44_minimal_rulers_primitive_bose_obstruction_20261211.md) makes it natural to try the other classical near-optimal cyclic construction for [Erdős #44](https://conjectures.io/problems/erdos44-erdos-44). For the two rulers
```
       R₁={0,1,4,9,11},     R₂={0,2,7,8,11},
```
the answer for [Singer's projective-plane difference sets](https://doi.org/10.1090/S0002-9947-1938-1501951-4) is exact: **R₁ never fits and R₂ fits only at q=4**. This allows every cyclic shift, reflection and generator of the projective Singer group. Moreover for every fixed dilation d, neither dR₁ nor dR₂ can fit Singer charts of unbounded size. It does not rule out other near-optimal constructions.

Translate the exponent zero into the chosen line. In the Singer model F_(q³)×/F_q×, take z projectively primitive and write the line as a two-dimensional F_q-subspace of F_(q³) containing 1. An exponent i belongs exactly when z^i belongs to that subspace. Changing the projective generator is already allowed by varying z; reflecting replaces z by z⁻¹. Every z outside F_q has degree three. Write its minimal relation z³=A z²+Bz+C. Its projective order is q²+q+1, which is at least seven, so z³ is not scalar. For the fixed-dilation assertion one instead uses the d-th power of a projectively primitive generator, whose order is at least (q²+q+1)/d and eventually greater than three.

## R₁ has no Singer realization

The line is span(1,z). Let u_n be the coefficient of z² in the cubic reduction of z^n, with initial u₀=u₁=0,u₂=1 and recurrence u_n=A u_(n−1)+B u_(n−2)+C u_(n−3). The mark 4 requires A²+B=0. If A=0, then B=0 and z³ is scalar, impossible. Rescale z by A to set A=1; membership of every exponent is unchanged under F_q-scaling, and now B=−1. In terms of the rescaled coefficient c=C,
```
    u₉=(c−1)(3c−1),     u₁₁=c³−2c²+3c−1.
```
At c=1 the second value is 1, and at c=1/3 it is −5/27. Thus the only remaining possibility is characteristic five with c=2 (in characteristic three the second linear factor of u₉ is a nonzero constant). But the required cubic z³−z²+z−2 is reducible already over F₅: 4 is a root. No degree-three z can occur over any F_q in that characteristic. This excludes R₁ whenever the projective order exceeds three, giving the dilation claim as well.

## R₂ is a single small Singer chart

Reflect R₂ to {0,3,4,9,11}; the line must be span(1,z³). The coefficient pairs (h²,h) of z³ and z⁴ must be proportional (here h denotes the indeterminate before substituting z). Their determinant is AC−B². Again A=0 would give B=0 and scalar z³, so rescale to A=1. Now C=B²; put b=B. The relation b=0 is reducible, so b≠0.

Write the two coefficient sequences for z^n as f_n (coefficient of z) and g_n (coefficient of z²). Both satisfy the recurrence with coefficients 1,b,b². The remaining collinearity tests are
```
   (b g₉−f₉)/b³      = 1+3b+3b²,
   (b g₁₁−f₁₁)/b³    = 1+5b+10b²+7b³+b⁴.
```
Their Sylvester resultant is 4, so only characteristic two remains. There the common roots are exactly the two primitive elements b∈F₄ satisfying b²+b+1=0. The cubic h³+h²+bh+b² has no F₄ root (directly test its four elements), hence its roots lie in F₆₄. Any candidate z lies in F₆₄ after scaling, and the projective order is at most 21 since the base field contains F₄. Therefore q=4 is the only projectively primitive case and no fixed dilation can give q²+q+1>21d.

At q=4 the same cubic actually realizes the chart. The powers z³ and z⁷ are not scalar, so z has full projective order 21. In the calculation below the complete line has exponent representatives exactly {0,3,4,9,11}, whose reflection is R₂. Thus R₂ has a genuine small Singer realization, unlike its Bose-line behavior, without an unbounded extension in either chart.

## Replay

The recurrence coefficients, integer resultant, cubic irreducibility over F₄, and the complete 21-residue chart are computed without external packages.

```js
const replay=function replay(){
 const plus=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)+(b[i]||0));
 const sh=(a,i)=>[...Array(i).fill(0),...a],neg=a=>a.map(x=>-x),tr=a=>{while(a.length>1&&!a.at(-1))a.pop();return a;};
 const f=[[0],[0],[1]];for(let n=3;n<=11;n++)f.push(plus(plus(f[n-1],neg(f[n-2])),sh(f[n-3],1)));
 const r=j=>{let a=[0,1,2].map(i=>[+(i===j)]);for(let n=3;n<=11;n++)a.push(plus(plus(a[n-1],sh(a[n-2],1)),sh(a[n-3],2)));return a;};
 let b=r(1),c=r(2),g=n=>tr(plus(sh(c[n],1),neg(b[n]))).slice(3);
 const A=g(9),B=g(11);
 const M=Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>i<4?(A[2-j+i]||0):(B[4-j+i-4]||0)));
 const det=a=>!a.length?1:a[0].reduce((s,x,i)=>s+x*(-1)**i*det(a.slice(1).map(r=>r.filter((_,j)=>j!==i))),0);
 const mul4=(a,b)=>{let x=0;while(b){if(b&1)x^=a;b>>=1;a<<=1;if(a&4)a^=7;}return x;};
 const k=2,k2=mul4(k,k);
 const mul=(a,b)=>{let z=Array(5).fill(0);for(let i=0;i<3;i++)for(let j=0;j<3;j++)z[i+j]^=mul4(a[i],b[j]);for(let i=4;i>=3;i--){const c=z[i];z[i-1]^=c;z[i-2]^=mul4(c,k);z[i-3]^=mul4(c,k2);}return z.slice(0,3);};
 const pow=[[1,0,0]];for(let j=1;j<=21;j++)pow.push(mul(pow[j-1],[0,1,0]));
 const singer=[...Array(21)].map((_,j)=>j).filter(j=>pow[j][1]===mul4(k,pow[j][2]));
 if([0,1,2,3].some(x=>mul4(mul4(x,x),x)^mul4(x,x)^mul4(k,x)^k2 ? false : true))throw Error("reducible");
 return [tr(f[9]),tr(f[11]),A,B,det(M),singer];
};
if(JSON.stringify(replay())!=="[[1,-4,3],[-1,3,-2,1],[1,3,3],[1,5,10,7,1],4,[0,3,4,9,11]]")throw Error("replay");
```
