# One compact integer fixture for both Kuratowski graphs

The [earlier common fixture](https://github.com/eliottcassidy2000/math/blob/8152e811f426b4f681c63c773b1ccbd147817429/research/weil-harborth-kuratowski-petersen-integral-crossings.md) pays all fifteen pairwise distances on six points. If we only pay the edges used by the two graphs, here is a much smaller common fixture. Both graphs retain their optimal single crossing with no bends. This is separate from the [planar drawing preprint](https://hexagonmath.org/pdf/2612.03660v1), whose theorem requires no crossings.

| Label | Coordinates |
|---|---:|
| A | (0,0) |
| B | (88,0) |
| C | (44,240) |
| D | (25,60) |
| E | (63,60) |
| F | (25,−60) |

Draw K5 on A,B,C,D,E in its 88×240 box. Its one crossing is BD with AE. All distances are integers, by the four right-triangle identities (25,60,65), (63,60,87), (44,240,244), (19,180,181), and the horizontal separations 88 and 38. No three points are collinear; the orientation test below certifies the order type.

Draw K3,3 with shores {A,B,D} and {C,E,F} in the same fixture, whose box is 88×300. The new edges AF,BF,DF have lengths 65,87,120; the one crossing is DF with AE. We make no claim that all distances involving F are integral or that the boxes are optimal.

The actual crossing points in these coordinates are (44,880/21) and (25,500/21), respectively. The original crossing edges are partitioned into lengths
```
K5:   (1276,551)/21 along each crossing edge
K3,3: (760,1760)/21 along DF and (725,1102)/21 along AE
```
So a single dilation by 21 pins the original vertices, the two crossing points, and all split segment lengths to integers, without changing the draw order or introducing bends. This is the least positive integer dilation of this fixture that also pays all split lengths. It illustrates why integral vertex and edge data do not give an *unscaled* integral crossing register.

## Replay

```js
const P=[[0,0],[88,0],[44,240],[25,60],[63,60],[25,-60]];
const o=(a,b,c)=>(P[b][0]-P[a][0])*(P[c][1]-P[a][1])-(P[b][1]-P[a][1])*(P[c][0]-P[a][0]);
const N=P.length;
for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++)if(!o(a,b,c))throw Error("collinear");
const E5=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)E5.push([a,b]);
const E33=[0,1,3].flatMap(a=>[2,4,5].map(b=>[a,b]));
const det=([a,b],[c,d])=>a*d-b*c;
const sub=([a,b],[c,d])=>[a-c,b-d];
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const fraction=(a,b)=>{const g=gcd(a,b)*Math.sign(b);return [a/g,b/g];};
function cert(E){
 const cross=[],lens=[];
 for(let i=0;i<E.length;i++){
  const [a,b]=E[i],u=sub(P[b],P[a]),l=Math.hypot(...u);
  if(!Number.isInteger(l))throw Error("unpaid");lens.push(l);
  for(let j=0;j<i;j++){
   const [c,d]=E[j];if(o(a,b,c)*o(a,b,d)>=0||o(c,d,a)*o(c,d,b)>=0)continue;
   const v=sub(P[d],P[c]),w=sub(P[c],P[a]),D=det(u,v),t=det(w,v),s=det(w,u);
   const L=Math.hypot(...v);
   cross.push({e:E[i],f:E[j],xy:P[a].map((x,k)=>fraction(x*D+u[k]*t,D)),
     parts:[fraction(l*t,D),fraction(l*(D-t),D),fraction(L*s,D),fraction(L*(D-s),D)]});
  }
 }
 if(cross.length!==1)throw Error("crossings");
 return {lens,cross};
}
console.log([cert(E5),cert(E33)]);
```
