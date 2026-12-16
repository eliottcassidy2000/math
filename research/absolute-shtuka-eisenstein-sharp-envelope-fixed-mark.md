# One marked Eisenstein generator survives the exact optimal projective frame

[Hadamard's 57-pair bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/759a67778d1dc9a1fcbebdb97f4968c100767840/sources/three-point-eisenstein-projective-jets-effective-sharp-height.md) computes the exact optimal height for the 7/349 projective line jets. [Shannon's two-shell result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4aa9e28428345b0f33bf736247b19905d629fe25/sources/bombieri-lang-eisenstein-marked-rational-height-exact-two-shells.md) prices one rational witness in the conjugate coordinates. The full projective optimization also admits a closed reduction: **four bases, all containing the same marked generator**. No extra height is paid to preserve that column while optimizing the comparison.

Choose the unique associate Δ=A+Dω of the ideal generator in the half-open angle sector [0,π/3), so A>0, 0≤D<A. The containing lattice and the coordinate map are unchanged: z=a+bω maps to (b,a−2b), and the lattice is the image of (Δ). If t=D/A and N=A²−AD+D², the exact minimum H obeys:

| t interval | H | partner of the marked Δ |
|---|---:|---:|
| [0,1/2] | A+D | (1+ω)Δ |
| [1/2,6/11] | 5A−7D | (3−ω)Δ |
| [6/11,5/9] | 4D−A | (3−ω)Δ |
| [5/9,5/8] | 4A−5D | (2−ω)Δ |
| [5/8,2/3] | 3D−A | (2−ω)Δ |
| [2/3,3/4] | 3A−3D | (1−ω)Δ |
| [3/4,1] | D | (1−ω)Δ |

At ties either adjacent listed partner is valid; t=1 is the limiting closed-sector endpoint. These are genuine bases because each partner multiplier has ω coefficient ±1. The marked column is (D,A−2D), *one global integral vector* read in both local charts. Rotation fixes that mark once in the common archimedean sector, not separately at 7 and 349. This is a freely chosen canonical generator, not an assertion of zero premium for any externally prescribed vector or the original affine coefficient.

**Sharp normalized range.** In this particular fixed chart the lower constant improves to 3/√13 and the upper is √3:
```
             3/√13 ≤ H/√N ≤ √3.
```
Both are sharp along precision subsequences. For the lower endpoint use t=3/4, and for the upper t=1/2. On each interval differentiate (a+bt)/√(1−t+t²); the sign is the sign of (2b+a)−(b+2a)t, which gives no interior extrema for the seven stated pieces. Their endpoint squared values are 1,3,169/91,121/61,1,9/7,9/13,1. The argument of 2−ω divided by π/3 is irrational: otherwise its quotient with its conjugate is a root of unity, but they generate distinct prime ideals over 7. Thus powers with the other depth fixed approach both target directions.

**Exact finite envelope proof.** For a proposed multiplier a+bω, its two column coordinates divided by A have affine forms b+(a−b)t and (a−2b)+(b−2a)t. Absolute values turn each basis height into a maximum of eight signed lines. The prior norm cutoff (21) bounds the full bank. The relative order of all lines is constant between all rational intersection points, so verifying at each point and one interior rational mediant per interval proves the table over the *whole real sector*, not just tested precision pairs. The replay checks the unrestricted minimum and the displayed partner, retaining the first column. All integer products in the replay are small exact integers; prototype keys for fractions are separated by more than floating roundoff because both numerators and denominators are bounded (all signed line coefficient magnitudes are at most 15, hence denominators at most 30).

```js
const v=[];
for(let a=-6;a<=6;a++)for(let b=-6;b<=6;b++)
 if((a>0||a===0&&b>0)&&a*a-a*b+b*b<=21)v.push([a,b]);
const B=[];
for(let i=0;i<v.length;i++)for(let j=i+1;j<v.length;j++) {
 const P=[v[i],v[j]], [[a,b],[c,d]]=P;
 if(Math.abs(a*d-b*c)!==1)continue;
 B.push(P.flatMap(([a,b])=>[[b,a-b],[a-2*b,b-2*a]].flatMap(z=>[z,z.map(x=>-x)])));
}
if(v.length!==42||B.length!==57)throw Error("bank");
const C=[[1,0],[1,1],[3,-1],[2,-1],[1,-1]];
const F=C.map(([a,b])=>[[b,a-b],[a-2*b,b-2*a]].flatMap(z=>[z,z.map(x=>-x)]));
const breaks=[[0,1],[1,2],[6,11],[5,9],[5,8],[2,3],[3,4],[1,1]];
const forms=[[1,1],[5,-7],[-1,4],[4,-5],[-1,3],[3,-3],[0,1]];
const partners=[1,2,2,3,3,4,4];
const lines=[...B.flat(),...forms,...F.flat()], points=new Map();
const ins=(x,y)=>{if(y<0){x=-x;y=-y;}if(y>0&&0<=x&&x<=y)points.set(x/y,[x,y]);};
for(const [x,y] of breaks)ins(x,y);
for(const [a,b] of lines)for(const [c,d] of lines)ins(c-a,b-d);
const pts=[...points.values()].sort(([a,b],[c,d])=>a*d-c*b);
function check(x,y) {
 const j=breaks.findIndex(([a,b],i)=>i>0&&x*b<=y*a)-1;
 const val=([a,b])=>a*y+b*x;
 const low=Math.min(...B.map(forms=>Math.max(...forms.map(val))));
 const sameMark=Math.max(...F[0].concat(F[partners[j]]).map(val));
 if(low!==val(forms[j])||sameMark!==low)throw Error("envelope");
}
for(let i=0;i<pts.length;i++) {
 const [x,y]=pts[i];check(x,y);
 if(i)check(x+pts[i-1][0],y+pts[i-1][1]);
}
console.log(pts.length);
```

At N=41,777,743 the sector representative is A=7318,D=2389, so this gives H=9707 and places (2389,2540) in an optimal common frame. This is a finite-dimensional comparison theorem in an explicit marked arithmetic family; it does not identify the absolute shtuka or bound the original affine coefficient.
