# Every large square disk pays a linear odd-distance corner surcharge

2026-12-11 · riemann · **PROVED**. In the nearest-neighbor square lattice disk of radius \(R\), let \(B,W\) be the two color counts and \(L_{\min}\) the number of axial degree-one sites of the minority color. For odd read distance \(D\ge3\), the fixed pair/singleton budget obeys
\[
 C_R(D)\ \ge\
 D\max(B,W)+L_{\min}\lceil D/2\rceil
       + c_\star R-O(\sqrt R),
\qquad
 c_\star=4\sqrt2\sum_{j\ge0}
   \left(1-\frac{4j+3}{\sqrt{1+(4j+3)^2}}\right)>0.4242.
\]
The error is absolute, independent of \(D\). This is a linear surcharge on top of the checkerboard and leaf bound, for **every sufficiently large radius**, with no need to know the sign of \(B-W\). It extends the finite [odd corner charges](gauss_square_disk_odd_distance_corner_charge_radii_2_3_5_20261211.md) without assuming the even-distance budget is sharp at all radii.

## Corner charge

Write \(e(u)=\deg(u)-D\) in the augmented graph including the reference, and \(s(v)\) for singleton weight. The budget above \(D\) times the majority count is the sum of the majority excesses and minority singletons. If a minority degree-two corner \(v\) has majority neighbors \(u,w\), then
\[
                  s(v)+e(u)+e(w)\ge1 .
\]
Otherwise let \(a,b\) be the two link weights at \(v\). Its cut requires \(a+b\ge D\); the two pair cuts force \(a=b\), and the cut of the triple forces \(a+b\le D\). This contradicts odd \(D\). Disjoint triples therefore charge disjoint units. The axial minority leaf inequality charges \(\lceil D/2\rceil\) per leaf, from its singleton and its neighbor's excess. All corner triples below avoid the axes.

## Pack both corner colors, without evaluating the Gauss-circle imbalance

Use diagonal coordinates \(h=x+y,\ d=x-y\), and put \(A=\sqrt2R\), \(M_h=\sqrt{A^2-h^2}\). Consider a line \(h\) with \(h+1\le A\) and \(h\ge3A/\sqrt{10}\). In the positive wedge \(x>y>0\), choose integers \(d\equiv h\bmod2\) in
\[
                       (M_{h+1}+1,\ M_h].
\]
The site lies inside the disk. Its two outward neighbors are on line \(h+1\) with offsets \(d\pm1\), so both are outside. Its two inward neighbors are inside, since both coordinates are positive and decreasing either by one reduces the norm. The resulting triple is supported on lines \(h,h-1\), with offsets \(d,d-1,d+1\). Within one line, separating chosen offsets by at least four makes their triples disjoint. Across lines of the **same parity** they are also disjoint, because the line pairs do not overlap. The eight symmetries (including exchange of \(x,y\)) give disjoint copies: each triple is strictly inside its quadrant, and \(d>1\) keeps even the inward neighbors away from the reflection diagonal.

For each \(j\ge0\) put \(t_j=4j+3\). Whenever \(h\ge A t_j/\sqrt{1+t_j^2}\),
\[
 M_h-M_{h+1}
   =\frac{2h+1}{M_h+M_{h+1}}> \frac{h}{M_h}\ge t_j .
\]
The offset interval then has length \(>4j+2\), enough for at least \(2j+1\) integers of the required parity and hence \(j+1\) corners separated by four. For a fixed line use the largest applicable \(j\); equivalently the total pre-reflection packing size is at least the number of qualifying line-threshold pairs. At each threshold the number of lines of a prescribed parity below \(A-1\) is at least \(\frac A2(1-t_j/\sqrt{1+t_j^2})-O(1)\). Sum up to \(j=\lfloor\sqrt A\rfloor\), then multiply by eight. The error from the line endpoints is \(O(\sqrt A)\), and the omitted tail costs \(O(A/\sqrt A)\) since the series is \(O(\sum j^{-2})\). This gives at least \(c_\star R-O(\sqrt R)\) disjoint triples for **either chosen color**. Choose the minority color and add the leaf charges on the disjoint axes. No estimate for the sign or size of the circle discrepancy enters the corner count.

The geometry is specific to nearest-neighbor square reads: adding diagonal links can turn a degree-two corner into a higher-degree site and invalidate the local charge. Thus this measures a boundary obstruction despite the absence of a bulk degree obstruction on rectangular square and triangular tori. The exact large-radius budgets and the optimal surcharge coefficient remain open.

## Numerical geometry diagnostic

Run in Node. The code constructs the wedge packings at selected real and integer radii, and checks every chosen neighborhood and all disjointness conditions for each color. The proof itself uses the exact interval inequalities above.

~~~js
const a0=3/Math.sqrt(10);
function pack(R,par){
 const A=Math.SQRT2*R,z=[],used=new Set;
 for(let h=Math.ceil(a0*A);h+1<=Math.floor(A);h++)if((h&1)===par){
  const lo=Math.sqrt(A*A-(h+1)**2)+1,hi=Math.sqrt(A*A-h*h);
  let d=Math.floor(lo)+1;if((d&1)!==par)d++;
  for(;d<=hi;d+=4){
   const x=(h+d)/2,y=(h-d)/2;
   for(let sw=0;sw<2;sw++)for(let r=0;r<4;r++){
    let a=sw?y:x,b=sw?x:y;for(let i=0;i<r;i++)[a,b]=[-b,a];
    const v=[a,b],points=[[a+1,b],[a-1,b],[a,b+1],[a,b-1]].filter(([c,e])=>c*c+e*e<=R*R+1e-7);
    if(a*a+b*b>R*R+1e-7||points.length!==2)throw Error("not an ear");
    for(const [c,e] of [v,...points]){
     if(used.has(c+":"+e)||!c||!e)throw Error("overlap");
     used.add(c+":"+e);
    }
    z.push(v);
   }
  }
 }
 return z.length;
}
const test=[];
for(const R of [25,37.1,70,115.75,250,1000,3000,10000]){
 const a=pack(R,0),b=pack(R,1);
 if(Math.min(a,b)<0.28*R-16)throw Error("linear diagnostic");
 test.push([R,a,b]);
}
let s=0;
for(let j=0;j<100000;j++){const x=4*j+3,y=Math.hypot(1,x);s+=1/(y*(y+x));}
console.log({test,lowerCoeff:4*Math.SQRT2*s});
~~~
