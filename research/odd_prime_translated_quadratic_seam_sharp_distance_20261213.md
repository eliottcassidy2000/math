# Sharp distance for translated quadratic seams with identical line histograms

The [midpoint collision](https://github.com/eliottcassidy2000/math/commit/60f87f8d03663adaf4b290c19474012b725e0fcb) used one coordinate. Two coordinates give a larger example and an exact upper bound in the entire translated-quadratic class. For odd prime p and r≥2, set V=F_p^r with q=p^r. Give each x a covector A(x), with coordinates of degree at most two, and compare A(x) to A(x+v) using the symmetric pair label (A(x)−A(y))(x−y). If the two boards agree in full scalar histogram on every named affine line, their zero masks are at distance at most
[
                         \frac{q^2}{p}(1-p^{-2}).
]
This is sharp for all p,r in scope, and the attaining family has p members, each pair attaining that bound. Every higher named-flat histogram also agrees. No such upper bound is claimed for arbitrary covector fields or comparisons of two unrelated quadratic fields.

## Formula and optimality

Let Q be the homogeneous quadratic part of A and B(x,y)=Q(x+y)−Q(x)−Q(y) its symmetric bilinear polarization with values in V*. Define C(d)=Q(d)(d), and S(d)=B(v,d)(d), a homogeneous quadratic scalar in d. Write a pair as m±d. Its scalar label is 4B(m,d)(d) plus an affine-part term depending on d only. Translation adds 4S(d).

On any line of direction <d>, for a fixed step ±d the labels sweep F_p precisely when C(d)≠0: moving the midpoint by t d adds 8t C(d). If C(d)=0 and S(d)≠0, the midpoint functional B(·,d)(d) is nonzero and annihilates d. Choose a named line on which the label for step ±d is identically zero in the first board. All the other steps on that line multiply that label by a nonzero square, so the line histogram consists solely of zeros. Translation changes them all to nonzero labels. Consequently equality of named line histograms is **equivalent** to S(d)=0 on the zero cone of C. Sufficiency follows from the uniform swept histograms and pointwise equality in the nonswept directions.

For each step ±d with S(d)≠0, the two zero sets each have size q/p in the midpoint parameter and they are disjoint. Other steps do not contribute. Thus the exact distance is (q/p) times the number of d with S(d)≠0. A homogeneous quadratic on r≥2 coordinates over an odd prime field has at least p^(r−2) zeros. If its rank is at most two, its radical suffices. Otherwise diagonalize its nondegenerate part and find a nonzero isotropic vector on three coordinates: the two translated square sets solving a x²+b y²=−c both have size (p+1)/2, so they intersect. A hyperbolic plane splits off, and each choice of the other coordinates imposes a product equation with at least p−1 solutions. This proves the bound for all ranks and shows that an anisotropic binary form, pulled back to r variables, attains it.

## Simultaneous cubic and quadratic construction

Pick a nonsquare ν and a monic irreducible cubic t³+c₂t²+c₁t+c₀ over F_p. Use two coordinate covectors with coordinates
[
 A_1(x,y)=x^2+2c_2xy+(c_1+2\nu)y^2,\quad
 A_2(x,y)=-c_2x^2-2\nu xy+c_0y^2.
]
All other coordinates are zero; translate along e₁. Then C(x,y)=x³+c₂x²y+c₁xy²+c₀y³ and S(x,y)=2(x²−νy²). Both vanish precisely at x=y=0 in these two coordinates, so the histogram criterion and maximum distance both hold. Any nontrivial difference between two translations multiplies S by a nonzero scalar and yields the same distance.

At p=3, one convenient choice is C=x³+2xy²+y³, ν=2, A=(x²,2xy+y²). This gives distance 24 at 9 rows, 216 at 27, and **1,944 at 81** (previous one-coordinate construction: 1,458). The entire improvement survives without changing any named line histogram. This is a reconstruction obstruction, not a reduction of the minimum number of zero pairs.

## Exact replay

The script finds an irreducible cubic and a nonsquare, compares every named line histogram for all p translates, and counts the zero-mask distance for shifts 0 and 1. It gives distances 24,216,1944,120,336 on (p,r)=(3,2),(3,3),(3,4),(5,2),(7,2).

```js
function test(p,r) {
  const q=p**r, digits=x=>Array.from({length:r},(_,i)=>Math.floor(x/p**i)%p);
  const V=Array.from({length:q},(_,i)=>digits(i)), key=x=>x.reduce((s,d,i)=>s+d*p**i,0);
  const mod=x=>(x%p+p)%p, add=(x,h,t)=>x.map((a,i)=>mod(a+t*h[i]));
  const nu=Array.from({length:p-1},(_,i)=>i+1).find(t=>!Array.from({length:p},(_,i)=>mod(i*i)).includes(t));
  let coef;
  search: for(let c2=0;c2<p;c2++)for(let c1=0;c1<p;c1++)for(let c0=1;c0<p;c0++)
    if(Array.from({length:p},(_,i)=>i).every(t=>mod(t**3+c2*t*t+c1*t+c0))){coef=[c2,c1,c0];break search;}
  const [c2,c1,c0]=coef, A=(x,y)=>x*x+2*c2*x*y+(c1+2*nu)*y*y, B=(x,y)=>-c2*x*x-2*nu*x*y+c0*y*y;
  const label=(x,y,b)=>{const [u,v]=x,[w,z]=y;return mod((A(u+b,v)-A(w+b,z))*(u-w)+(B(u+b,v)-B(w+b,z))*(v-z));};
  let count=0;
  for(const h of V.slice(1)){
    if(h.find(Boolean)!==1)continue;
    const seen=new Set();
    for(const x of V){
      if(seen.has(key(x)))continue;
      const line=Array.from({length:p},(_,t)=>add(x,h,t));
      for(const y of line)seen.add(key(y));
      const hist=b=>{
        let z=Array(p).fill(0);
        for(let i=0;i<p;i++)for(let j=i+1;j<p;j++){
          const u=line[i][0],v=line[j][0];
          z[label(line[i],line[j],b)]++;
        }
        return z.join(",");
      };
      for(let b=1;b<p;b++)if(hist(0)!==hist(b))throw Error("line hist");
      count++;
    }
  }
  let dist=0;
  for(let i=0;i<q;i++)for(let j=i+1;j<q;j++){
    const x=V[i][0],y=V[j][0], d=(x-y)**2;
    if((label(V[i],V[j],0)===0)!==(label(V[i],V[j],1)===0))dist++;
  }
  if(count!==(q/p)*(q-1)/(p-1)||dist!==(q/p)*(q-q/p**2))throw Error("counts");
  return [p,r,count,dist];
}
console.log([[3,2],[3,3],[3,4],[5,2],[7,2]].map(([p,r])=>test(p,r)));
```
