# Seven transfers force distinct positive Pollock terms on the 27 to 27¼ band

In the split-center hexagonal chart let 27a²≤Q≤109a²/4 be represented with integer x≡y mod 2. If a≥5000, v_7(Q)≥3, and v_13(Q)≥4, then Q has a representative with **four distinct nonzero tetrahedral terms**. This lowers the sufficient 7-and-13 transfer count from 11 in [Lagrange's three-hit certificate](https://github.com/eliottcassidy2000/math/blob/f4ce7c53359f4e75f095d25a8b69bf2971de554f/research/pollock-explicit-mixed-split-banks-above-27.md) to seven on this upper band. The three-transfer [positivity-only result](https://github.com/eliottcassidy2000/math/blob/642c868891a94168ea01cf717b684a08af1ed905/research/erdos-pollock-three-split-transfers-through-109-over-4.md) remains a different guarantee. No optimality in transfer count or extension to all small positive norms is asserted.

## Exact double cover and exclusions

Use directions modulo 60° as pairs (u,v) representing u+v√−3, with positive scaling ignored. The 20 transfer directions are the normalized products (13+3√−3)^i (23+7√−3)^j with 0≤i≤3, 0≤j≤4. Equivalently one reallocates factors between conjugate Eisenstein primes of norms 7 and 13. Use two open subarcs around either side of vertical: positive offsets lie strictly between arg(125+7√−3) and arg(125+14√−3), and the negative arc is their reflection. The exact cyclic certificate finds **at least two distinct directions for every input phase**, at all arc endpoints and in all complementary intervals. These narrow arcs lie strictly inside both required walls uniformly throughout the band. Even at Q/a²=109/4 the two margins exceed 1/5000 after normalizing by a, as verified by the final squared inequalities in the replay. Thus every selected direction has all indices at least two for a≥5000.

For distinctness, reflect horizontally and vertically to x,y>0. Because the band forces y/a>sqrt(26/3)>2 inside the cuts, the only possible equality among the four shifted indices is y=2a+x. Put w=x/a there. Then Q/a²=4w²+12w+12, so 949/1000 < w < 963/1000 over the entire band (direct substitution). If two different angular directions both give this collision, their difference modulo 60° must be the positive or negative double of the collision offset from vertical. At the collision the tangent of that offset divided by √3 is k=w/(3(2+w)); its doubled offset has tangent divided by √3 equal to 2k/(1−3k²). The bounds on w put this strictly between 221/1000 and 226/1000 by rational cross multiplication. Neither sign of any bank difference lies in that closed interval of direction slopes, also verified below. Therefore two covered directions cannot both collide. One suffices to repair with four distinct indices. Only the direction changed, so the first and third moments, and hence both exact figurate totals, are unchanged.

## Exact arithmetic replay

A normalized direction has x>0 and 0≤y<x. In that wedge order by y/x; the comparisons are exact rational comparisons. Consecutive endpoint directions are tested individually, and the sum of two positive vectors (after unwrapping the final pair by one unit) is strictly between their distinct rays, so it tests the entire open segment. The same code also checks the difference exclusion.

```js
const mul=([x,y],[u,v])=>[x*u-3n*y*v,x*v+y*u];
const bar=([x,y])=>[x,-y], unit=[1n,1n];
function norm(z){for(let i=0;i<6;i++){
 const [x,y]=z;if(x>0n&&y>=0n&&y<x)return z;z=mul(z,unit);
 }throw Error("zero orientation");
}
const lt=([x,y],[u,v])=>y*u<v*x;
const step=[[13n,3n],[23n,7n]];
const dirs=[];
for(let i=0,a=[1n,0n];i<=3;i++,a=mul(a,step[0]))
 for(let j=0,b=[1n,0n];j<=4;j++,b=mul(b,step[1])) dirs.push(norm(mul(a,b)));
const B=[125n,7n],A=[125n,14n],ends=[B,A,bar(B),bar(A)].map(norm);
const endpoints=dirs.flatMap(d=>ends.map(e=>norm(mul(d,e)))).sort((a,b)=>lt(a,b)?-1:lt(b,a)?1:0);
function count(z){return dirs.filter(d=>{
 const p=norm(mul(bar(d),z));
 return (lt(ends[0],p)&&lt(p,ends[1]))||(lt(ends[3],p)&&lt(p,ends[2]));
 }).length;}
let mn=100;
for(let i=0;i<endpoints.length;i++){
 const x=endpoints[i],y=i+1<endpoints.length?endpoints[i+1]:mul(endpoints[0],unit);
 mn=Math.min(mn,count(x),count([x[0]+y[0],x[1]+y[1]]));
}
if(mn!==2)throw Error("coverage");
const c=[1000n,221n],d=[1000n,226n];
for(let i=0;i<dirs.length;i++)for(let j=0;j<i;j++){
 const delta=mul(dirs[i],bar(dirs[j]));
 for(const u of [norm(delta),norm(bar(delta))]){
  if(!lt(u,c)&&!lt(d,u))throw Error("possible collision difference");
 }
}
const sq=x=>x*x, p=125n, lo=7n, hi=14n, z=5000n;
if(!(109n*3n*sq(hi)*sq(z)<4n*(sq(p)+3n*sq(hi))*sq(z-1n)
 &&109n*sq(p)*sq(z)<12n*(sq(p)+3n*sq(lo))*sq(3n*z-1n)))throw Error("unit margins");

```
