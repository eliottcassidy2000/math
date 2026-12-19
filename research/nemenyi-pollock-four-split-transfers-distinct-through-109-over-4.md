# Four split transfers suffice for distinct nonzero Pollock packets through 27¼

Suppose Q>0 is represented by x²+3y² with x≡y (mod 2), and 13·19·37·157=1,434,823 divides Q. For every positive integer a with Q≤109a²/4, some same-parity representative gives **four distinct shifted indices, each at least 2**, in (a±x,3a±y). This is a four-transfer sufficient bank in place of the [eleven-valuation 7/13 bank](https://github.com/eliottcassidy2000/math/blob/f4ce7c53359f4e75f095d25a8b69bf2971de554f/research/pollock-explicit-mixed-split-banks-above-27.md). It does not show that four transfers are necessary, and does not give arbitrary target coverage.

## Two directions, with a midpoint test

Measure angle from the vertical in coordinates (x,√3 y), modulo π/3. Use the two signed copies of the open band
```
atan(67√3/1200) < |θ| < atan(√3/9).
```
The four generators are the squares of (2+4√−3)/2, (1+5√−3)/2, (1+7√−3)/2 and (11+13√−3)/2, of original norms 13,19,37,157. Their arguments are the transfer steps up to units. Each pair of conjugate factors is nonassociate, because the prime norm is split and the norms of sum and difference are coprime to the prime. Independent reallocations realize a translate of the bank of sixteen angles.

The exact endpoint check gives at least two distinct directions in the two signed bands for **every** initial angle. Why are two enough? For x,y>0 the only possible equality between indices from different pairs is y+x=2a or y−x=2a. In the positive rectangle 0<x<a, 0<y<3a, the first relation can hold only at Q<12a²; the second only at Q>12a². On either line the strictly monotone norm as a function of x gives at most one positive pair at any fixed Q. Thus there is at most one bad **absolute** angle.

If the two bank hits both have that same bad absolute angle, they are opposites around the vertical. That phase is necessarily a midpoint of two bank directions whose directed separation lies in twice the positive band. There are 44 such directed pairs. A second exact check shows at least three directions in the bands at each of these phases. No more than two can have the one bad absolute angle, so one survives. This is the part that avoids paying for generic triple coverage throughout the circle.

## Size of the shifted indices

The band gives x²/a²<109/112 and y²/a²<156960000/17441604. For a≥7250 these bounds imply |x|<a−1 and |y|<3a−1. Thus the band proof gives all four indices at least 2. For smaller a, there are just 80 represented norm shells among the positive multiples of 1,434,823 below 109·7249²/4. The replay checks the least allowed center for each and at most two later collision centers for its chosen pair. Lower shifted indices increase as a grows, so only the explicit equalities 2a=y±x can invalidate that pair later. This verifies every remaining case, not just a sample.

The first and third moments 8a and 56a³+6aQ are invariant throughout; the four shifted tetrahedral terms correspond to ordinary indices one smaller, hence are distinct and nonzero. One may equally use the unshifted quartet on the octahedral side.

## Integer replay

A pair (a,b) below denotes a+b√−3. For arc endpoints reduce modulo 60°. For the midpoint test, normalize u to [0°,60°) and the directed separation d to its short representative in twice the band. Squaring u and multiplying by the conjugate of d subtracts the doubled midpoint, eliminating square roots. The result is tested modulo 120°, not 60°, using the three 120° rotations.

```js
const mul=([a,b],[c,d])=>[a*c-3n*b*d,a*d+b*c], conj=([a,b])=>[a,-b];
const unit=[1n,1n], unit2=[-1n,1n];
function norm(z){for(let j=0;j<6;j++){if(z[0]>0n&&z[1]>=0n&&z[1]<z[0])return z;z=mul(z,unit);}throw Error("normalize");}
const cmp=([a,b],[c,d])=>b*c===a*d?0:b*c>a*d?1:-1;
const L=[1200n,67n],R=[9n,1n],L2=mul(L,L),R2=mul(R,R);
const F=[[2n,4n],[1n,5n],[1n,7n],[11n,13n]];
let P=[[1n,0n]];for(const s of F)P=P.flatMap(r=>[r,mul(r,mul(s,s))]);P=P.map(norm);
const arcs=P.flatMap(r=>[[norm(mul(conj(r),L)),norm(mul(conj(r),R))],[norm(mul(conj(r),conj(R))),norm(mul(conj(r),conj(L)))]]);
const ep=arcs.flat().sort(cmp).filter((a,i,v)=>!i||cmp(a,v[i-1]));
const depth=z=>arcs.filter(([a,b])=>cmp(a,b)<0?(cmp(a,z)<0&&cmp(z,b)<0):(cmp(a,z)<0||cmp(z,b)<0)).length;
let min=Math.min(...ep.map(depth)),m=Infinity,num=0;
for(const s of P)for(const t of P){
 const d=norm(mul(t,conj(s)));
 if(cmp(L2,d)>=0||cmp(d,R2)>=0)continue;
 let n=0;for(const v of P){let u=norm(mul(v,conj(s))),z=mul(mul(u,u),conj(d));for(let j=0;j<3;j++){
   const [a,b]=z;if(a>0n&&cmp(L2,[a,b<0n?-b:b])<0&&cmp([a,b<0n?-b:b],R2)<0){n++;break;}
   z=mul(z,unit2);
 }}
 m=Math.min(m,n);num++;
}

if(min!==2||m!==3||num!==44||ep.length!==64||P.length!==16)throw Error("angle certificate");
if(!(109n*7250n**2n<112n*7249n**2n&&156960000n*7250n**2n<17441604n*(3n*7250n-1n)**2n))throw Error("wall margin");
const D=1434823,Amax=7249;
const good=([x,y],a)=>x>0&&y>0&&a-x>=2&&3*a-y>=2&&y+x!==2*a&&y-x!==2*a;
let visited=0, exceptions=0;
for(let Q=D;4*Q<=109*Amax*Amax;Q+=D){
 let a=Math.ceil(Math.sqrt(4*Q/109));
 while(109*a*a<4*Q)a++;
 while(a>1&&109*(a-1)*(a-1)>=4*Q)a--;
 const F=[];
 for(let x=0;x*x<=Q;x++){const m=Q-x*x,y=Math.floor(Math.sqrt(m/3));
   if(x%2===y%2&&3*y*y===m)F.push([x,y]);
 }
 if(!F.length)continue;visited++;
 const z=F.find(r=>good(r,a));if(!z)throw Error([Q,a,F]);
 const [x,y]=z;
 for(const b of [(y+x)/2,(y-x)/2])if(Number.isInteger(b)&&b>a&&b<=Amax){
  exceptions++;
  if(!F.some(r=>good(r,b)))throw Error([Q,b,F]);
 }
}

if(visited!==80||exceptions!==85)throw Error("finite certificate");
```

This is the [angular pairing](https://github.com/eliottcassidy2000/math/blob/53805ab43b53fbf86d39c05e3082fa8a397a0bfb/research/nemenyi-pollock-mixed-91-sharp-hexagonal-positivity-radius.md) approach with a second register: directions can be individually legal but redundant after taking absolute values. Only at the named pair midpoints do we require a spare.
