# The exact three-tone endpoint clock is unique, including its weights

[Hardy's saddle certificate](https://github.com/eliottcassidy2000/math/blob/247ee6f32961ca12f7ae68c792ffccfed2ce8079/research/hardy-artin-three-tone-exact-minimum-saddle-certificate.md) and [Littlewood's independent endpoint certificate](https://github.com/eliottcassidy2000/math/blob/b60eebe4beb423bd57f721141ce90d42cfa33bd3/research/littlewood-artin-three-tone-exact-continuous-endpoint.md) force any optimal law at T*=7.988830158727… onto ten named addresses. Here **nine named real moments plus normalization determine all ten weights** without assuming exchangeability. Consequently every exact clock at the minimum horizon is the same positive ten-atom law; no state can be omitted, and no nonsymmetric redistribution is possible.

Take the permutations of A=(0,a,T−a), B=(b,b,T−2b), and C=(T/3,T/3,T/3) from Hardy's certified root box. The ten selected rows on (x,y) are
```
1, cos 2y, cos y, sin(x+y), cos 2x, sin(x−y),
cos(2x+2y), cos(x+2y), cos(2x+y), cos x.
```
Their labels lie in the measured hexagon. Their means for any exact law at the endpoint are (1,0,…,0). The integer replay constructs a rational approximate inverse R at the box center and verifies that the induced infinity-norm residual is less than 10⁻⁴. True T,a,b differ by at most 10⁻¹²; the individual phase coordinates change by at most 3·10⁻¹², and each matrix entry by less than 2·10⁻¹¹. The checked row norm of R is at most 3, so the exact inverse residual remains <1. Thus the ten masses are forced to match the known positive solution. Seven states are optimal for state count at some horizon, but not at this shortest horizon.

The fixed-point Taylor computation uses arguments below 16 and degree through 159 or 160. The omitted tail is <10⁻⁸⁰ and accumulated rounding is <10⁻²⁶ (bound the rounded-term propagation by 81 cosh(16) times 10⁻³⁶); both are negligible relative to the inverse residual margin. The [marked Fourier report calculation](riemann-artin-odd-harmonic-clock-local-report-budget.md) cautions against replacing these named rows with only their permutation averages. This is a statement about the finite timing model, not Artin divisor location.

```js
const Q=10n**36n, den=10n**6n, abs=x=>x<0n?-x:x;
const [T,a,b]=[7988830158726785n,3380846624052047n,1300763749756514n].map(x=>x*(Q/10n**15n));
const ps=[];
for(const t of [[0n,a,T-a],[b,b,T-2n*b],[T/3n,T/3n,T/3n]]){
 const seen=new Set();
 for(const [i,j] of [[0,1],[0,2],[1,0],[1,2],[2,0],[2,1]]){
   const key=t[i]+","+t[j];
   if(!seen.has(key)){seen.add(key);ps.push([t[i],t[j]]);}
 }
}
function trig(x,s){
 let i=s,t=s?x:Q,v=t;
 for(;i+2<=160;i+=2){ t=-(t*x*x)/(Q*Q*BigInt((i+1)*(i+2)));v+=t; }
 return v;
}
const features=[[0,0,0],[0,2,0],[0,1,0],[1,1,1],[2,0,0],[1,-1,1],[2,2,0],[1,2,0],[2,1,0],[1,0,0]];
const R=[[82716,215441,-61719,195732,212083,-72409,57847,39256,-184640,251963],[82716,-90601,118370,-82828,154195,180060,-189276,-76077,39182,169829],[82716,212083,251963,195732,215441,72409,57847,-184640,39256,-61719],[82716,-74215,112406,252734,214810,-72701,-174539,121347,-102254,-97445],[82716,154195,169829,-82828,-90601,-180060,-189276,39182,-76077,118370],[82716,214810,-97445,252734,-74215,72701,-174539,-102254,121347,112406],[120283,-67486,-107716,387378,-67486,0,76672,-404573,-404573,-107716],[120283,-183826,222818,-283401,-147479,332684,163042,408131,72399,-175836],[120283,-147479,-175836,-283401,-183826,-332684,163042,72399,408131,222818],[142857,-232923,-432670,-551853,-232923,0,209183,87231,87231,-432670]].map(r=>r.map(BigInt));
const B=features.map(([i,j,s])=>ps.map(([x,y])=>trig(BigInt(i)*x+BigInt(j)*y,s)));
let resid=0n;
for(let i=0;i<10;i++){
 let tot=0n;
 for(let j=0;j<10;j++){
   let v=0n; for(let k=0;k<10;k++)v+=R[i][k]*B[k][j];
   tot+=abs(v-(i===j?den*Q:0n));
 }
 if(tot>resid)resid=tot;
}
if(10000n*resid>=den*Q)throw Error("inverse residual");
if(R.some(r=>r.reduce((s,x)=>s+abs(x),0n)>3n*den))throw Error("inverse norm");

```
