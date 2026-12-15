# All shifted grids as a three-moment packing: 51-move cap 773

Starting from the [pentagon floor 716](https://github.com/eliottcassidy2000/math/blob/87166b479c96505316047a2dd455b1ae567df10f/research/moore-ferrers-pentagon-occupancy-integer-degree-screen.md), the [all-grid quadratic certificate for cap 774](https://github.com/eliottcassidy2000/math/blob/cabeef1a7756731ee3e6826057b8de977e33fa73/research/moore57-51-move-integral-two-set-projection-cap.md), and the [single-star secant charge](https://github.com/eliottcassidy2000/math/blob/98c4bb57a7f0ffc358ea1938c06511ae563dcd10/research/heraclitus_moore57_pair-design_single-star_moment_cap_774_20261215.md), optimize every occupied grid at once, including its lower degree bound. The conditional 51-move repair now requires **716–773 survivors**. The imposed-pin bracket itself is still 51–56.

For each deleted nonmover v, its moved multiplicity i is between 1 and the profile maximum t. Its internal-to-remainder neighbor count b is an integer between 6 and 57−i: the lower bound is the overlap-credit local argument, and the upper bound follows from the i distinct moved neighbors. At scale L=349 its projected residual is Lb−(8−i)r. Thus its squared cost is at least c_i=min_{6≤b≤57−i, b integer}(Lb−(8−i)r)^2.

For the counts N_i of these sites, the marked pair identities give sum N_i=3199−r, sum iN_i=2907, and sum i²N_i=5457. Minimize sum c_i N_i subject to these equalities and nonnegativity, allowing real counts to get a valid lower bound. Any minimizing extreme point uses at most three grid sizes: four positive coordinates would give a nonzero perturbation in the kernel of the three rows, contradicting extremality. Enumerate support triples and use Cramer's rule; zero coefficients include all support sizes one and two, since t≥6. This is the capacity-style Ferrers step: optimize the grid allocation without assuming those fractional counts decompose into genuine mover partitions.

Combine the rational minimum with the exactly balanced integer square cost of the survivors at fixed sum s, then compare to the exact residual energy 15(s−8r²/349), with the same zero-cut, overlap, and pentagon constraints as before. Replaying all 59 candidate sizes, 716 through 774, excludes the last one. The scan's exact arithmetic is:

```js
function det(a,b,c,d,e,f,g,h,k){return a*(e*k-f*h)-b*(d*k-f*g)+c*(d*h-e*g)}
function penalty(r,t){
 const n=3199-r,L=349,c=[0];
 for(let i=1;i<=t;i++){
  const X=(8-i)*r, b=Math.max(6,Math.min(57-i,Math.floor((2*X+L)/(2*L))));
  c[i]=(L*b-X)**2;
 }
 let best=null,bestDen=1n;
 for(let a=1;a<=t;a++)for(let b=a+1;b<=t;b++)for(let d=b+1;d<=t;d++){
  const D=det(1,1,1,a,b,d,a*a,b*b,d*d);
  const h=det(n,1,1,2907,b,d,5457,b*b,d*d);
  const i=det(1,n,1,a,2907,d,a*a,5457,d*d);
  const j=det(1,1,n,a,b,2907,a*a,b*b,5457);
  if(Math.min(h,i,j)<0)continue;
  const cost=BigInt(h)*BigInt(c[a])+BigInt(i)*BigInt(c[b])+BigInt(j)*BigInt(c[d]);
  if(best===null||cost*bestDen<best*BigInt(D)){best=cost;bestDen=BigInt(D)}
 }
 return best===null?null:[best,bestDen];
}
const feasible=[];
for(let r=716;r<=774;r++){
 let pass=false;
 const q=r-292,s0=Math.max(14*r+6*q,Math.ceil(8*r*r/349));
 for(let t=6;t<=12;t++){
  if(t*q<2550||q<(t-1)+t*(51-t))continue;
  const p=penalty(r,t); if(!p)continue;
  for(let s=s0+(s0%2);s<=65*r;s+=2){
   const d=s-8*r,j=Math.floor(d/r);
   if((3*j*j-j+1)*d+(1-2*j**3-j*j+j)*r>r*r)break;
   const a=Math.floor(s/r),e=s-r*a;
   const R=BigInt(r),S=BigInt(s),L=349n,C=8n*R;
   const inside=BigInt(r*a*a+(2*a+1)*e)*L*L-2n*C*S*L+R*C*C;
   const total=15n*(S*L-C*R)*L;
   if((total-inside)*p[1]>=p[0]){pass=true;break}
  }
  if(pass)break;
 }
 if(pass)feasible.push(r);
}
if(feasible.length!==58||feasible[0]!==716||feasible.at(-1)!==773)throw feasible;
```

This checks only a necessary spectral-packing condition. It does not exhibit any passing profile by an actual graph or prove the Moore graph cannot exist.
