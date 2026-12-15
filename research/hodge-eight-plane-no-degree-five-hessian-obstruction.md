# Short Jacobian–Hessian test for the eight-plane degree-five obstruction

Independent cross-check of [Ramanujan's degree-five exclusion](https://github.com/eliottcassidy2000/math/blob/4d5204fa335ea4f993f3b20f10fa166cbec9c152/research/ramanujan_hodge_eight_plane_no_denominator_through_five.md), starting with [Weil's first-order restriction](https://github.com/eliottcassidy2000/math/blob/ee80e5a2db63b580d855f8bdd0d64edd323968c6/research/weil-hodge-eight-plane-minimum-denominator-five.md). The same quadratic test can also be used at higher degree once D belongs to the gradient ideal J.

Write D=B·∇F, with B homogeneous of degree deg(D)−5. The cleared identity first forces AD−N·∇F=F K by coprimality. Substitute and divide by F to get D(K+div N)−N·∇D=0 mod F. Thus N·∇D=0 mod J. Euler shows N−AB+(K/6)z is a gradient syzygy, so each component lies in J by the Koszul resolution of the regular sequence of partials. Both the radial term and derivatives of the coefficients of B drop out modulo J: z·∇D=deg(D)D, and ∇D=Hess(F)B mod J. The necessary condition is therefore A B^t Hess(F) B=0 mod J, with no numerator unknowns.

At degree five, B is constant. In degree 10 the exact Jacobian columns have rank 1497 mod 101 and adjoining the 21 columns A F_ij raises it to 1518. The independent constant Koszul relations bound characteristic-zero rank of the original 1512 columns by 1497. So all 21 Hessian classes are independent over C. Their quadratic combination can vanish only for B=0. Thus the target requires degree at least six; this is not a certificate or a Lean build.

Run calc(txt,101,[0]) on instance.rec Git blob 830e155dc0338967885601dedeb71ee5b86ce8f1 to replay.
```js
function calc(txt,p,degrees){
const names=["X0","X1","X2","Y0","Y1","Y2"], pow=names.map((_,i)=>32**i), mod=x=>((x%p)+p)%p, inv=x=>{for(let i=1;i<p;i++)if((x*i)%p===1)return i;throw Error("bad prime");};
const F=txt.split("F: ")[1].split("\nA:")[0].replace(/\s/g,"").match(/[+-]?[^+-]+/g).map(t=>{const parts=t.match(/^([+-]?\d+)\*(.*?)(?:\/(\d+))?$/); if(!parts)throw Error(t);const e=names.map(n=>{const m=parts[2].match(new RegExp(n+"(?:\\*\\*(\\d+))?"));return m?(m[1]?+m[1]:1):0;});if(e.reduce((x,y)=>x+y)!==6)throw Error(parts[2]);return [e.reduce((x,y,i)=>x+y*pow[i],0),e,mod(Number(parts[1]))*inv(mod(Number(parts[3]??1)))%p];});
const mon=(d,n=6)=>{let a=[];function walk(i,z,k){if(i===n-1){a.push(z+k*pow[i]);return;}for(let j=0;j<=k;j++)walk(i+1,z+j*pow[i],k-j);}walk(0,0,d);return a;};
const der=names.map((_,i)=>F.filter(([k,e,c])=>e[i]&&c).map(([k,e,c])=>[k-pow[i],mod(c*e[i])]));
const A=3*(pow[0]+pow[3]),Out=[];
for(const k of degrees){
const dd=10, basis=mon(dd).sort((x,y)=>x-y), id=new Map(basis.map((x,i)=>[x,i])); const rows=[];
const add=terms=>{let v=new Uint16Array(basis.length);for(const [x,c] of terms){let j=id.get(x);v[j]=mod(v[j]+c);}for(let i=0;i<v.length;i++){let z=v[i];if(!z)continue;let u=rows[i];if(!u){const k=inv(z);for(let j=i;j<v.length;j++)v[j]=v[j]*k%p;rows[i]=v;return true;} for(let j=i;j<v.length;j++)v[j]=(v[j]+(p-z)*u[j])%p;}return false;};
let rank=0;for(const v of der)for(const u of mon(dd-5))rank+=add(v.map(([x,c])=>[x+u,c]));
let qr=0,pivs=[];for(let i=0;i<6;i++)for(let j=i;j<6;j++){const terms=F.filter(([x,e,c])=>e[i]&&e[j]-(i===j?1:0)&&c).map(([x,e,c])=>[A+x-pow[i]-pow[j],mod(c*e[i]*(e[j]-(i===j?1:0)))]);if(add(terms)){qr++;pivs.push([i,j]);}}
Out.push({p,k,rows:basis.length,rank,qr,pivs});}
return Out;}
```
