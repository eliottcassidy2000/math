# Exact all-depth height with original arrows retained on the marked theta

The [unrestricted height law](https://github.com/eliottcassidy2000/math/commit/5f1a50beae2bd05dfc0ca1f56168f54db3edec62) gives a periodic affine minimum. With **zero real arrow reversals**, the [directed-cut test](https://github.com/eliottcassidy2000/math/commit/2d9b5525cb683a6b118e51a4140abebfa7c471be) leaves only support 5+1. For the first 13-adic digit and ternary depth a≥8, its exact height is (u·3^a+v)/40:

| a mod 12 | u | v |
|---:|---:|---:|
| 0 | 180 | -140 |
| 1 | 60 | -140 |
| 2 | 710 | -110 |
| 3 | 410 | -110 |
| 4 | 830 | -110 |
| 5 | 912 | -56 |
| 6 | 824 | -56 |
| 7 | 448 | -56 |
| 8 | 710 | -110 |
| 9 | 512 | -56 |
| 10 | 830 | -110 |
| 11 | 540 | -140 |

In phases 0 and 1 the unrestricted optimum on this support already has a sign-preserving realization, while the other ten phases require more height. The limiting cost ratio at phase 6 is 824/276 = 206/69, the largest of the twelve.

## Proof and replay

In the original arrow directions, write the unique rational ternary correction as n/40 and let W=3^a. An integer correction x has 40x=n+Wy and y is an integer circulation with y≡−W⁻¹n (mod 520). The unsigned height minimax becomes the asymmetric bound 0≤x≤H−1. At sufficiently large W, x≥0 says y≥0 and permits a zero coordinate only where n≥0. For any such circulation the largest entry is the maximum of (W y_e+40+n_e)/40. Because W is larger than twice max|40+n_e| for a≥8, one first minimizes max y, then minimizes the intercept on those edges where y reaches that maximum. This can be done by cut inequalities at one representative depth for each phase, and the same answer holds for every later depth in that phase. Exact integer feasibility on y follows by substituting its fixed edge residues, reducing the interval bounds to integral flow bounds, and applying the circulation cut criterion. The argument keeps every original arrow and all named edges; it is not a lower bound for unmarked supports.

```js
const scan=B=>{
 const mod=(x,p)=>(x%p+p)%p,N=13;
 return B.map((S,t)=>{
 const D=[10,40,5][t],M=13*D;
 const n=S.map(e=>{const[a,b=1]=e.w.split("/").map(Number);return e.sign*a*D/b;});
 const a=S.map(e=>[e.i,e.j]);
 const div=x=>{const b=Array(N).fill(0);a.forEach(([i,j],k)=>{b[i]+=x[k];b[j]-=x[k];});return b;};
 if(div(n).some(Boolean))throw Error("not balanced");
 if(t!==1)return null;
 const cuts=Array.from({length:1<<N},(_,X)=>{let out=[],inn=[];
 a.forEach(([i,j],k)=>{if((X>>i&1)&&!(X>>j&1))out.push(k);if((X>>j&1)&&!(X>>i&1))inn.push(k);});return [out,inn];});
 let results=[];
 for(let A=0;A<12;A++){
   const c=mod(3**A,M);let inv=1;while(c*inv%M!==1)inv++;
   const r=n.map(x=>mod(-inv*x,M));
   const feas=h=>{
    const l=r.map((x,k)=>x+M*Math.ceil(((n[k]<0?1:0)-x)/M)),u=r.map(x=>x+M*Math.floor((h-x)/M));if(l.some((x,k)=>x>u[k]))return false;
    return cuts.every(([out,inn])=>out.reduce((s,k)=>s+u[k],0)>=inn.reduce((s,k)=>s+l[k],0));
   };
   let l=-1,h=20*M;while(h-l>1){const b=(h+l)>>1;if(feas(b))h=b;else l=b;}
 const aa=A>=8?A:A+12,W=3**aa,H0=h*W/D;
 const f=H=>{
 const lo=r.map((x,k)=>x+M*Math.ceil(((Math.max(0,-n[k]/W))-x)/M));
 const hi=r.map((x,k)=>x+M*Math.floor(((H*D-D-n[k])/W-x)/M));
 if(lo.some((x,k)=>x>hi[k]))return false;
 return cuts.every(([out,inn])=>out.reduce((s,k)=>s+hi[k],0)>=inn.reduce((s,k)=>s+lo[k],0));};
 let low=Math.floor(H0)-100,high=Math.ceil(H0)+100;
 while(high-low>1){const m=Math.floor((high+low)/2);if(f(m))high=m;else low=m;}
 results.push([h,D,high*D-h*W]);
 }
 return results;
 });
};

const B=[{"i":4,"j":0,"sign":-1,"w":"3/2","key":"0,4"},{"i":0,"j":8,"sign":1,"w":"-27/8","key":"0,8"},{"i":0,"j":9,"sign":1,"w":"-3/4","key":"0,9"},{"i":10,"j":0,"sign":-1,"w":"21/8","key":"0,10"},{"i":1,"j":4,"sign":1,"w":"-3/5","key":"1,4"},{"i":6,"j":1,"sign":-1,"w":"3/5","key":"1,6"},{"i":8,"j":2,"sign":-1,"w":"9/2","key":"2,8"},{"i":2,"j":10,"sign":1,"w":"-3/2","key":"2,10"},{"i":2,"j":11,"sign":1,"w":"-3","key":"2,11"},{"i":6,"j":4,"sign":-1,"w":"9/5","key":"4,6"},{"i":4,"j":12,"sign":1,"w":"-9/10","key":"4,12"},{"i":12,"j":6,"sign":-1,"w":"12/5","key":"6,12"},{"i":12,"j":8,"sign":-1,"w":"9/8","key":"8,12"},{"i":11,"j":9,"sign":-1,"w":"3","key":"9,11"},{"i":9,"j":12,"sign":1,"w":"-15/4","key":"9,12"},{"i":12,"j":10,"sign":-1,"w":"9/8","key":"10,12"}];
// Supply empty placeholders for the two supports with no zero-reversal lift.
const got=scan([[],B,[]])[1];
if(JSON.stringify(got)!=="[[180,40,-140],[60,40,-140],[710,40,-110],[410,40,-110],[830,40,-110],[912,40,-56],[824,40,-56],[448,40,-56],[710,40,-110],[512,40,-56],[830,40,-110],[540,40,-140]]")throw Error("signed phase table");
```
