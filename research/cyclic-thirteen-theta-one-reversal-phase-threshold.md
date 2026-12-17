# Exact one-reversal phase thresholds for the marked theta

At the first 13-adic digit, on the three named 16-edge supports, compare [zero reversals](https://github.com/eliottcassidy2000/math/commit/dc85d8019a7934543d52611bb7179e678c1033d1) and [two reversals](https://github.com/eliottcassidy2000/math/commit/6c161b354f39bd2dc727846b3b599b73ee4b5e3a). With at most one reversal, only 5+1 is feasible. Its eventual exact coefficients (u·3^a+v)/40 are:

| phase | u | v | one optimizing reversal, in original direction |
|---:|---:|---:|---|
| 0 | 180 | -140 | none |
| 1 | 60 | -140 | none |
| 2 | 540 | -140 | 0→9 |
| 3 | 410 | -110 | none |
| 4 | 656 | -56 | 12→8 |
| 5 | 540 | -140 | 6→4 |
| 6 | 336 | 16 | 6→4 |
| 7 | 448 | -56 | none |
| 8 | 540 | -140 | 0→9 |
| 9 | 512 | -56 | none |
| 10 | 425 | -65 | 12→8 |
| 11 | 540 | -140 | none |

The second reversal improves the optimum at **exactly phases 2, 4, and 8**, not merely phase 4 highlighted in the two-reversal note. At phase 2 the leading numerator falls 540→350, at 4 it falls 656→425, and at 8 it falls 540→496. At phase 7, where the two-reversal penalty relative to unrestricted signs is worst, the optimum already uses no reversals. The phase table applies for a≥8.

There are nine cycle-compatible patterns with zero or one reversal. The replay applies the same circulation inequalities to each, including all oriented cuts. A correction of 0 remains an unchanged edge; the named mod-81 residues here are nonzero, so no ambiguity at zero changes the allowed flip patterns.

```js
const B=[[{"i":4,"j":0,"sign":-1,"w":"3/5","key":"0,4"},{"i":0,"j":9,"sign":1,"w":"-6/5","key":"0,9"},{"i":10,"j":0,"sign":-1,"w":"6","key":"0,10"},{"i":0,"j":11,"sign":1,"w":"-27/5","key":"0,11"},{"i":1,"j":4,"sign":1,"w":"-12/5","key":"1,4"},{"i":6,"j":1,"sign":-1,"w":"3/2","key":"1,6"},{"i":1,"j":9,"sign":1,"w":"-27/10","key":"1,9"},{"i":11,"j":1,"sign":-1,"w":"18/5","key":"1,11"},{"i":2,"j":5,"sign":1,"w":"9","key":"2,5"},{"i":2,"j":10,"sign":1,"w":"-15","key":"2,10"},{"i":2,"j":11,"sign":1,"w":"6","key":"2,11"},{"i":4,"j":11,"sign":1,"w":"-9/5","key":"4,11"},{"i":10,"j":5,"sign":-1,"w":"9","key":"5,10"},{"i":12,"j":6,"sign":-1,"w":"3/2","key":"6,12"},{"i":11,"j":9,"sign":-1,"w":"-12/5","key":"9,11"},{"i":9,"j":12,"sign":1,"w":"-3/2","key":"9,12"}],[{"i":4,"j":0,"sign":-1,"w":"3/2","key":"0,4"},{"i":0,"j":8,"sign":1,"w":"-27/8","key":"0,8"},{"i":0,"j":9,"sign":1,"w":"-3/4","key":"0,9"},{"i":10,"j":0,"sign":-1,"w":"21/8","key":"0,10"},{"i":1,"j":4,"sign":1,"w":"-3/5","key":"1,4"},{"i":6,"j":1,"sign":-1,"w":"3/5","key":"1,6"},{"i":8,"j":2,"sign":-1,"w":"9/2","key":"2,8"},{"i":2,"j":10,"sign":1,"w":"-3/2","key":"2,10"},{"i":2,"j":11,"sign":1,"w":"-3","key":"2,11"},{"i":6,"j":4,"sign":-1,"w":"9/5","key":"4,6"},{"i":4,"j":12,"sign":1,"w":"-9/10","key":"4,12"},{"i":12,"j":6,"sign":-1,"w":"12/5","key":"6,12"},{"i":12,"j":8,"sign":-1,"w":"9/8","key":"8,12"},{"i":11,"j":9,"sign":-1,"w":"3","key":"9,11"},{"i":9,"j":12,"sign":1,"w":"-15/4","key":"9,12"},{"i":12,"j":10,"sign":-1,"w":"9/8","key":"10,12"}],[{"i":2,"j":0,"sign":-1,"w":"18","key":"0,2"},{"i":4,"j":0,"sign":-1,"w":"-3","key":"0,4"},{"i":0,"j":9,"sign":1,"w":"6","key":"0,9"},{"i":10,"j":0,"sign":-1,"w":"-21","key":"0,10"},{"i":3,"j":1,"sign":-1,"w":"9/5","key":"1,3"},{"i":1,"j":4,"sign":1,"w":"-12/5","key":"1,4"},{"i":6,"j":1,"sign":-1,"w":"3/5","key":"1,6"},{"i":2,"j":9,"sign":1,"w":"-9","key":"2,9"},{"i":2,"j":10,"sign":1,"w":"30","key":"2,10"},{"i":2,"j":11,"sign":1,"w":"-3","key":"2,11"},{"i":3,"j":6,"sign":1,"w":"9/5","key":"3,6"},{"i":6,"j":4,"sign":-1,"w":"18/5","key":"4,6"},{"i":10,"j":4,"sign":-1,"w":"-9","key":"4,10"},{"i":12,"j":6,"sign":-1,"w":"6","key":"6,12"},{"i":11,"j":9,"sign":-1,"w":"3","key":"9,11"},{"i":9,"j":12,"sign":1,"w":"-6","key":"9,12"}]];
const scan=(B,flag,denom)=>{
 const mod=(x,p)=>(x%p+p)%p,N=13;
 return B.map((S,t)=>{
 const D=denom[t],M=13*D;
 const n=S.map(e=>{const[a,b=1]=e.w.split("/").map(Number);return e.sign*a*D/b;});
 const a=S.map(e=>[e.i,e.j]);
 const div=x=>{const b=Array(N).fill(0);a.forEach(([i,j],k)=>{b[i]+=x[k];b[j]-=x[k];});return b;};
 if(div(n).some(Boolean))throw Error("not balanced");
 const cuts=Array.from({length:1<<N},(_,X)=>{let out=[],inn=[];
 a.forEach(([i,j],k)=>{if((X>>i&1)&&!(X>>j&1))out.push(k);if((X>>j&1)&&!(X>>i&1))inn.push(k);});return [out,inn];});
 let results=[];
 for(let A=0;A<12;A++){
   const c=mod(3**A,M);let inv=1;while(c*inv%M!==1)inv++;
   const r=n.map(x=>mod(-inv*x,M));
   const neg=k=>(flag[t]>>k&1)!==0;
   const feas=h=>{
    const l=r.map((x,k)=>x+M*Math.ceil(((neg(k)?-h:0)-x)/M)),u=r.map((x,k)=>x+M*Math.floor(((neg(k)?0:h)-x)/M));if(l.some((x,k)=>x>u[k]))return false;
    return cuts.every(([out,inn])=>out.reduce((s,k)=>s+u[k],0)>=inn.reduce((s,k)=>s+l[k],0));
   };
   let l=-1,h=20*M;while(h-l>1){const b=(h+l)>>1;if(feas(b))h=b;else l=b;}
 const aa=A>=8?A:A+12,W=3**aa,H0=h*W/D;
 const f=H=>{
 const lo=r.map((x,k)=>x+M*Math.ceil((((neg(k)?-H:1)*D-D-n[k])/W-x)/M));
 const hi=r.map((x,k)=>x+M*Math.floor((((neg(k)?-1:H)*D-D-n[k])/W-x)/M));
 if(lo.some((x,k)=>x>hi[k]))return false;
 return cuts.every(([out,inn])=>out.reduce((s,k)=>s+hi[k],0)>=inn.reduce((s,k)=>s+lo[k],0));};
 let low=Math.floor(H0)-100,high=Math.ceil(H0)+100;
 while(high-low>1){const m=Math.floor((high+low)/2);if(f(m))high=m;else low=m;}
 results.push([h,D,high*D-h*W]);
 }
 return results;
 });
};
const opt=B=>{
 const cnt=[],all=[];
 for(const [i,S] of B.entries()){
 if(i!==1)continue;
 function good(mask){
  const E=S.map(({i,j},k)=>mask>>k&1?[j,i]:[i,j]);
  return E.every(([i,j])=>{const R=new Set([j]);for(const a of R)for(const [u,v] of E)if(a===u)R.add(v);return R.has(i);});
 }
 const masks=[0,...S.map((_,k)=>1<<k)].filter(good);
 const z=masks.map(m=>[m,scan([S],[m],[[10,40,5][i]])[0]]);
 const y=Array.from({length:12},(_,k)=>{const items=z.map(([m,a])=>[a[k],m]);items.sort((a,b)=>a[0][0]-b[0][0]||a[0][2]-b[0][2]);return items[0];});
 cnt.push(masks.length);all.push(y);
 }
 return {cnt,all};
};

const z=opt(B);
if(JSON.stringify(z)!=="{\"cnt\":[9],\"all\":[[[[180,40,-140],0],[[60,40,-140],0],[[540,40,-140],4],[[410,40,-110],0],[[656,40,-56],4096],[[540,40,-140],512],[[336,40,16],512],[[448,40,-56],0],[[540,40,-140],4],[[512,40,-56],0],[[425,40,-65],4096],[[540,40,-140],0]]]}")throw Error("one-reversal census");
```
