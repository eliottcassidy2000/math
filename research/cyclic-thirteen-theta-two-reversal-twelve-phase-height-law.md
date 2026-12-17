# A two-reversal budget always selects the 5+1 theta support

Keep the original mod-13 reduction, the three named mod-81 starts and their unique support-restricted higher ternary digits, and zero scores. Compare the [unrestricted reversal height law](https://github.com/eliottcassidy2000/math/blob/5f1a50beae2bd05dfc0ca1f56168f54db3edec62/research/cyclic-thirteen-theta-exact-eventual-affine-height-law.md) and [Euler's zero-reversal law](https://github.com/eliottcassidy2000/math/blob/dc85d8019a7934543d52611bb7179e678c1033d1/research/cyclic-thirteen-theta-zero-reversal-affine-height.md).

**With at most two arrow reversals, the 5+1 support wins all twelve phases.** For a≥8, the exact global height over the three marked supports is (u_r·3^a+v_r)/40 with r=a mod 12:
```
u: 180, 60, 350, 410, 425, 540, 336, 448, 496, 512, 425, 540
v: -140, -140, 10, -110, -65, -140, 16, -56, -56, -56, -65, -140
```
Phases 0 and 1 still pay nothing relative to unlimited reversal. The largest leading ratio over these supports is **56/23**, phase 7, from 448/184 on the same support. At phase 4 the two-reversal coefficient is 425/40, between the zero-reversal 830/40 and unrestricted 250/40. Nothing here asserts optimality among other mod-81 starts.

To test a designated set of at most two reversed edges, first orient the support accordingly. Nonnegative integral circulation implies the directed-cycle condition on every marked arc, leaving 3,37,4 sign patterns on the three supports. The unique ternary lift gives the fixed residue x mod 13d for each integer correction coordinate y as before. None of these coordinate residues is zero, so for a≥8 the sign of y is the eventual desired arrow sign in the original chart. A height bound clips y to the appropriate side of zero; exact zero scores are the same cut conditions. Minimize the leading max |y| and then the affine intercept within each sign pattern; comparing the pairs lexicographically is exact for a≥8, since the relatively bounded intercepts cannot outweigh one leading integer step.

The replay lists each phase as [[u,d,v], one optimizing flip mask]. Mask positions refer to the listed support edges in order. It checks every irreducible sign pattern and not only the least-number-of-flips patterns.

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
 function good(mask){
  const E=S.map(({i,j},k)=>mask>>k&1?[j,i]:[i,j]);
  return E.every(([i,j])=>{const R=new Set([j]);for(const a of R)for(const [u,v] of E)if(a===u)R.add(v);return R.has(i);});
 }
 const masks=[0,...S.map((_,k)=>1<<k),...S.flatMap((_,j)=>S.slice(0,j).map((__,k)=>(1<<k)|(1<<j)))].filter(good);
 const z=masks.map(m=>[m,scan([S],[m],[[10,40,5][i]])[0]]);
 const y=Array.from({length:12},(_,k)=>{const items=z.map(([m,a])=>[a[k],m]);items.sort((a,b)=>a[0][0]-b[0][0]||a[0][2]-b[0][2]);return items[0];});
 cnt.push(masks.length);all.push(y);
 }
 return {cnt,all};
};
const exact=opt(B);
if(JSON.stringify(exact)!=="{\"cnt\":[3,37,4],\"all\":[[[[154,10,-14],260],[[138,10,-14],1280],[[176,10,-14],260],[[232,10,-14],260],[[294,10,-14],260],[[228,10,-14],1280],[[206,10,-14],1280],[[150,10,-50],5120],[[175,10,-5],1280],[[145,10,-5],5120],[[265,10,-5],1280],[[202,10,-14],260]],[[[180,40,-140],0],[[60,40,-140],0],[[350,40,10],8448],[[410,40,-110],0],[[425,40,-65],4608],[[540,40,-140],512],[[336,40,16],512],[[448,40,-56],0],[[496,40,-56],8448],[[512,40,-56],0],[[425,40,-65],4096],[[540,40,-140],0]],[[[100,5,35],144],[[120,5,35],144],[[125,5,40],144],[[115,5,20],17],[[125,5,20],17],[[150,5,20],17],[[115,5,20],17],[[125,5,20],17],[[150,5,20],17],[[115,5,20],17],[[125,5,20],17],[[150,5,20],17]]]}")throw Error("two-reversal phase census");
```
