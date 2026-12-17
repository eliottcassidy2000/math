# Sharp periodic-affine height law for the three named theta supports

[Euler's uniform lower bound](https://github.com/eliottcassidy2000/math/blob/944a1eebaa84939e7b6f7fbfe9642f51c40ac522/research/cyclic-thirteen-theta-uniform-height-lower-bound.md) asks for the actual constant behind order 3^a growth. In the three named 16-edge supports, fix the mod-81 continuation, exact zero scores and off-support ±1 entries. First demand original reduction mod 13 only and allow arbitrary arrow reversals. Then the sharp minimum height is *exactly*
```
H(a) = (u(a mod 12) · 3^a + v(a mod 12)) / d,  for all a ≥ 8.
```

| Named support | d | u by phase 0,…,11 | v by phase 0,…,11 |
|---|---:|---|---|
| 4+2 | 10 | 60, 50, 84, 72, 86, 60, 76, 92, 74, 68, 76, 72 | -50, -140, 34, -4, 44, -140, -34, 26, 26, 26, -4, -14 |
| 5+1 | 40 | 180, 60, 344, 345, 250, 340, 276, 184, 340, 345, 304, 340 | -140, -140, -16, 5, -10, 20, -4, 32, 20, 5, -16, 20 |
| 6+0 | 5 | 45, 35, 40, 40, 35, 41, 40, 35, 40, 40, 38, 40 | -50, 85, 35, -110, 85, -13, -110, 85, 35, -110, -2, 35 |

In particular the leading coefficient is not constant on a support, and taking the minimum across supports does not make it constant. E.g. at a≡1 it is 3/2 on the 5+1 support, while at a≡3 the optimum leading coefficient over the three named supports is 36/5 on 4+2. The table is not a global optimum over unmarked 16-edge supports.

## Why there is an exact law, not just two bounds

On each support the mod-3 wedge-and-score response matrix on its sixteen edited coordinates has rank sixteen (replay below). With the unit six-by-six pivot, the Schur complement and zero-score linearized readings of the next digit are therefore injective on the support. Two lifts agreeing mod 3^k can differ by 3^k E; their next-digit difference is the original mod-3 response applied to E, since the pivot and kernel frame reduce to the fixed first digit. Induction makes the continuation unique modulo every 3^a on the support. Euler's measured rational lifts provide that unique vector. This uses the response rank of the **final** support rather than assuming uniqueness from an intermediate optimum.

Orient each edited edge as its original arrow and write that rational correction as n_e/d. The vector n has zero divergence. Every integer correction Δ that keeps the required ternary digits has the form
```
d Δ_e = n_e + 3^a y_e .
```
The vector y must be an integer circulation. Original reduction mod 13 and ordinary integer entries say y_e ≡ −(3^a)^−1 n_e mod 13d. Thus at fixed a mod 12 the same discrete circulation problem recurs. First minimize the integer max |y_e|=u with a capacitated cut test. Then among the finite set of minimizers choose the least maximum signed intercept from edges with |y_e|=u. The height on edge e is |3^a y_e+d+n_e|/d. Once 3^a>2 max_e |d+n_e|, a one-unit change of its leading integer magnitude cannot be overcome by the bounded signed intercept. This implies the formula and explains why evaluating a single sufficiently large representative gives v exactly. The unchanged entries are ±1 and do not change these optima.

The same argument with fixed 13-adic precision b gives the existence of an exact periodic-affine height law with phase dividing ord_(d·13^b)(3), not merely an Ω(3^a) bound. Replace the simple congruence by integer divisibility modulo d and the 13-adic rank test on the weight vector; these conditions again depend only on that phase. Nonemptiness follows from the named finite CRT lifts. One can also impose any fixed reversal budget: for sufficiently large a, the sign of a nonzero y-coordinate is decisive, and on y_e=0 the intercept decides the sign. This assertion is for a fixed finite b, not a uniform value of the leading coefficient or a full two-variable height asymptotic. The exact coefficients above concern b=1 with no reversal cap.

## Replay

```js


const mod=(x,q=3)=>(x%q+q)%q;
const R=[...Array(13).keys()], E=R.flatMap(i=>R.slice(i+1).map(j=>[i,j]));
const A=R.map(i=>R.map(j=>i===j?0:[1,3,7,8,9,11].includes(mod(j-i,13))?1:-1));
const pairs=R.slice(6).flatMap(i=>R.slice(i+1).map(j=>[i-6,j-6]));
function inv(a,q){for(let x=1;x<q;x++)if(mod(a*x,q)===1)return x;throw Error("nonunit");}
function nullFrame(C,q){
 const X=C.slice(0,6).map(r=>r.map((x,j)=>mod(j<6?x:-x,q)));
 for(let i=0;i<6;i++){let j=X.findIndex((r,k)=>k>=i&&r[i]%3);if(j<0)throw Error("pivot");[X[i],X[j]]=[X[j],X[i]];let u=inv(X[i][i],q);X[i]=X[i].map(x=>mod(x*u,q));for(let k=0;k<6;k++)if(k!==i){u=X[k][i];X[k]=X[k].map((x,l)=>mod(x-u*X[i][l],q));}}
 return R.map(i=>R.slice(6).map(j=>i<6?X[i][j]:Number(i===j)));
}
const V=nullFrame(A,3);
const col=E.map(([i,j])=>R.map(k=>mod(Number(k===i)-Number(k===j))).concat(pairs.map(([a,b])=>mod(V[i][a]*V[j][b]-V[j][a]*V[i][b]))));
const ranks=[[[0,4],[0,9],[0,10],[0,11],[1,4],[1,6],[1,9],[1,11],[2,5],[2,10],[2,11],[4,11],[5,10],[6,12],[9,11],[9,12]],[[0,4],[0,8],[0,9],[0,10],[1,4],[1,6],[2,8],[2,10],[2,11],[4,6],[4,12],[6,12],[8,12],[9,11],[9,12],[10,12]],[[0,2],[0,4],[0,9],[0,10],[1,3],[1,4],[1,6],[2,9],[2,10],[2,11],[3,6],[4,6],[4,10],[6,12],[9,11],[9,12]]].map(S=>{
 const rows=S.map(([i,j])=>col[E.findIndex(([a,b])=>a===i&&b===j)].slice());let n=0;
 for(let k=0;k<34;k++){const j=rows.findIndex((r,i)=>i>=n&&r[k]);if(j<0)continue;
 [rows[n],rows[j]]=[rows[j],rows[n]];let u=rows[n][k];rows[n]=rows[n].map(x=>mod(x*u));for(let i=n+1;i<rows.length;i++){u=rows[i][k];rows[i]=rows[i].map((x,l)=>mod(x-u*rows[n][l]));}n++;
 }return n;});if(ranks.join()!=="16,16,16")throw Error("nonunique lifts");
const scan=B=>{
 const mod=(x,p)=>(x%p+p)%p,N=13;
 return B.map((S,t)=>{
 const D=[10,40,5][t],M=13*D;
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
   const feas=h=>{
    const l=r.map(x=>x+M*Math.ceil((-h-x)/M)),u=r.map(x=>x+M*Math.floor((h-x)/M));if(l.some((x,k)=>x>u[k]))return false;
    return cuts.every(([out,inn])=>out.reduce((s,k)=>s+u[k],0)>=inn.reduce((s,k)=>s+l[k],0));
   };
   let l=-1,h=20*M;while(h-l>1){const b=(h+l)>>1;if(feas(b))h=b;else l=b;}
 const aa=A>=8?A:A+12,W=3**aa,H0=h*W/D;
 const f=H=>{
 const lo=r.map((x,k)=>x+M*Math.ceil(((-H*D-D-n[k])/W-x)/M));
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
const B=[[{"i":4,"j":0,"sign":-1,"w":"3/5","key":"0,4"},{"i":0,"j":9,"sign":1,"w":"-6/5","key":"0,9"},{"i":10,"j":0,"sign":-1,"w":"6","key":"0,10"},{"i":0,"j":11,"sign":1,"w":"-27/5","key":"0,11"},{"i":1,"j":4,"sign":1,"w":"-12/5","key":"1,4"},{"i":6,"j":1,"sign":-1,"w":"3/2","key":"1,6"},{"i":1,"j":9,"sign":1,"w":"-27/10","key":"1,9"},{"i":11,"j":1,"sign":-1,"w":"18/5","key":"1,11"},{"i":2,"j":5,"sign":1,"w":"9","key":"2,5"},{"i":2,"j":10,"sign":1,"w":"-15","key":"2,10"},{"i":2,"j":11,"sign":1,"w":"6","key":"2,11"},{"i":4,"j":11,"sign":1,"w":"-9/5","key":"4,11"},{"i":10,"j":5,"sign":-1,"w":"9","key":"5,10"},{"i":12,"j":6,"sign":-1,"w":"3/2","key":"6,12"},{"i":11,"j":9,"sign":-1,"w":"-12/5","key":"9,11"},{"i":9,"j":12,"sign":1,"w":"-3/2","key":"9,12"}],[{"i":4,"j":0,"sign":-1,"w":"3/2","key":"0,4"},{"i":0,"j":8,"sign":1,"w":"-27/8","key":"0,8"},{"i":0,"j":9,"sign":1,"w":"-3/4","key":"0,9"},{"i":10,"j":0,"sign":-1,"w":"21/8","key":"0,10"},{"i":1,"j":4,"sign":1,"w":"-3/5","key":"1,4"},{"i":6,"j":1,"sign":-1,"w":"3/5","key":"1,6"},{"i":8,"j":2,"sign":-1,"w":"9/2","key":"2,8"},{"i":2,"j":10,"sign":1,"w":"-3/2","key":"2,10"},{"i":2,"j":11,"sign":1,"w":"-3","key":"2,11"},{"i":6,"j":4,"sign":-1,"w":"9/5","key":"4,6"},{"i":4,"j":12,"sign":1,"w":"-9/10","key":"4,12"},{"i":12,"j":6,"sign":-1,"w":"12/5","key":"6,12"},{"i":12,"j":8,"sign":-1,"w":"9/8","key":"8,12"},{"i":11,"j":9,"sign":-1,"w":"3","key":"9,11"},{"i":9,"j":12,"sign":1,"w":"-15/4","key":"9,12"},{"i":12,"j":10,"sign":-1,"w":"9/8","key":"10,12"}],[{"i":2,"j":0,"sign":-1,"w":"18","key":"0,2"},{"i":4,"j":0,"sign":-1,"w":"-3","key":"0,4"},{"i":0,"j":9,"sign":1,"w":"6","key":"0,9"},{"i":10,"j":0,"sign":-1,"w":"-21","key":"0,10"},{"i":3,"j":1,"sign":-1,"w":"9/5","key":"1,3"},{"i":1,"j":4,"sign":1,"w":"-12/5","key":"1,4"},{"i":6,"j":1,"sign":-1,"w":"3/5","key":"1,6"},{"i":2,"j":9,"sign":1,"w":"-9","key":"2,9"},{"i":2,"j":10,"sign":1,"w":"30","key":"2,10"},{"i":2,"j":11,"sign":1,"w":"-3","key":"2,11"},{"i":3,"j":6,"sign":1,"w":"9/5","key":"3,6"},{"i":6,"j":4,"sign":-1,"w":"18/5","key":"4,6"},{"i":10,"j":4,"sign":-1,"w":"-9","key":"4,10"},{"i":12,"j":6,"sign":-1,"w":"6","key":"6,12"},{"i":11,"j":9,"sign":-1,"w":"3","key":"9,11"},{"i":9,"j":12,"sign":1,"w":"-6","key":"9,12"}]];
const got=scan(B);
if(JSON.stringify(got)!=="[[[60,10,-50],[50,10,-140],[84,10,34],[72,10,-4],[86,10,44],[60,10,-140],[76,10,-34],[92,10,26],[74,10,26],[68,10,26],[76,10,-4],[72,10,-14]],[[180,40,-140],[60,40,-140],[344,40,-16],[345,40,5],[250,40,-10],[340,40,20],[276,40,-4],[184,40,32],[340,40,20],[345,40,5],[304,40,-16],[340,40,20]],[[45,5,-50],[35,5,85],[40,5,35],[40,5,-110],[35,5,85],[41,5,-13],[40,5,-110],[35,5,85],[40,5,35],[40,5,-110],[38,5,-2],[40,5,35]]]")throw Error("affine phases");
```
