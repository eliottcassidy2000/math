# The minimum-arrow-reversal theta lifts have an exact joint-height tradeoff

Keep the named cyclic-13 theta, its three optimal 16-edge continuations modulo 81, original table modulo 13, and exact zero scores. In each support restrict to [Euler's minimum-reversal sign patterns](https://github.com/eliottcassidy2000/math/blob/d85db0822d144cbff3ad51eb4d206a399b36945d/research/cyclic-thirteen-theta-minimum-arrow-reversals.md). Minimize the largest absolute integer entry, allowing any rank-ten lift modulo 13^b preserving the first digit. That is a stronger optimization than choosing a particular 13-adic triangle.

| Route | Reversed original arcs | mod 13 | mod 169 | mod 2197 |
|---|---|---:|---:|---:|
| 4+2 | 10→0, 2→5 | 2380 (2) | 3433 (2) | 5539 (2) |
| 4+2 | 2→5, 2→11 | 2380 (5) | 2380 (1) | 2380 (1) |
| 4+2 | 2→11, 10→5 | 2380 (1) | 2380 (1) | 2380 (1) |
| 5+1 | none | 1678 (1) | 2731 (2) | 4018 (1) |
| 6+0 | 2→0, 3→1 | 2029 (2) | 2029 (1) | 3082 (1) |
| 6+0 | 3→1, 2→9 | 3004 (6) | 4057 (1) | 6163 (3) |
| 6+0 | 2→0, 3→6 | 3082 (4) | 3082 (2) | 3082 (1) |
| 6+0 | 2→9, 3→6 | 4057 (3) | 6163 (2) | 7216 (3) |

Parentheses count minimizing integer tables within the indicated pattern. At mod 13 the least height remains the zero-reversal 1678. At mod 169 and mod 2197, the best of the listed patterns instead has **height 2380**, beating the [zero-reversal heights](https://github.com/eliottcassidy2000/math/blob/2d9b5525cb683a6b118e51a4140abebfa7c471be/research/cyclic-thirteen-theta-positive-crt-cut-height.md) 2731 and 4018. At each of those two depths either of two 4+2 patterns attains 2380, one table per pattern. We do not rule out smaller heights with more than the minimum reversals for a given support, or on an unmarked support.

## Exact finite method

Orient each edited edge by the chosen final arrows. Let s=+1 on unchanged and −1 on reversed arrows, so the original contribution in that orientation was s. The correction residue r is forced modulo M=81·13 by the named ternary digit and by original reduction mod 13. Here every r is a positive multiple of 39 because no mod-81 edit is zero. With final sign prescribed, its weight is s+r+Mz with integer z≥0 (the next lower lift would have nonpositive weight). Thus height H forces z≤floor((H−s−r)/M). Exact zero scores give vertex demands −div(r)/M for z. Enumerate only the chord coefficients of a spanning forest; leaf elimination uniquely determines every tree coefficient.

At 13 use exact modular congruence on the first twelve rows, with five unit alternating pivots: exact score balance expresses the thirteenth row and column in terms of these. The last skew entry after eliminating the five unit planes must vanish at the desired precision. No rounding or numerical rank is used. Feasibility is monotone in H. The enumeration checks failure at H−1; all possible changes occur at heights s+r+Mz.

```js
const T=[{"E":[[4,0],[0,9],[10,0],[0,11],[1,4],[6,1],[1,9],[11,1],[2,5],[2,10],[2,11],[4,11],[10,5],[12,6],[11,9],[9,12]],"best":2,"W":[[[10,0],[2,5]],[[2,5],[2,11]],[[2,11],[10,5]]]},{"E":[[4,0],[0,8],[0,9],[10,0],[1,4],[6,1],[8,2],[2,10],[2,11],[6,4],[4,12],[12,6],[12,8],[11,9],[9,12],[12,10]],"best":0,"W":[[]]},{"E":[[2,0],[4,0],[0,9],[10,0],[3,1],[1,4],[6,1],[2,9],[2,10],[2,11],[3,6],[6,4],[10,4],[12,6],[11,9],[9,12]],"best":2,"W":[[[2,0],[3,1]],[[3,1],[2,9]],[[2,0],[3,6]],[[2,9],[3,6]]]}];
const B=[[{"i":4,"j":0,"sign":-1,"w":"3/5","key":"0,4"},{"i":0,"j":9,"sign":1,"w":"-6/5","key":"0,9"},{"i":10,"j":0,"sign":-1,"w":"6","key":"0,10"},{"i":0,"j":11,"sign":1,"w":"-27/5","key":"0,11"},{"i":1,"j":4,"sign":1,"w":"-12/5","key":"1,4"},{"i":6,"j":1,"sign":-1,"w":"3/2","key":"1,6"},{"i":1,"j":9,"sign":1,"w":"-27/10","key":"1,9"},{"i":11,"j":1,"sign":-1,"w":"18/5","key":"1,11"},{"i":2,"j":5,"sign":1,"w":"9","key":"2,5"},{"i":2,"j":10,"sign":1,"w":"-15","key":"2,10"},{"i":2,"j":11,"sign":1,"w":"6","key":"2,11"},{"i":4,"j":11,"sign":1,"w":"-9/5","key":"4,11"},{"i":10,"j":5,"sign":-1,"w":"9","key":"5,10"},{"i":12,"j":6,"sign":-1,"w":"3/2","key":"6,12"},{"i":11,"j":9,"sign":-1,"w":"-12/5","key":"9,11"},{"i":9,"j":12,"sign":1,"w":"-3/2","key":"9,12"}],[{"i":4,"j":0,"sign":-1,"w":"3/2","key":"0,4"},{"i":0,"j":8,"sign":1,"w":"-27/8","key":"0,8"},{"i":0,"j":9,"sign":1,"w":"-3/4","key":"0,9"},{"i":10,"j":0,"sign":-1,"w":"21/8","key":"0,10"},{"i":1,"j":4,"sign":1,"w":"-3/5","key":"1,4"},{"i":6,"j":1,"sign":-1,"w":"3/5","key":"1,6"},{"i":8,"j":2,"sign":-1,"w":"9/2","key":"2,8"},{"i":2,"j":10,"sign":1,"w":"-3/2","key":"2,10"},{"i":2,"j":11,"sign":1,"w":"-3","key":"2,11"},{"i":6,"j":4,"sign":-1,"w":"9/5","key":"4,6"},{"i":4,"j":12,"sign":1,"w":"-9/10","key":"4,12"},{"i":12,"j":6,"sign":-1,"w":"12/5","key":"6,12"},{"i":12,"j":8,"sign":-1,"w":"9/8","key":"8,12"},{"i":11,"j":9,"sign":-1,"w":"3","key":"9,11"},{"i":9,"j":12,"sign":1,"w":"-15/4","key":"9,12"},{"i":12,"j":10,"sign":-1,"w":"9/8","key":"10,12"}],[{"i":2,"j":0,"sign":-1,"w":"18","key":"0,2"},{"i":4,"j":0,"sign":-1,"w":"-3","key":"0,4"},{"i":0,"j":9,"sign":1,"w":"6","key":"0,9"},{"i":10,"j":0,"sign":-1,"w":"-21","key":"0,10"},{"i":3,"j":1,"sign":-1,"w":"9/5","key":"1,3"},{"i":1,"j":4,"sign":1,"w":"-12/5","key":"1,4"},{"i":6,"j":1,"sign":-1,"w":"3/5","key":"1,6"},{"i":2,"j":9,"sign":1,"w":"-9","key":"2,9"},{"i":2,"j":10,"sign":1,"w":"30","key":"2,10"},{"i":2,"j":11,"sign":1,"w":"-3","key":"2,11"},{"i":3,"j":6,"sign":1,"w":"9/5","key":"3,6"},{"i":6,"j":4,"sign":-1,"w":"18/5","key":"4,6"},{"i":10,"j":4,"sign":-1,"w":"-9","key":"4,10"},{"i":12,"j":6,"sign":-1,"w":"6","key":"6,12"},{"i":11,"j":9,"sign":-1,"w":"3","key":"9,11"},{"i":9,"j":12,"sign":1,"w":"-6","key":"9,12"}]];
const expected=[[{"first":[[2380,2],[3433,2],[5539,2]],"prev":[0,0,0]},{"first":[[2380,5],[2380,1],[2380,1]],"prev":[0,0,0]},{"first":[[2380,1],[2380,1],[2380,1]],"prev":[0,0,0]}],[{"first":[[1678,1],[2731,2],[4018,1]],"prev":[0,0,0]}],[{"first":[[2029,2],[2029,1],[3082,1]],"prev":[0,0,0]},{"first":[[3004,6],[4057,1],[6163,3]],"prev":[0,0,0]},{"first":[[3082,4],[3082,2],[3082,1]],"prev":[0,0,0]},{"first":[[4057,3],[6163,2],[7216,3]],"prev":[0,0,0]}]];
const scan=(E,flips,base)=>{
const M=1053,mod=(x,p)=>(x%p+p)%p,N=13,ff=new Set(flips.map(x=>x.join()));
const sign=E.map(e=>ff.has(e.join())?-1:1),F=E.map((e,k)=>sign[k]===1?e:e.slice().reverse());
const d=E.map(([i,j],k)=>{
 const e=base.find(x=>x.i===i&&x.j===j),[a,b=1]=e.w.split("/").map(Number),u=[...Array(81).keys()].find(u=>b*u%81===1);
 const t=mod(e.sign*sign[k]*a*u,81);for(let r=t;r<M;r+=81)if(r%13===0)return r;throw Error("CRT");
});
const b=Array(N).fill(0);F.forEach(([i,j],k)=>{b[i]-=d[k]/M;b[j]+=d[k]/M;});for(let i=0;i<N;i++){if(Math.abs(b[i]-Math.round(b[i]))>1e-9)throw Error("b");b[i]=Math.round(b[i]);}
const R=Array.from({length:N},(_,i)=>i),root=i=>{while(R[i]!==i)i=R[i];return i;};let tree=[],ch=[];
F.forEach(([i,j],k)=>{const a=root(i),b=root(j);if(a===b)ch.push(k);else{tree.push(k);R[a]=b}});
const ord=[];let TT=tree.slice();while(TT.length){const v=Array(N).fill(0);for(const k of TT){v[F[k][0]]++;v[F[k][1]]++;}const a=v.indexOf(1),k=TT.find(k=>F[k].includes(a));ord.push([k,a]);TT=TT.filter(i=>i!==k);}
const A=Array.from({length:12},(_,i)=>Array.from({length:12},(_,j)=>i===j?0:[1,3,7,8,9,11].includes(mod(j-i,13))?1:-1));
const q=2197,inv=new Int32Array(q);for(let i=1;i<q;i++)if(i%13)for(let j=1;j<q;j++)if(i*j%q===1){inv[i]=j;break;}
function v(x){const C=A.map(r=>r.slice());F.forEach(([i,j],k)=>{if(i<12&&j<12){C[i][j]+=x[k];C[j][i]-=x[k];}});for(let k=0;k<10;k+=2){
 let t=k+1;while(t<12&&C[k][t]%13===0)t++;if(t===12)throw Error("zero pivot");
 if(t!==k+1){[C[t],C[k+1]]=[C[k+1],C[t]];for(const r of C)[r[t],r[k+1]]=[r[k+1],r[t]];}
 const u=inv[mod(C[k][k+1],q)];
 for(let i=k+2;i<12;i++)for(let j=i+1;j<12;j++){C[i][j]=mod(C[i][j]+u*(C[k+1][i]*C[k][j]-C[k][i]*C[k+1][j]),q);C[j][i]=-C[i][j];}
 }return C[10][11];}
function solve(H){
 const cap=d.map((x,k)=>Math.floor((H-sign[k]-x)/M));if(cap.some(x=>x<0))return [0,0,0];
 const z=Array(F.length).fill(0),count=[0,0,0];
 function go(l,b0){
 if(l<ch.length){const k=ch[l],[i,j]=F[k];for(let x=0;x<=cap[k];x++){z[k]=x;const b=b0.slice();b[i]-=x;b[j]+=x;go(l+1,b);}return;}
 const b=b0.slice();for(const [k,a] of ord){const [i,j]=F[k],x=a===i?b[a]:-b[a];if(x<0||x>cap[k])return;z[k]=x;b[i]-=x;b[j]+=x;}if(b.some(x=>x))return;
 count[0]++;const y=v(z.map((x,k)=>d[k]+M*x));if(y%169===0)count[1]++;if(y===0)count[2]++;
 }go(0,b);return count;
}
const first=[null,null,null],prev=[null,null,null];
const h=[...new Set(d.flatMap((r,k)=>Array.from({length:12},(_,j)=>r+sign[k]+j*M)))].sort((a,b)=>a-b);
for(const H of h){const s=solve(H);for(let k=0;k<3;k++)if(!first[k]&&s[k]){first[k]=[H,s[k]];prev[k]=solve(H-1)[k];}if(first.every(Boolean))break;}
return {first,prev};
};
const got=T.map(({E,W},i)=>W.map(w=>scan(E,w,B[i])));
if(JSON.stringify(got)!==JSON.stringify(expected))throw Error("height census");
```

## Allowing two reversals on any support changes the winner

The table above uses *fewest reversals within each support*. Now apply a common budget regardless of that support's minimum. Keep the same three named supports and same local digits. For a correction residue r in the original orientation, allow a signed integer z, now with
```
ceil((-H−1−r)/1053) ≤ z ≤ floor((H−1−r)/1053).
```
The final weight is 1+r+1053z and is never zero (it is 1 mod 3). Count it as reversed exactly when it is negative. The vertex demands and rank test are unchanged. The previous cut interval proof and forest elimination therefore give an exact exhaustive search under any reversal budget.

| 13-adic precision | No reversals | At most two reversals, any named support | No cap on reversals |
|---|---:|---:|---:|
| 13 | 1678 | **859** (5+1, 2 reversals) | **506** (5+1, 7 reversals) |
| 169 | 2731 | **1678** (5+1, 2 reversals) | **859** (5+1, 4 reversals) |
| 2197 | 4018 | **1912** (5+1, 2 reversals) | **1405** (4+2, 5 reversals) |

Each bold optimum has a unique minimizing table over the three named supports. These are finite height tradeoffs, not global claims over unmarked positions or higher precision. The baseline bound 2380 from above lets the replay discard a support if it is infeasible by that height, without affecting global optimality. Sparse count arrays retain the exact number of reversals of each minimizer.

In the same JavaScript script as the previous block, append:
```js
const scanSigned=(E,flips,base)=>{
const M=1053,mod=(x,p)=>(x%p+p)%p,N=13,ff=new Set(flips.map(x=>x.join()));
const sign=E.map(e=>ff.has(e.join())?-1:1),F=E.map((e,k)=>sign[k]===1?e:e.slice().reverse());
const d=E.map(([i,j],k)=>{
 const e=base.find(x=>x.i===i&&x.j===j),[a,b=1]=e.w.split("/").map(Number),u=[...Array(81).keys()].find(u=>b*u%81===1);
 const t=mod(e.sign*sign[k]*a*u,81);for(let r=t;r<M;r+=81)if(r%13===0)return r;throw Error("CRT");
});
const b=Array(N).fill(0);F.forEach(([i,j],k)=>{b[i]-=d[k]/M;b[j]+=d[k]/M;});for(let i=0;i<N;i++){if(Math.abs(b[i]-Math.round(b[i]))>1e-9)throw Error("b");b[i]=Math.round(b[i]);}
const R=Array.from({length:N},(_,i)=>i),root=i=>{while(R[i]!==i)i=R[i];return i;};let tree=[],ch=[];
F.forEach(([i,j],k)=>{const a=root(i),b=root(j);if(a===b)ch.push(k);else{tree.push(k);R[a]=b}});
const ord=[];let TT=tree.slice();while(TT.length){const v=Array(N).fill(0);for(const k of TT){v[F[k][0]]++;v[F[k][1]]++;}const a=v.indexOf(1),k=TT.find(k=>F[k].includes(a));ord.push([k,a]);TT=TT.filter(i=>i!==k);}
const A=Array.from({length:12},(_,i)=>Array.from({length:12},(_,j)=>i===j?0:[1,3,7,8,9,11].includes(mod(j-i,13))?1:-1));
const q=2197,inv=new Int32Array(q);for(let i=1;i<q;i++)if(i%13)for(let j=1;j<q;j++)if(i*j%q===1){inv[i]=j;break;}
function v(x){const C=A.map(r=>r.slice());F.forEach(([i,j],k)=>{if(i<12&&j<12){C[i][j]+=x[k];C[j][i]-=x[k];}});for(let k=0;k<10;k+=2){
 let t=k+1;while(t<12&&C[k][t]%13===0)t++;if(t===12)throw Error("zero pivot");
 if(t!==k+1){[C[t],C[k+1]]=[C[k+1],C[t]];for(const r of C)[r[t],r[k+1]]=[r[k+1],r[t]];}
 const u=inv[mod(C[k][k+1],q)];
 for(let i=k+2;i<12;i++)for(let j=i+1;j<12;j++){C[i][j]=mod(C[i][j]+u*(C[k+1][i]*C[k][j]-C[k][i]*C[k+1][j]),q);C[j][i]=-C[i][j];}
 }return C[10][11];}
function solve(H){
 const cap=d.map((x,k)=>Math.floor((H-1-x)/M)), low=d.map((x,k)=>Math.ceil((-H-1-x)/M));if(cap.some((x,k)=>x<low[k]))return [[],[],[]];
 const z=Array(F.length).fill(0),count=[[],[],[]];
 function go(l,b0){
 if(l<ch.length){const k=ch[l],[i,j]=F[k];for(let x=low[k];x<=cap[k];x++){z[k]=x;const b=b0.slice();b[i]-=x;b[j]+=x;go(l+1,b);}return;}
 const b=b0.slice();for(const [k,a] of ord){const [i,j]=F[k],x=a===i?b[a]:-b[a];if(x<low[k]||x>cap[k])return;z[k]=x;b[i]-=x;b[j]+=x;}if(b.some(x=>x))return;
 const xs=z.map((x,k)=>d[k]+M*x),f=xs.filter(x=>x+1<0).length;count[0][f]=(count[0][f]||0)+1;const y=v(xs);if(y%169===0)count[1][f]=(count[1][f]||0)+1;if(y===0)count[2][f]=(count[2][f]||0)+1;
 }go(0,b);return count;
}
const out=[[0,0,0],[0,0,0]],memo=new Map();
function get(h){if(!memo.has(h))memo.set(h,solve(h));return memo.get(h);}
for(let m=0;m<2;m++)for(let k=0;k<3;k++){const ok=h=>get(h)[k].slice(0,m===0?3:17).some(Boolean);let l=0,h=2380;if(!ok(h)){out[m][k]=null;continue;}while(l+1<h){const b=(l+h)>>1;if(ok(b))h=b;else l=b;}out[m][k]=[h,get(h)[k].slice(0,m===0?3:17)];}
return out;
};
const expectedSigned=[[[[2380,[null,null,8]],[2380,[null,null,2]],[2380,[null,null,2]]],[[701,[null,null,null,null,null,null,null,1]],[1093,[null,null,null,null,null,null,1]],[1405,[null,null,null,null,null,1]]]],[[[859,[null,null,1]],[1678,[null,null,1]],[1912,[null,null,1]]],[[506,[null,null,null,null,null,null,null,1]],[859,[null,null,null,1]],[1559,[null,null,null,null,null,null,null,null,null,1]]]],[[[2029,[null,null,2]],[2029,[null,null,1]],null],[[584,[null,null,null,null,null,null,null,1]],[976,[null,null,null,null,1]],[1522,[null,null,null,null,null,null,null,null,1]]]]];
const gotSigned=T.map(({E},i)=>scanSigned(E,[],B[i]));
if(JSON.stringify(gotSigned)!==JSON.stringify(expectedSigned))throw Error("signed height census");
```
