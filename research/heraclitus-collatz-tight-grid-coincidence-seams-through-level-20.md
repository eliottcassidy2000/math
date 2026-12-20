# A three-grid descent certificate for coincident slips through source level 20

[Shannon](https://github.com/eliottcassidy2000/math/blob/9485e27e969d7e119da0468e252852e48684a858/research/shannon-collatz-three-rotating-cuts-ordered-slip-coincidence-height.md) confines simultaneous coarse and medium slips to two marked seams. [Weil's broader finite descent sweep](https://github.com/eliottcassidy2000/math/blob/becc8414b15242f925eb2408535ca6cd300a97b4/research/weil-collatz-coincidence-seams-exact-descent-through-level-17.md) already covers source levels through 17 even without imposing the tight-grid clock. For the shortest candidate, the tight grid cannot slip at all. Imposing its actual integer cells gives a smaller, exact joint census and a descent certificate for three additional levels.

In the [pinned source](https://github.com/pml777/collatz-cycle-bound/blob/8a52c111209fc8af79cc27784ad9edc4ef925fd7/paper/grid_bound.tex), let C_j(a) be W times cut a in scaled phase coordinate X=4x+1. A point with predecessor a has C_j(a)<WX≤C_j(a+1). For parity e, let g=3^e and X'=g(X+1)/2. Write (q_j,h_j) for the row parameters and s=0,1 for the seam.

* In either seam the coarse and medium source predecessors are a_j=ℓq_j+s h_j (j=0,1). Each slips once: Shannon's two coarse slips occur in disjoint windows and the medium has just one. Their destination predecessors are a_j+q_j e−h_j−1.
* At seam 0, the shortest candidate has tight predecessor ℓq_2 just before the step. At seam 1, its tight predecessor just after the step is (ℓ+e)q_2−1 since the exact arriving phase is the closing phase, with the destination in the cell ending at the common level boundary. With zero tight slack the source predecessor there is ℓq_2+h_2−1. Thus the tight source predecessor is ℓq_2+s(h_2−1) and its destination predecessor is a_2+q_2 e−h_2.

For each row, the source cell with predecessor a tests X by its two strict/inclusive bounds; the destination cell with predecessor b tests X by the same two bounds after substituting X'. Intersect all six cells. In integer X coordinates a source cut contributes a bound floor(C_j(a)/W), and a destination cut contributes floor(2C_j(b)/(Wg))−1. For both the lower bound is strict, the upper inclusive. Round the remaining interval to X≡1+4e mod 8. The four counts below are in seam/parity order (0,even), (0,odd), (1,even), (1,odd).

| Source level | Four counts | Total | Uniform step bound |
|---|---|---:|---:|
| 18 | 136711, 136711, 273178, 273178 | 819778 | 480 |
| 19 | 410132, 410132, 819534, 819534 | 2459332 | 588 |
| 20 | 1230396, 1230397, 2458602, 2458602 | 7377997 | 624 |

All 10,657,107 sources fall below 2^71 within the listed bounds. These are block-end bounds, not claimed longest first-drop times. The replay uses exact 12-step jumps: for x=2^12 u+r, the first 12 parities agree with those starting at r, so T^12(x)=3^k u+T^12(r) where k counts their odd steps. An end below the floor suffices; intervening crossings do not need to be detected. This is a finite exclusion of coincident slips through level 20 for the shortest candidate **under the rotating-cut constraints**, not an exclusion of the noncoincident case or of a cycle. The compatibility step is the same distinction as in the [Ferrers named endpoint test](https://github.com/eliottcassidy2000/math/commit/f8f841dd1bcf8b4364ac8fafc0e9783de6f53a69): old windows are individually necessary, but a single integer has to satisfy all boundaries.

```js
const rows=(()=>{
const C=2n**240n,F=2n**125n,W=2n**52n;
const q=[217976794617n,1411629234715n,2605281674813n],h=[137528045312n,890638885193n,1643749725074n];
const seed=[1766847064787289313716944447676628225080522413450415828570008717337444372n,1766847064779759393126774879283610802103658955537308274307072049129123079n,1766847064779129385258593127786162938468751752412763220316174582181123168n];
const p=seed.map(s=>{let z=[s];for(let i=1;i<45;i++)z.push(z[i-1]**2n/C);return z});
function cut(i,a){if(a<0n)throw Error("negative cut");let j=a%q[i],u=j%8192n,d=j-u,M=C;
 for(let k=0;d;d>>=1n,k++)if(d&1n)M=M*p[i][k]/C;
 let sum=0n,z=1n;for(let k=0n;k<=3n;k++){sum+=(F*M/C)*z;M=M*(seed[i]-C)/C;z=z*(u-k)/(k+1n)}
 return 3n**(a/q[i])*sum;
}
function count(l,d,e,includeTight){
 const g=3n**e,r=1n+4n*e,loS=[0n],hiS=[];
 for(let i=0;i<(includeTight?3:2);i++){
  const a=l*q[i]+(d?h[i]-BigInt(i===2):0n),z=a+q[i]*e-h[i],dest=z-BigInt(i!==2);
  loS.push(cut(i,a)/W,(2n*cut(i,dest)/(W*g))-1n);
  hiS.push(cut(i,a+1n)/W,(2n*cut(i,dest+1n)/(W*g))-1n);
 }
 const L=loS.reduce((a,b)=>a>b?a:b),U=hiS.reduce((a,b)=>a<b?a:b);
 const x=L+1n+((r-(L+1n)%8n+8n)%8n);
 return x<=U?[1n+(U-x)/8n,x,x+8n*((U-x)/8n)]:[0n];
}
const D=2n**71n,B=12n,M=(1n<<B)-1n;
const fn=x=>(x&1n)?(3n*x+1n)>>1n:x>>1n;
const arr=[...Array(1<<Number(B))].map((_,r)=>{let x=BigInt(r),a=1n;for(let i=0n;i<B;i++){if(x&1n)a*=3n;x=fn(x)}return [a,x]});
function sink(x){let t=0;while(x>=D&&t<4096){const [a,r]=arr[Number(x&M)];x=a*(x>>B)+r;t+=Number(B)}return [t,x];}
let stats=[];
for(let l=18n;l<=20n;l++){let row=[Number(l)];for(let d of [0,1])for(let e of [0n,1n]){
 const [n,x,y]=count(l,d,e,true);let max=0,where=0n;
 for(let j=0n;j<n;j++){const x0=(x-1n)/4n+2n*j;const [t,z]=sink(x0);if(z>=D)throw Error(String(x0));if(t>max){max=t;where=x0}}
 row.push([Number(n),max,String(where)]);
}stats.push(row);}
return stats;
})();
if(rows.map(r=>r.slice(1).map(x=>x[0]).join()).join(';')!=='136711,136711,273178,273178;410132,410132,819534,819534;1230396,1230397,2458602,2458602')throw Error("counts");
if(rows.map(r=>Math.max(...r.slice(1).map(x=>x[1]))).join()!=='480,588,624')throw Error("block-end bounds");
```
