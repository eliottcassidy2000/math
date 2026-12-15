# Fixed ternary seam fault prices on five labels

The [clean ternary decoder](https://github.com/eliottcassidy2000/math/blob/ab1ab08b4e09aa81517de3482eeefd44afab7895/research/tournament_mod3_seams_reconstruct_without_exact_upgrade_20261215.md) needs ten fixed or eight adaptive replies. The exact fixed-bank budgets for clean, one erasure, and one adversarial wrong reply are **10, 11, 15**. The respective numbers of optimal banks are 1518, 30, and 1. Two erasures also require 15. The full bank has distance three, so it cannot handle a lie and an erasure together. This uses distinct seams and ternary residues; no trusted preliminary parity bank is assumed.

Proof by exact support enumeration: form the 13,229 distinct nonzero 15-bit difference supports from pairs of labeled tournaments (equivalently the supports of nonzero words of the ternary linear seam code, since every ternary input is a binary difference). A bank fails a distance demand d precisely when some difference support meets it in fewer than d positions. For each support mark its complement with up to d−1 of the support positions restored, and take downward closure. Minimum cardinality over the surviving masks is then the exact price. The full-bank distance-three witness is a star cut and its converse: all seams containing the star center agree, and the other four labels give just three seams.

```js
function foo(){const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);const S=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){let U=E[i],V=E[j];if(!U.some(x=>V.includes(x)))S.push(E.map(([a,b],k)=>((U.includes(a)&&V.includes(b))||(U.includes(b)&&V.includes(a)))?k:-1).filter(v=>v>=0));}
const A=[];for(let x=0;x<1024;x++){const q=S.map(r=>r.reduce((s,j)=>s+(x>>j&1),0));A.push(q);}

const masks=new Set(),U=(1<<15)-1;for(let x=0;x<1024;x++)for(let y=x+1;y<1024;y++){let z=0;for(let j=0;j<15;j++)if((A[x][j]-A[y][j])%3!==0)z|=1<<j;masks.add(z);}
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const result=[];for(let d=1;d<=3;d++){const bad=new Uint8Array(1<<15);for(const s of masks){const k=U^s;bad[k]=1;if(d>=2)for(let t=s;t;t&=t-1){const a=t&-t;bad[k|a]=1;if(d>=3)for(let u=t^a;u;u&=u-1)bad[k|a|(u&-u)]=1;}}
for(let j=0;j<15;j++)for(let m=0;m<=U;m++)if(!(m>>j&1))bad[m]|=bad[m|1<<j];
let min=16,cnt=0;for(let m=0;m<=U;m++)if(!bad[m]){let z=pc(m);if(z<min){min=z;cnt=0;}if(z===min)cnt++;}
result.push([d,min,cnt]);}return {supports:masks.size,result}}
console.log(foo());
```
