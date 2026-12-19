# Eight prime tests are necessary for the mixed four-block frontier up to a trillion

The [mixed four-way threshold](https://github.com/eliottcassidy2000/math/blob/ae9d716773406cdbea59182b58d98dfc6cded47d/research/hadamard-gilbreath-mixed-four-way-obstruction.md) detects the first false positive of checking all triples. Extending the exact enumeration to first-to-last start separation at most 10¹² yields **91** mixed quadruples that pass all triples. Of these, 26 pass the full wheel and 65 fail. Conditional on having checked all triples, the unique minimum fixed set of additional *individual prime tests* is

    {41,47,53,59,61,67,73,83}.

Each of these eight primes is the **sole** blocker of at least one remaining quadruple. Prime 71 also blocks some quadruples but never by itself, and every configuration it blocks is caught by this eight-prime set. This is a minimum set of separately named wheel checks, not a lower bound on arbitrary pooled queries.

| Sole blocking prime | First start separation where it is the sole blocker | Quadruples it alone blocks |
|---:|---:|---:|
| 53 | 396,227,504,302 | 16 |
| 47 | 676,849,200,396 | 2 |
| 59 | 719,251,412,880 | 10 |
| 61 | 873,408,586,050 | 6 |
| 83 | 894,423,755,468 | 2 |
| 67 | 951,044,904,810 | 6 |
| 41 | 958,228,316,288 | 2 |
| 73 | 989,044,266,714 | 8 |

The first single-prime failure uses b,c,A,C at starts 0,68,771,610,780; 115,635,680,664; 396,227,504,302 (with the initial 0 included). The earlier 53-and-59 obstruction is not indicative of every later quartet.

## The apparent orientation advantage disappears if one measures the full footprint

The minimum jointly admissible **start-to-start** spread is 387,720,840,876 and is attained by one ordered quadruple, A,A,c,c. Reflecting the whole marked interval produces C,C,a,a, with start spread 387,720,840,878. Its last block is two units shorter than before. Thus both realize the same **physical footprint**, 387,720,841,170 from first marked point to last marked point, and no other quadruple realizes it. Reflection preserves every prime-wheel test: the occupied set in each residue field is reflected and translated. More generally reflection changes start spread by the last width minus the first width, not necessarily by zero. The two known first four-way failures both have long blocks at the ends, so their start spread and footprint each tie under reflection.

## Replay

The parent tape lists are ordered A,B,C,a,b,c. Pair displacements are enumerated through 10¹² in **all** allowed CRT classes through 23; overlapping windows must agree literally. As in the parent scan, the triples are tested individually before the union. At most 188 sites are marked, so testing primes through 181 is complete. The finite table is a wheel statement for starts above those primes; it is not evidence that any positive configuration occurs on consecutive primes.

```js
const result=(()=>{
const CAP=1000000000000;
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
const P=Array.from({length:187},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});
const H=P.map(p=>X.map(O=>Array.from({length:p},(_,h)=>O.reduce((m,x)=>m|1n<<BigInt((x+h)%p),0n))));
const F=P.map(p=>(1n<<BigInt(p))-1n), M=223092870,cap=CAP;
const ok=(i,j,s,k=-1,t=0)=>!P.some((p,a)=>(H[a][i][0]|H[a][j][s%p]|(k<0?0n:H[a][k][t%p]))===F[a]);
function res(i,j){
 let a=[0],m=1;
 for(let z=0;P[z]<=23;z++){
  const p=P[z],tmp=[];
  for(const old of a)for(let n=0;n<p;n++){const k=old+n*m;
   if((H[z][i][0]|H[z][j][k%p])!==F[z])tmp.push(k);}
  a=tmp;m*=p;
 }
 return a;
}
const adj=[];
for(let i=0;i<6;i++)for(let j=0;j<6;j++){
 const arr=[];
 for(const a of res(i,j))for(let h=a||M;h<=cap;h+=M)if(ok(i,j,h)){
  const v=X[i].at(-1);
  if(h<=v&&String(X[i].filter(x=>x>=h))!==String(X[j].map(x=>x+h).filter(x=>x<=v)))continue;
  arr.push(h);
 }
 adj.push(arr);
}
const L=X.map((_,i)=>X.flatMap((_,j)=>adj[6*i+j].map(h=>({j,h}))).sort((a,b)=>a.h-b.h));
const E=adj.map(a=>new Set(a)); const pair=(u,v)=>E[6*u.j+v.j].has(v.h-u.h);
const bad=(i,z)=>P.filter((p,r)=>{let q=H[r][i][0];for(const u of z)q|=H[r][u.j][u.h%p];return q===F[r];});
let bucket={},ct=[0,0], hit=[], good=[];
for(let i=0;i<6;i++)for(let k=0;k<L[i].length;k++){
 const d=L[i][k];
 const Z=L[i].slice(0,k).filter(a=>a.h<d.h&&pair(a,d)&&ok(i,a.j,a.h,d.j,d.h));
 for(let b=1;b<Z.length;b++)for(let a=0;a<b;a++){
  const u=Z[a],v=Z[b],z=[u,v,d], n=+(i%3===2)+z.filter(x=>x.j%3===2).length;
  if(!n||n===4||u.h===v.h||!pair(u,v)||!ok(i,u.j,u.h,v.j,v.h)||!ok(u.j,v.j,v.h-u.h,d.j,d.h-u.h))continue;
  const B=bad(i,z),r=[d.h,[i,...z.map(x=>x.j)],[0,...z.map(x=>x.h)],B,n];ct[+!!B.length]++;
  if(B.length){const y=String(B);(bucket[y]??={n:0,min:null}).n++;if(!bucket[y].min||bucket[y].min[0]>d.h)bucket[y].min=r;hit.push(r);}else good.push(r);
 }
}
return {ct,bucket,good,hit,pairs:L.reduce((s,x)=>s+x.length,0)};
})();
const {ct,bucket,good,hit,pairs}=result;
if(ct.join()!=="26,65"||pairs!==1755)throw Error("census");
const S=[41,47,53,59,61,67,73,83];
if(S.some(p=>!bucket[p])||Object.keys(bucket).filter(k=>!k.includes(",")).sort().join()!==S.join()||
 hit.some(x=>!x[3].some(p=>S.includes(p))))throw Error("test budget");
const old=x=>x[0]+(x[1].at(-1)%3===2?294:292);
const m=Math.min(...good.map(old)),G=good.filter(x=>old(x)===m);
if(m!==387720841170||G.length!==2||G.map(x=>x[0]).sort().join()!=="387720840876,387720840878")throw Error("footprint");
```
