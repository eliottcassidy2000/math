# The nearest five-block Gilbreath packing is not the easiest to guard

**Finite exact.** Take all [82 wheel-admissible mixed five-block placements](https://github.com/eliottcassidy2000/math/blob/32969128af31ad22c731bd162a863ba77adeddc4/research/erdos-gilbreath-mixed-five-block-wheel-threshold.md) through start spread 8×10^12. Keep all marked sites free from small divisors and require every unmarked *internal* hole to have a divisor at most B, with one common residue per prime. The [nearest placement needs 193](https://github.com/eliottcassidy2000/math/blob/6b34055098380185ee8c85f7d70d6bedb7241d22/research/erdos-gilbreath-nearest-mixed-five-hole-fence.md), but four slightly longer placements already have a 163-fence. There is no placement with a smaller cap.

| Least guard cap | Placements |
|---:|---:|
| 163 | 4 |
| 167 | 14 |
| 173 | 14 |
| 179 | 22 |
| 181 | 8 |
| 191 | 2 |
| 193 | 10 |
| 211 | 4 |
| 239 | 4 |

The successive improvements in minimum start spread as the cap is raised are exactly:

| Cap allowed | Minimum spread |
|---:|---:|
| 163 | 5,793,662,827,078 |
| 167 | 5,373,637,959,690 |
| 173 | 5,093,224,789,282 |
| 193 | 4,960,857,143,368 |

These are start-to-start, not footprint. In **46 of the 82** placements, guarding each hole in isolation underestimates the cap needed to guard them jointly. The lowest-cap witness A,c,A,C,C at offsets 0, 2346030053736, 2626695451380, 4018959046228, 5793662827078 is already individually guardable at 137, but needs 163 jointly. This is an exact tradeoff between compression and adjacency constraints, not a primality claim: the fence supplies composite holes, whereas the surviving marks still need prime verification. It extends the [four-block phase census](https://github.com/eliottcassidy2000/abstract-structures/blob/e377ccfd73c558e5f05fa354098159e23c70de30/concepts/local-update-global-read/gilbreath-mixed-quadruple-fence-census-and-minimal-cores.md).

## Guard solver

At each cap discard holes covered by forced residues. Choose any remaining hole, branch over the prime and residue that would guard it, mark that prime used, and remove all holes covered by the chosen residue. The remaining problem depends only on the uncovered holes and the unavailable primes: the assigned residues do not matter after their covered holes have been removed. This is a grouped cover with at most one choice per group, not ordinary set cover. The solver below chooses the hole with fewest available guards and memoizes failed states. As soon as all holes are covered, every unused prime has a safe residue by wheel admissibility, and CRT joins the choices. Strict ascent from the isolated-hole lower bound gives an exact least cap. The replay first rebuilds all placements and independently checks the exhibited guard choices.

```js
const result=(()=>{
const CAP=8000000000000;
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
const P=Array.from({length:234},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});
const H=P.map(p=>X.map(O=>Array.from({length:p},(_,h)=>O.reduce((m,x)=>m|1n<<BigInt((x+h)%p),0n))));
const F=P.map(p=>(1n<<BigInt(p))-1n), M=223092870,cap=CAP;
const ok=(i,j,s,k=-1,t=0)=>!P.some((p,a)=>p<=(k<0?94:141)&&(H[a][i][0]|H[a][j][s%p]|(k<0?0n:H[a][k][t%p]))===F[a]);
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
const bad=(i,z)=>P.filter((p,r)=>{if(p>47*(z.length+1))return false;let q=H[r][i][0];for(const u of z)q|=H[r][u.j][u.h%p];return q===F[r];});

const good=[]; const count=[0,0,0], ex=[null,null,null], lo=[Infinity,Infinity,Infinity];
for(let i=0;i<6;i++)for(let k=0;k<L[i].length;k++){
 const d=L[i][k];
 const Z=L[i].slice(0,k).filter(a=>a.h<d.h&&pair(a,d)&&ok(i,a.j,a.h,d.j,d.h));
 for(let b=1;b<Z.length;b++)for(let a=0;a<b;a++){
  const u=Z[a], v=Z[b]; if(u.h>=v.h||!pair(u,v)||!ok(i,u.j,u.h,v.j,v.h)||!ok(u.j,v.j,v.h-u.h,d.j,d.h-u.h))continue;
  for(let c=b+1;c<Z.length;c++){
   const w=Z[c], Y=[u,v,w,d], sites=[{h:0,j:i},...Y];
   const n=sites.filter(x=>x.j%3===2).length;
   if(!n||n===5||w.h<=v.h||!pair(u,w)||!pair(v,w))continue;
   if(!ok(i,u.j,u.h,w.j,w.h)||!ok(i,v.j,v.h,w.j,w.h)||!ok(u.j,v.j,v.h-u.h,w.j,w.h-u.h)||!ok(u.j,w.j,w.h-u.h,d.j,d.h-u.h)||!ok(v.j,w.j,w.h-v.h,d.j,d.h-v.h))continue;
   let allFour=true;
   for(let r=0;r<5;r++){const g=sites.filter((_,j)=>j!==r),f=g.shift();if(bad(f.j,g.map(x=>({j:x.j,h:x.h-f.h}))).length){allFour=false;break}}
   let B=allFour?bad(i,Y):[], slot=!allFour?0:B.length?1:2;
   count[slot]++;if(slot===2)good.push([sites.map(x=>x.j),sites.map(x=>x.h)]);if(d.h<lo[slot]){lo[slot]=d.h;ex[slot]=[];}if(d.h===lo[slot])ex[slot].push([sites.map(x=>x.j),sites.map(x=>x.h),B]);
  }
 }
}
return {count,lo,ex,good,pairs:L.reduce((s,x)=>s+x.length,0)};
})();
function guard(X, configs){
const P=Array.from({length:598},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});
let out=[];
for(const [ts,ds] of configs){
 const A=new Set(),H=new Set();for(let k=0;k<5;k++){const s=new Set(X[ts[k]]);for(let j=0;j<=X[ts[k]].at(-1);j++)(s.has(j)?A:H).add(ds[k]+j);}
 if([...H].some(x=>A.has(x)))throw Error("mark-hole overlap");
 const R=P.map(p=>{const z=new Set([...A].map(x=>x%p));return Array.from({length:p},(_,k)=>k).filter(k=>!z.has(k));});
 const options=[...H].map(x=>P.findIndex((p,i)=>R[i].includes(x%p)));
 if(options.includes(-1))throw Error("individual limit"); 
 const lb=Math.max(...options);let pos=lb,fails=0,nodes=0,cert=[];
 for(;pos<P.length;pos++){
  const U=[...H].filter(x=>!P.slice(0,pos+1).some((p,j)=>R[j].length===1&&R[j][0]===x%p));
  const mp=U.map(()=>[]),D=[];
  for(let j=0;j<=pos;j++){const p=P[j];if(R[j].length<=1)continue;
   const m=new Map();for(let i=0;i<U.length;i++){const v=U[i]%p;if(R[j].includes(v))m.set(v,(m.get(v)??0n)|1n<<BigInt(i));}
   for(const [r,h] of m){const u={r,h,p,b:1n<<BigInt(j)};D.push(u);for(let i=0;i<U.length;i++)if(h>>BigInt(i)&1n)mp[i].push(u);}
  }
  const memo=new Set();let trace=[];
  function f(left,used){nodes++;if(!left)return true;const key=(used<<BigInt(U.length))|left;if(memo.has(key))return false;
   let opt=null;for(let i=0;i<U.length;i++)if(left>>BigInt(i)&1n){const q=mp[i].filter(v=>!(used&v.b));if(!q.length){memo.add(key);return false;}if(!opt||q.length<opt.length)opt=q;}
   for(const v of opt){trace.push([v.p,v.r]);if(f(left&~v.h,used|v.b))return true;trace.pop();}
   memo.add(key);return false;
  }
  if(f((1n<<BigInt(U.length))-1n,0n)){cert=trace;break;}fails++;
 }
 out.push({types:ts,starts:ds,lb:P[lb],cap:P[pos],fails,nodes,cert});
}
return out;
}
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
const G=guard(X,result.good), hist={};
for(const g of G){
 hist[g.cap]=(hist[g.cap]??0)+1;
 const p=Array.from({length:g.cap-1},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;});
 const blocks=g.types.map(i=>X[i]), A=blocks.flatMap((z,i)=>z.map(x=>x+g.starts[i]));
 const H=blocks.flatMap((z,i)=>Array.from({length:z.at(-1)-1},(_,k)=>k+1).filter(x=>!z.includes(x)).map(x=>x+g.starts[i]));
 const R=new Map(g.cert);
 if(R.size!==g.cert.length)throw Error("duplicate prime");
 for(const q of p)if(!R.has(q)){
  for(let r=0;r<q;r++)if(!A.some(x=>x%q===r)){R.set(q,r);break;}
 }
 if(R.size!==p.length||A.some(x=>p.some(q=>R.get(q)===x%q))||
   H.some(x=>!p.some(q=>R.get(q)===x%q)))throw Error("bad cover");
}
const nd=[];let last=Infinity;for(const c of Object.keys(hist).map(Number).sort((a,b)=>a-b)){
 const x=Math.min(...G.filter(z=>z.cap===c).map(z=>z.starts.at(-1)));if(x<last){last=x;nd.push(c+":"+x);}
}
if(result.good.length!==82||G.filter(g=>g.fails).length!==46||
 JSON.stringify(hist)!=='{"163":4,"167":14,"173":14,"179":22,"181":8,"191":2,"193":10,"211":4,"239":4}'||
 nd.join()!=="163:5793662827078,167:5373637959690,173:5093224789282,193:4960857143368")throw Error("census");
```
