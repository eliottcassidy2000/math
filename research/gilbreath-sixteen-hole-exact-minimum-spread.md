# Exact minimum spread for the fixed sixteen-hole wheel conflict

**The minimum is 11,305,911,338,403,810**, with starts in label order
```
3183062981861394
11305911338403810
4078235615937114
0
6547282654817662
```
The order is 4,1,3,5,2 (one-based labels). The minimizer is unique after translation. This fixes [Shannon's tapes, sixteen named holes and relative seam at 131](https://github.com/eliottcassidy2000/math/blob/0057bc84077c1e6d3b06c0281e94250d34872557/research/shannon-gilbreath-sixteen-hole-mixed-five-tape-conflict.md), requires 131 to be the *only* saturated prime, and allows arbitrary tape order. No assertion of consecutive-prime occurrence or about other seam choices.

## From a digit product to unions of boxes

[Euler tested every lift digit tuple below three CRT periods](https://github.com/eliottcassidy2000/math/blob/773945009cc65ddd32a5660ba72981a6c020ad59/research/euler-gilbreath-sixteen-hole-three-period-exclusion.md); the [previous bracket](https://github.com/eliottcassidy2000/math/blob/29536bd8d1cedfb817162ee791f556000490bb7b/research/gilbreath-sixteen-hole-spread-bracket.md) gives the low-wheel CRT classes. For each CRT class and proposed leftmost label z, let u_i be the canonical relative start in [0,M), M=972116695660110. At spread at most the displayed witness, a start is u_i+Mk for k in one explicitly bounded interval of at most 12 digits, with leftmost start zero.

At prime p, let R_i(p) be the missing residues of the augmented block i. Choose a common missed residue r from R_z(p). The independently allowed digits in coordinate i are exactly those with (r-u_i-Mk) mod p in R_i(p). Hence the p-test is a **union of Cartesian boxes in digit space**; intersection with a box from any other prime amounts to four bitwise intersections. An empty coordinate kills the entire branch. This tests the product without enumerating its tuples. Multiple missing residues may create duplicate leaves; the final starts are deduplicated.

The 1,749,600 initial boxes become 7,109,849 at 41, 365,153 at 43, 19,736 at 47, 846 at 53, 136 at 59, 48 at 61, 4 at 67 and 4 at 71. The last four boxes all consist of the same single named start vector, which passes the remaining wheels through 251. Larger primes cannot saturate a 251-element board. At 131, each hole owns a different missing residue of the marks; deleting any one reopens it. Thus the candidate is a minimal conflict. The source below checks the exact minimum, uniqueness and the upper witness independently. The normalized residues and digits give even integer starts (mod 2), so all Number calculations on the candidate starts are exact below 2^54.

```js
const T=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294]];
const h=[[0,142],[0,150],[1,210],[0,162],[2,150],[1,234],[2,162],[4,200],[1,130],[0,82],[2,58],[2,190],[1,142],[1,150],[4,228],[3,126]],s=[0,76,26,129,5];
const solve=function run(T,h,s){
const U=T.map((b,i)=>[...b,...h.filter(([j])=>j===i).map(([,x])=>x)]);
const miss=p=>U.map(b=>Array.from({length:p},(_,r)=>r).filter(r=>!b.some(x=>x%p===r)));
let M=131;const levels=[];
for(const p of [2,3,5,7,11,13,17,19,23,29,31,37]){
 const ms=miss(p);
 function vectors(v){if(v.length===5)return [v];return ms[v.length].flatMap(x=>vectors([...v,(v[0]-x+p)%p]));}
 const vs=[...new Set(ms[0].flatMap(r=>vectors([r])).map(v=>[0,...v.slice(1)].join()))].map(s=>s.split(",").map(Number));
 let inv=1;while(M*inv%p!==1)inv++;
 levels.push({p,vs,M,inv});M*=p;
}
const goal=11305911338403810,K=Math.floor(goal/M)+1;
const P=Array.from({length:211},(_,i)=>41+i).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p!==131});
const tables=P.slice(0,8).map(p=>{
 const m=miss(p), step=M%p;
 return [p,m,m.map(a=>Array.from({length:p},(_,b)=>Array.from({length:p},(_,r)=>{
  let v=0;for(let k=0;k<K;k++)if(a.includes((r-b-k*step+K*p)%p))v|=1<<k;return v;
 })))];
});
const rest=P.slice(8).map(p=>[p,miss(p).map(a=>new Set(a))]);
let best=null, paths=Array(9).fill(0), hits=0, distinct=new Set();
function finish(u,ids,a,b,c,d){
 for(let A=a;A;A&=A-1)for(let B=b;B;B&=B-1)for(let C=c;C;C&=C-1)for(let D=d;D;D&=D-1){
  const ds=[A,B,C,D].map(X=>31-Math.clz32(X&-X)),v=u.slice();
  for(let i=0;i<4;i++)v[ids[i]]+=M*ds[i];
  const max=Math.max(...v);
  if(max>goal)continue;
  hits++;distinct.add(v.join());
  if(rest.some(([p,m])=>!Array.from(m[ids[4]]).some(r=>ids.slice(0,4).every(j=>m[j].has((r-v[j]%p+p)%p)))))continue;
  if(best===null||max<Math.max(...best))best=v;
 }
}
function walk(l,u,ids,a,b,c,d){
 paths[l]++;if(l===8)return finish(u,ids,a,b,c,d);
 const [p,ms,B]=tables[l],i=ids[0],j=ids[1],k=ids[2],m=ids[3];
 const E=B[i][u[i]%p],F=B[j][u[j]%p],G=B[k][u[k]%p],H=B[m][u[m]%p];
 for(const r of ms[ids[4]]){const aa=a&E[r];if(!aa)continue;const bb=b&F[r];if(!bb)continue;const cc=c&G[r];if(!cc)continue;const dd=d&H[r];if(dd)walk(l+1,u,ids,aa,bb,cc,dd);}
}
function rec(i,d){
 if(i===levels.length){
  for(let z=0;z<5;z++){
   const ids=[0,1,2,3,4].filter(j=>j!==z).concat(z),u=d.map(x=>(x-d[z]+M)%M);
   const [a,b,c,e]=ids.slice(0,4).map(j=>(1<<(Math.floor((goal-u[j])/M)+1))-1);
   walk(0,u,ids,a,b,c,e);
  }
  return;
 }
 const {p,vs,M:m,inv}=levels[i];
 for(const v of vs)rec(i+1,d.map((x,j)=>x+m*((v[j]-x%p+p)*inv%p)));
}
rec(0,s);return {K,M,paths,best,hits,distinct:distinct.size};
};
const out=solve(T,h,s);
const expected=[3183062981861394,11305911338403810,4078235615937114,0,6547282654817662];
if(String(out.best)!==String(expected)||out.distinct!==1||String(out.paths)!=="1749600,7109849,365153,19736,846,136,48,4,4")throw Error("minimum replay");
const d=["3183062981861394","11305911338403810","4078235615937114","0","6547282654817662"].map(BigInt);
const A=T.flatMap((b,i)=>b.map(x=>d[i]+BigInt(x))),H=h.map(([i,x])=>d[i]+BigInt(x));
const P=Array.from({length:250},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true});
const bad=B=>P.filter(p=>new Set(B.map(x=>x%BigInt(p))).size===p);
if(String(d.map(x=>Number((x-d[0]+131n*10n**16n)%131n)))!==String(s)||
   new Set([...A,...H]).size!==251 || String(bad([...A,...H]))!=="131" ||
   H.some((_,i)=>bad([...A,...H.filter((_,j)=>i!==j)]).length))throw Error("upper replay");
console.log(out);
```
