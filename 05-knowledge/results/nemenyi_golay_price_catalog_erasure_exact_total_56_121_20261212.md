# The cheapest Golay price catalog costs 56, or 121 with one erasure

2026-12-12. [Hardy's six-price theorem](https://github.com/eliottcassidy2000/math/commit/02f6b357677e77a43a9475a6bf2bebecdfb0ff20) uses one catalog of positive prices (leaf count x, off-center output y, nonzero carry z) to uniquely select every one of the [3,732 efficient triples](https://github.com/eliottcassidy2000/math/commit/058f6eb5f267b3433e888fe9140cf616824131e3) at its respective target. Here two price vectors on the same ray count as the same reading. For integers use primitive positive representatives and charge x+y+z.

| Requirement | Minimum catalog size | Minimum sum at that size | Minimum largest individual sum |
| --- | ---: | ---: | ---: |
| All efficient triples | 6 | 56 (unique minimum catalog) | 21 |
| Survive any one deleted price | 12 | 121 (six minimum catalogs) | 22 |

The unique cheapest six-catalog is (1,1,19), (2,1,2), (1,1,3), (2,1,8), (2,4,1), (1,4,2). One cheapest erasure-resistant choice is its union with (1,1,20), (3,1,2), (1,2,4), (3,1,10), (2,3,1), (1,7,2). These are distinct readings, not duplicate copies of one circuit.

**Real lower bound and fractional control.** Hardy gives six required corners whose strict price regions are pairwise disjoint. To survive r−1 deletions each must receive at least r readings, so at least 6r prices are needed, even over the reals. This is sharp for every r: perturb each of Hardy's six prices in its open joint winning region, choosing r distinct positive rational rays there and clearing denominators. The same disjoint regions show that for *any* probability law on positive prices, the worst target-corner exposure probability is at most 1/6. Uniform choice from Hardy's catalog attains 1/6. This is a finite pricing counterpart to [the current Erdős #592 fractional palette](https://github.com/eliottcassidy2000/math/commit/b215852b8a220fc0b25b5a421788c80a6fcc5baa), not a palette on Darby's graph. The doubling-of-size argument also matches the architecture of the earlier [510-row Nim erasure certificate](https://github.com/eliottcassidy2000/math/commit/cabf7ca42561195cb5dde3ab41dd1b4b85e6f9cb), though its readings are different objects.

**Integer lower bounds.** Two target orbits force z>9(x+y) for a required corner. This is inside the first of Hardy's six disjoint regions, z>3(x+y). In a minimum-size bank every slot is assigned to a required region: one per region, or two for one deletion. Hence the first region must supply one or two prices satisfying the stronger inequality. At height 21 it supplies only (1,1,19), proving height ≥22 for distinct readings after one erasure.

For total costs, compress identical sorted frontiers: there are 68 nonsingleton types with 169 price requirements. Singleton frontiers are automatic. A price marks the corners on which it strictly wins. At size 6 enumerate one price per region. At size 12 enumerate unordered pairs per region, remembering which requirements are marked once and which twice. For 12 slots the cheapest primitive pairs by region cost (43,11,12,17,13,15), summing to 111. In any candidate of cost ≤121 a pair can exceed its own lower bound by at most 10. Each constituent is bounded by that pair's limit minus the cheapest constituent in its region, so the enumeration through sum 40 includes every relevant price. The same argument for six slots, with regional minima (21,5,5,7,6,7) and budget 56, gives a smaller bound. The branch test uses the union of all attainable one- and two-marks from unprocessed regions, an optimistic bound that cannot prune a solution. The replay verifies the concrete 12-bank against every uncompressed corner as well.

## Replay
```js
const N=2047,poly=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
const zeta=[1];for(let i=0;i<22;i++){let t=zeta.at(-1)<<1;if(t>>11)t^=poly;zeta.push(t);}
const z=zeta[1]^zeta[22];
function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a>>11)a^=poly;}return c;}
const log=Array(2048).fill(-1);for(let i=0,w=1;i<N;i++,w=mul(w,z))log[w]=i;
const zero=Array(N).fill(false),orbit=[];
for(let a=0;a<23;a++){
 if(a===0)zero[log[zeta[a]]]=true;
 for(let b=a+1;b<23;b++){
  if((a+b)%23===0)zero[log[zeta[a]^zeta[b]]]=true;
  for(let c=b+1;c<23;c++)if((a+b+c)%23===0)zero[log[zeta[a]^zeta[b]^zeta[c]]]=true;
 }
}
const leaves=Array.from({length:11},(_,i)=>1<<i);
const pc=n=>{let s=0;while(n){n&=n-1;s++;}return s;};
const add=(x,y)=>(x+y)%N;

const at=Array.from({length:N},()=>-1);
for(let a=0;a<23;a++){
 at[log[zeta[a]]]=a;
 for(let b=a+1;b<23;b++){
  at[log[zeta[a]^zeta[b]]]=(12*(a+b))%23;
  for(let c=b+1;c<23;c++)at[log[zeta[a]^zeta[b]^zeta[c]]]=(8*(a+b+c))%23;
 }
}
const bag=Array.from({length:N},()=>[]), layers=[[],[]],done=[];
function put(s,n,o,c){
 const b=bag[s];
 if(b.some(t=>t.n<=n&&t.o<=o&&t.c<=c))return;
 for(let i=b.length-1;i>=0;i--)if(n<=b[i].n&&o<=b[i].o&&c<=b[i].c){
   if(b[i].final)throw Error("late"); b[i].live=false;b.splice(i,1);
 }
 const t={s,n,o,c,live:true};
 b.push(t);(layers[n]??=[]).push(t);
}
for(const s of leaves)put(s,1,0,0);
let joins=0;
for(let n=1;n<layers.length;n++)for(const x of layers[n]??[])if(x.live){
  x.final=true;done.push(x);
  for(const y of done){
    const s=add(x.s,y.s);
    put(s,n+y.n,x.o+y.o+ +!zero[s],x.c+y.c+ +(at[s]!==((at[x.s]+at[y.s])%23)));
    joins++;
  }
}

const gcd=(a,b)=>b?gcd(b,a%b):a;
const reg=(x,y,z)=>z>3*(x+y)?0:y<z&&z<x+y?1:x+y<z&&z<2*(x+y)?2:2*(x+y)<z&&z<3*(x+y)?3:2*z<y&&z<x?4:x<z&&x+z<y?5:6;
const groups=Array.from({length:7},()=>[]),pf=new Map();
for(const b of bag){ const v=b.map(t=>[t.n,t.o,t.c]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2]);pf.set(JSON.stringify(v),v);}
const reps=[...pf.values()].filter(b=>b.length>1);let universe=0n, ord=[];
for(const b of reps){ord.push(universe);universe+=BigInt(b.length);}
const all=(1n<<universe)-1n;
function cov(x,y,z){let mask=0n;
 for(let i=0;i<reps.length;i++){
  const b=reps[i];let best=-1,m=Infinity;
  for(let j=0;j<b.length;j++){const t=x*b[j][0]+y*b[j][1]+z*b[j][2];if(t<m){m=t;best=j;}else if(t===m)best=-1;}
  if(best>=0)mask|=1n<<(ord[i]+BigInt(best));
 }return mask;
}
for(let s=3;s<=40;s++)for(let x=1;x<s-1;x++)for(let y=1;y<s-x;y++){
 const z=s-x-y;if(gcd(gcd(x,y),z)!==1)continue;
 groups[reg(x,y,z)].push({s,x,y,z,h:cov(x,y,z)});
}
const coverlist=(i,cap)=>groups[i].filter(p=>p.s<=cap);
function solve(G){
 let best=Infinity,ways=0,sol=null;
 const used=new Set(), lower=Array(G.length+1).fill(0),suffix=Array(G.length+1).fill(0n);
 for(let i=G.length-1;i>=0;i--){lower[i]=lower[i+1]+G[i][0].s;suffix[i]=G[i].reduce((a,v)=>a|v.h,suffix[i+1]);}
 function dfs(i,s,h,path){
  if(s+lower[i]>best||(h|suffix[i])!==all)return;
  if(i===G.length){if(s<best){best=s;sol=path.slice();ways=0;}ways++;return;}
  for(const p of G[i]){if(s+p.s+lower[i+1]>best)break;if(used.has(p))continue;
   used.add(p);path.push(p);dfs(i+1,s+p.s,h|p.h,path);path.pop();used.delete(p);}
 }
 dfs(0,0,0n,[]);return {best,ways,sol:sol?.map(p=>[p.x,p.y,p.z])};
}

groups[0]=groups[0].filter(p=>p.z>9*(p.x+p.y));

const one=solve(groups.slice(0,6));
if(one.best!==56||one.ways!==1)throw Error("single");
const G=groups.slice(0,6),lims=G.map(g=>g[0].s+g[1].s),base=lims.reduce((a,b)=>a+b,0);
const GP=G.map((g,i)=>{
 const out=[];
 for(let j=0;j<g.length;j++){
  if(g[j].s+g[j+1]?.s>121-base+lims[i])break;
  for(let k=j+1;k<g.length;k++){
   const a=g[j],b=g[k],s=a.s+b.s;if(s>121-base+lims[i])break;
   out.push({s, h:a.h|b.h, hh:a.h&b.h, a,b});
  }
 }
 return out.sort((p,q)=>p.s-q.s);
});
const order=[1,2,3,4,5,0].map(i=>GP[i]);let best=121,ways=0,sol=null,visits=0;
const lower=Array(7).fill(0),u=Array(7).fill(0n),v=Array(7).fill(0n);
for(let i=5;i>=0;i--){
 lower[i]=order[i][0].s+lower[i+1];const U=order[i].reduce((a,t)=>a|t.h,0n),V=order[i].reduce((a,t)=>a|t.hh,0n);
 u[i]=u[i+1]|U;v[i]=v[i+1]|V|(U&u[i+1]);
}
function dfs(i,s,h,hh,path){
 visits++;
 if((hh|(h&u[i])|v[i])!==all||s+lower[i]>best)return;
 if(i===6){if(s<best){best=s;ways=0;}ways++;if(ways===1)sol=path.map(p=>[p.a,p.b].map(t=>[t.x,t.y,t.z]));return;}
 for(const p of order[i]){
  if(s+p.s+lower[i+1]>best)break;
  path.push(p);dfs(i+1,s+p.s,h|p.h,hh|(h&p.h)|p.hh,path);path.pop();
 }
}
dfs(0,0,0n,0n,[]);
console.log({base,lims,pairs:GP.map(g=>g.length),best,ways,sol,visits});

if(best!==121||ways!==6||visits!==65520)throw Error("robust optimum");
const bank=sol.flat(), won=(b,t,p)=>b.every(v=>v===t||
 p[0]*t.n+p[1]*t.o+p[2]*t.c<p[0]*v.n+p[1]*v.o+p[2]*v.c);
if(Math.max(...bank.map(p=>p.reduce((x,y)=>x+y,0)))!==22||done.length!==3732||
 bag.some(b=>b.some(t=>bank.filter(p=>won(b,t,p)).length<2)))throw Error("explicit two-cover");
console.log(one,bank);
```
