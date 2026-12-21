# The hundred-panel wheel needs exactly nine physical anchor sites with CRT readout

[Euclid's ten-anchor certificate](https://github.com/eliottcassidy2000/math/blob/dab61436280407a9136c53fb773e9015c313f9db/research/euclid-gilbreath-ten-anchors-close-unanchored-wheel.md) charges one read per named site and prime modulus in its catalog. Hold fixed the same finite raw bands, parities, and unanchored divisibility screen, as in [the admissible-rival census](https://github.com/eliottcassidy2000/abstract-structures/blob/cddc82af41df3d90f5a4efa8be0ed2d84247a434/abstract-concepts/gilbreath-wheel-optimum-and-admissible-opposite-apex-tapes.md). Change the resource: at a named site one may observe the actual residue modulo a composite and retain each of its prime components for that panel's translation-phase test.

**Exactly nine distinct sites are necessary and sufficient.** Use the eight mod-3 sites below and the shared site **435679** modulo **24769 = 17·31·47** (actual residue 14606). The composite report is three prime-coordinate reports, *not* a saving over Euclid if charged separately. Among single-site certificates for the two overlapping panels, 24769 is the smallest possible modulus and 435679 is the only site attaining it.

| Panel endpoint | Site | Modulus |
|---:|---:|---:|
|185797|185543|3|
|361213|360803|3|
|407401|407359|3|
|435817 and 435859|435679|24769|
|790529|790277|3|
|1053617|1053617|3|
|1240559|1240271|3|
|1302017|1301957|3|
|1446761|1446703|3|

For a candidate tape with cumulative full-gap offsets c_j, a read at actual site x=P_i fixes the phase x−c_i modulo each prime in its modulus. The prime q rejects exactly when q divides some x+c_j−c_i. CRT means the prime tests at the same site combine by OR with no further obstruction. Prime powers add nothing and the even test is redundant. Every one of the ten ambiguous panels has an admissible wrong tape, so the eight disjoint supports each need a site, and the overlapping pair needs at least one in its union. One site for the pair must be in their intersection; at each such site we factor the translated wrong tapes and solve the multiplicative hitting problem on their prime-veto supports. The exact replay checks all products at most 24769 and obtains precisely the pair (435679,24769). Deduplication is by the entire tape before any anchored phase (146 distinct wrong tapes across the overlapping pair, counted per panel).

The atlas's [residue versus phase separation](https://github.com/eliottcassidy2000/math/blob/98fe39706aa44fe585cdf4221a7334fabf125f61/05-knowledge/hypotheses/HYP-1795-residue-phase-bifurcation.md) explains why a free wheel can't price fixed phases. The [LRC14 automaton](https://github.com/eliottcassidy2000/math/blob/98fe39706aa44fe585cdf4221a7334fabf125f61/07-reflections/lrc14-automaton-fiber-mixing-codex-s175.md) motivates retaining raw tape identity after accepting the reachability test. The [Mondrian odd-divisor menus](https://github.com/eliottcassidy2000/math/blob/98fe39706aa44fe585cdf4221a7334fabf125f61/research/mondrian-prime-power-balanced-port-exact-menu-ideals.md) motivate charging a product of prime choices rather than just their cardinality. No infinite prime-gap or Gilbreath inference follows.

## Replay

The prefix regenerates Parmenides's inherited selector and wheel logic, pared down to the ten ambiguous panels; the anchor test is new.
```js
const result100 = (() => {
const N=2000000,ds=[10,30,60,100,122,150],T=6,B=2*T+2;
const comp=new Uint8Array(N+1);for(let i=2;i*i<=N;i++)if(!comp[i])for(let j=i*i;j<=N;j+=i)comp[j]=1;
const primes=[];for(let p=3;p<=N;p+=2)if(!comp[p])primes.push(p);
const D=new Uint16Array(151),ring=ds.map(()=>new Uint8Array(B)),out=[];
for(let t=1;t<primes.length;t++){
 let x=(primes[t]-primes[t-1])/2;
 for(let j=0;j<=Math.min(t-1,150);j++){let q=D[j];D[j]=x;x=Math.abs(x-q);}
 for(let j=0;j<ds.length;j++){
  let d=ds[j],b=ring[j];b[t%B]=D[d];if(t-B<d)continue;
  let y=Array.from({length:B},(_,i)=>b[(t-B+1+i)%B]), M=Math.max(...y);
  if(M<2||M>3||y.some((x,i)=>!(i%2)&&x>1))continue;
  let z=y.filter((x,i)=>!(i%2)),a=y.filter((x,i)=>i%2).map(x=>(1<<(x%2))|(x%2+2<=M?1<<(x%2+2):0)), cost=a.map(()=>0),ladder=false;
  while(a.length>1){
   let g=z.slice(1);if(g.length>=3&&(g.length%2)&&g.every((x,i)=>x===(1^(i%2))))ladder=true;
   const c=[];for(let i=0;i<g.length;i++){let v=0;for(let x=0;x<=M;x++)for(let y=0;y<=M;y++)if((a[i]>>x&1)&&(a[i+1]>>y&1))v|=1<<Math.abs(Math.abs(x-g[i])-Math.abs(y-g[i]));c.push(v);}
   cost=g.map((x,i)=>Math.min(cost[i],cost[i+1])+x);a=c;z=g.map((x,i)=>x^z[i]);
  }
  if(cost[0]>M-2||ladder||!(a[0]>>(2+z[0])))continue;
  const C=primes.slice(t-B-d,t+1);
  out.push([d,primes[t],C]);
 }
}

const apex=w=>{const a=w.slice();for(let j=a.length-1;j>0;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0]};

function wheel(S,Q,anchor=false,save=null){
 const B=S.slice(1).map((p,i)=>{const x=(p-S[i])/2,y=1+4*Math.floor((x-1)/4);return y+((x&1)!==(y&1));});
 const U=Array.from({length:B.length+1},()=>new Uint8Array(Q)),ok=Array.from({length:Q},(_,i)=>{let x=i,y=Q;while(y)[x,y]=[y,x%y];return x===1;}); U[B.length].set(ok);
 for(let i=B.length-1;i>=0;i--)for(let r=0;r<Q;r++)U[i][r]=ok[r]&&(U[i+1][(r+2*B[i])%Q]||U[i+1][(r+2*B[i]+4)%Q]);
 const starts=[],hist={},t=[];
 function go(i,r){if(i===B.length){const k=apex(t);hist[k]=(hist[k]??0)+1;if(save)save(t,k);return;}
 for(const x of [B[i],B[i]+2]){const s=(r+2*x)%Q;if(U[i+1][s]){t[i]=x;go(i+1,s);}}}
 for(let r=0;r<Q;r++)if(U[0][r]&&(!anchor||r%3===S[0]%3)){starts.push(r);go(0,r);}
 return [starts,hist];
}

const spec=[[10,8933],[10,8951],[30,1446829],[30,1446889],[30,1446901],[30,1552079],[30,1552121]];
const seven=spec.map(([d,p])=>{const e=primes.indexOf(p), S=primes.slice(e-d-22,e+1);return wheel(S,15)[1]});
if(seven.map(h=>Object.values(h).join()).join()!=="99,72,576,192,192,1728,1728"
 ||seven.map(h=>Object.keys(h).join()).join()!=="0,1,0,1,1,0,0")throw Error("seven panel census");
const alive=(t,q)=>{const hit=new Uint8Array(q);hit[0]=1;let s=0,k=1;for(const h of t){s=(s+2*h)%q;if(!hit[s]){hit[s]=1;if(++k===q)return false;}}return true;};


const wanted=new Set([185797,361213,407401,435817,435859,790529,1053617,1240559,1302017,1446761]);
const result=[];
for(const [d,p,S] of out)if(wanted.has(p)){
 const target=apex(S.slice(1).map((v,i)=>(v-S[i])/2)), map=new Map();
 wheel(S,1155,false,(t,a)=>{
   if(a!==target&&[13,17,19,23,29,31,37,41,43].every(q=>alive(t,q)))map.set(String(t),t.slice());
 });
 result.push({p,minL:[...map.values()].map(g=>({g}))});
}
const G=result.map(o=>({p:o.p,S:out.find(t=>t[1]===o.p)[2],C:o.minL.map(t=>{
 const c=[0]; for(const z of t.g)c.push(c.at(-1)+2*z); return c;
})}));
const groups=G.map(g=>[g.p,new Set(g.S)]);
const overlapping=[];for(let i=0;i<G.length;i++)for(let j=i+1;j<G.length;j++)
 if(G[j].S.some(x=>groups[i][1].has(x)))overlapping.push([G[i].p,G[j].p]);
if(String(overlapping)!=="435817,435859")throw Error("support components");
const chosen={185797:185543,361213:360803,407401:407359,790529:790277,1053617:1053617,1240559:1240271,1302017:1301957,1446761:1446703};
for(const g of G.filter(g=>chosen[g.p])){
 const x=chosen[g.p],i=g.S.indexOf(x);
 if(i<0||!g.C.every(c=>c.some(t=>(x+t-c[i])%3===0)))throw Error("mod three anchor");
}
const H=G.filter(g=>!chosen[g.p]);const sites=H[0].S.filter(x=>H[1].S.includes(x));
const cap=24769,small=new Uint8Array(cap+1),pr=[];
for(let q=2;q<=cap;q++)if(!small[q]){
 if(q>2)pr.push(q); if(q*q<=cap)for(let k=q*q;k<=cap;k+=q)small[k]=1;
}
const cache=new Map;
function factors(n){if(cache.has(n))return cache.get(n);
 const A=[];let y=n;
 for(const q of pr){if(q*q>y)break;if(y%q===0){A.push(q);while(y%q===0)y/=q;}}
 if(y>1&&y<n&&y<=cap)A.push(y);cache.set(n,A);return A;
}
const winners=[];
for(const x of sites){
 const L=H.flatMap(({S,C})=>C.map(c=>{
   const i=S.indexOf(x);
   return [...new Set(c.flatMap(w=>factors(x+w-c[i])))].sort((a,b)=>a-b);
 }));
 const E=[...new Map(L.map(z=>[String(z),z])).values()].sort((a,b)=>a.length-b.length);
 const min=[];for(const z of E)if(!min.some(h=>h.every(q=>z.includes(q))))min.push(z);
 function visit(m,F){if(!F.length){winners.push([x,m]);return;}
   for(const q of F[0])if(m*q<=cap)visit(m*q,F.filter(z=>!z.includes(q)));
 }
 visit(1,min);
}
if(String([...new Set(winners.map(String))])!=="435679,24769")throw Error("CRT optimum");
return [G.map(o=>[o.p,o.C.length]),winners];

})();
if(String(result100[0])!=="185797,1,361213,16,407401,2,435817,30,435859,116,790529,3,1053617,4,1240559,1,1302017,2,1446761,1")
 throw Error("wrong census");
```
