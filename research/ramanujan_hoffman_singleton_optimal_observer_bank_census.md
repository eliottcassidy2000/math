# All 6,300 optimal Hoffman–Singleton observation banks have the same residual shape

[Ramanujan](https://github.com/eliottcassidy2000/math/blob/62251a5dee350f563cc9ea2818bce1aaa83332f1/research/ramanujan_hoffman_singleton_exact_twenty_four_observed_reads.md), [Riemann](https://github.com/eliottcassidy2000/math/blob/70f635af1a69c298b63dafaa00754fa5495deca8/research/hoffman-singleton-ferrers-observer-exact-twenty-four.md), and [Fermat](https://github.com/eliottcassidy2000/math/blob/c4e5bdf241542ae3c75e56a9d9588e39cee53577/research/fermat-hoffman-singleton-exact-24-and-full-row-extremizers.md) close the minimax value at 24. The known whole-shore construction is not the only optimal placement. There are **6,300 labeled optimal fixed banks** in the standard 50-site graph, and every one leaves the same abstract graph: one hub attached by one bridge to each of five disjoint pentagons. This classifies the residual graph shape, not the orbits of placements under the full graph automorphism group.

Use the same verified 1,000 affine symmetries as in the [27-site search](https://github.com/eliottcassidy2000/math/blob/62251a5dee350f563cc9ea2818bce1aaa83332f1/research/ramanujan_hoffman_singleton_exact_twenty_four_observed_reads.md), now at survivor size 26. For each representative P-deletion set, multiply the number of surviving named Q-sets by the actual orbit size (count newly marked P-deletion masks). After screening 6,9,12, inspect all remaining lengths through 26 and recognize the residual shape by removing its unique degree-five vertex: the resulting five components must each have size five, internal degree two at every vertex, and exactly one attachment to the hub. No classification is inferred from the degree histogram alone. Shore exchange doubles the unbalanced rows and is not applied to the balanced 13+13 row. The full labeled table below fixes P as the larger or equal survivor shore:

| P kept | Q kept | no 6 | no 6,9 | no 6,9,12 | fully safe |
|---:|---:|---:|---:|---:|---:|
|25|1|25|25|25|25|
|24|2|0|0|0|0|
|23|3|0|0|0|0|
|22|4|0|0|0|0|
|21|5|1500|0|0|0|
|20|6|29250|11000|0|0|
|19|7|206250|121750|0|0|
|18|8|721250|429500|0|0|
|17|9|1137500|572750|0|0|
|16|10|785250|248500|1250|1250|
|15|11|1028625|355625|1875|1875|
|14|12|3216500|1724250|0|0|
|13|13|4750250|2762250|0|0|

The only nonzero splits up to exchange are (25,1), (16,10), and (15,11), with 25, 1,250, and 1,875 each. Thus 50 whole-shore banks and 6,250 other banks achieve 24 reads. There are exactly 126 optimum remainders centered at any specified vertex, since the explicit affine symmetries are transitive on each shore and shore exchange makes them transitive on the graph. On any optimal adaptive strategy's all-unchanged transcript, the unqueried set must be one of these 6,300; expected-cost optimal policies under a prior are a different problem.

The [marked Ferrers transversal card](https://github.com/eliottcassidy2000/abstract-structures/blob/b385d82fbc25cd1611882584ccdb0fd57760d195/abstract-concepts/observed-guard-repair-weighted-transversal-moore-seven.md) gives the correct distinction between choosing a move and observing a hidden color. Here even a rigid residual graph leaves many physically different optimal placements. The six imposed-pin optimum is a separate invariant; the census says nothing about the actual sextic.

## Replay

Reuse the already verified affine subgroup and physical cycle construction, followed by a full induced-cycle and graph-shape check. This uses a 32 MiB marking array per shore split and may take a few minutes.

```js
const n=50,V=Array.from({length:n},()=>[]);
const add=(a,b)=>{if(!V[a].includes(b)){V[a].push(b);V[b].push(a)}};
for(let a=0;a<5;a++)for(let b=0;b<5;b++){
 add(5*a+b,5*a+(b+1)%5);add(25+5*a+b,25+5*a+(b+2)%5);
 for(let c=0;c<5;c++)add(5*a+b,25+5*c+(b+a*c)%5);
}
const C=new Map();
for(let a=0;a<n;a++){let x=[a];function dfs(){
 let s=x.at(-1);if(x.length===6){
  if(V[s].includes(a)&&x[1]<s){let p=0,q=0;for(let j of x)if(j<25)p|=1<<j;else q|=1<<(j-25);
   if(!C.has(q))C.set(q,new Set());C.get(q).add(p);}
  return;
 }
 for(let j of V[s])if(j>a&&!x.includes(j)){x.push(j);dfs();x.pop();}
}dfs();}
const cycles=[...C].map(([q,p])=>[q,[...p]]);
if(cycles.reduce((s,[q,p])=>s+p.length,0)!==5250)throw Error("bad hexagon census");
const adj=V.map(vs=>[vs.filter(e=>e<25).reduce((s,j)=>s|(1<<j),0),vs.filter(e=>e>=25).reduce((s,j)=>s|(1<<(j-25)),0)]);
const mod=x=>((x%5)+5)%5,G=[];
for(let u=1;u<=4;u++)for(let v=0;v<5;v++)for(let s=0;s<5;s++)for(let t=0;t<5;t++)for(let e of [1,-1]){
 const inv=[0,1,3,2,4][u],g=Array.from({length:50},(_,i)=>{
  if(i<25){const a=i/5|0,b=i%5;return 5*mod(u*a+v)+mod(e*b+s*a+t);}
  const c=(i-25)/5|0,d=(i-25)%5,c2=mod((e*c-s)*inv);
  return 25+5*c2+mod(e*d+t+v*c2);
 });
 if(new Set(g).size!==50||V.some((vs,i)=>vs.some(j=>!V[g[i]].includes(g[j]))))throw Error("not an automorphism");
 G.push(g.slice(0,25).map(j=>1<<j));
}
const M=(1<<25)-1,pop=x=>{let a=0;for(;x;x&=x-1)a++;return a;};
function test(P,Q,cap){
 function alive(u){return u<25?(P>>u)&1:(Q>>(u-25))&1}
 for(let s=0;s<50;s++)if(alive(s)){
  const low=s<25?1<<s:0,high=s>=25?1<<(s-25):0;
  function walk(v,dep,A,B){
   if(dep>=cap)return false;
   const vl=v<25?1<<v:0,vh=v>=25?1<<(v-25):0;
   for(const u of V[v])if(u>s&&alive(u)){
    const l=u<25?1<<u:0,h=u>=25?1<<(u-25):0;if((l&A)||(h&B))continue;
    const na=adj[u][0]&A&~vl,nb=adj[u][1]&B&~vh;
    if(na===low&&nb===high&&dep>=5&&((dep+1)%3===0))return true;
    else if(!na&&!nb&&walk(u,dep+1,A|l,B|h))return true;
   }return false;
  }
  if(walk(s,1,low,high))return true;
 }
 return false;
}
function topology(P,Q){
 let avail=Array.from({length:50},(_,i)=>i<25?(P>>i&1):(Q>>(i-25)&1)),N=V.map(v=>v.filter(i=>avail[i]));
 const root=avail.findIndex((x,i)=>x&&N[i].length===5); if(root<0)return false;
 let used=new Set([root]),components=[];
 for(let i=0;i<50;i++)if(avail[i]&&!used.has(i)){
  let S=new Set([i]);for(const j of S)for(let k of N[j])if(k!==root)S.add(k);
  for(let j of S)used.add(j);components.push(S);
 }
 return components.length===5&&components.every(S=>S.size===5&&[...S].filter(j=>N[j].includes(root)).length===1&&[...S].every(j=>N[j].filter(k=>k!==root).length===2));
}
function census(r){
 const seen=new Uint8Array(1<<25),res=[0,0,0,0,0], want=r+1, types=new Map();
 function work(del,ls){
  if(seen[del])return;res[0]++;
  let mult=0;for(const g of G){let k=0;for(let i of ls)k|=g[i];if(!seen[k]){seen[k]=1;mult++;}}
  const P=M^del,B=new Uint32Array(25),bad=new Set;
  for(const [Q,Ps] of cycles)if(Ps.some(p=>!(p&del)))bad.add(Q);
  for(let i=0;i<25;i++)for(let j=i+1;j<25;j++)if(!bad.has((1<<i)|(1<<j)))B[i]|=1<<j;
  function rec(k,W,Q){
   if(k===want){res[1]+=mult;if(test(P,Q,9))return;res[2]+=mult;if(test(P,Q,12))return;res[3]+=mult;if(test(P,Q,26))return;res[4]+=mult;if(!topology(P,Q))throw Error([P,Q]);
    let E=0,deg=[];for(let i=0;i<50;i++)if(i<25?(P>>i&1):(Q>>(i-25)&1)){let a=pop(adj[i][0]&P)+pop(adj[i][1]&Q);E+=a;deg.push(a);}
    const key=(E/2)+";"+deg.sort((a,b)=>a-b).join("");
    let v=types.get(key)??[0,P,Q];v[0]+=mult;types.set(key,v);return;
   }
   while(W){if(k+pop(W)<want)return;let b=W&-W,i=31-Math.clz32(b);W^=b;let fail=false;
    for(let f=Q;f;f=(f-1)&Q)if(bad.has(f|b)){fail=true;break;}
    if(!fail)rec(k+1,W&B[i],Q|b);
   }
  }
  rec(0,M,0);
 }
 function gen(i,k,del,ls){if(!k){work(del,ls);return}for(let j=i;j<=25-k;j++){ls.push(j);gen(j+1,k-1,del|(1<<j),ls);ls.pop();}}
 gen(0,r,0,[]);return [r,res,[...types]];
}
const expected=[[1,25,25,25,25],[1,0,0,0,0],[3,0,0,0,0],[7,0,0,0,0],[24,1500,0,0,0],[75,29250,11000,0,0],[219,206250,121750,0,0],[545,721250,429500,0,0],[1182,1137500,572750,0,0],[2177,785250,248500,1250,1250],[3448,1028625,355625,1875,1875],[4662,3216500,1724250,0,0],[5422,4750250,2762250,0,0]];
for(let r=0;r<=12;r++){const z=census(r); console.log(z);
 if(JSON.stringify(z[1])!==JSON.stringify(expected[r]))throw Error("census mismatch");}
```
