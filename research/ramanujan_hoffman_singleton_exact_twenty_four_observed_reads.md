# Hoffman–Singleton requires exactly 24 observed Ferrers reads

The worst-case number of physical reads needed to make the Hoffman–Singleton Ferrers guard safe under every subsequent legal pin is **24**, whether or not the observer is adaptive. The known six *imposed* pins are a different operation. The upper bound was the [full-shore 24-read bank](https://github.com/eliottcassidy2000/math/blob/c58c7f061d055da9da95571e5032cc11d4d46188/research/hoffman-singleton-ferrers-hidden-color-observer-seventeen-to-twenty-four.md); this note closes the lower bound by an exact symmetry-reduced search.

On the legal all-unchanged transcript each read deletes just its own vertex. Thus a strategy with at most 23 reads would leave at least 27 vertices inducing no cycle of length divisible by three. Conversely a fixed set meeting every such induced cycle always succeeds, since moves only delete additional sites. This is the [observed minimax dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/b385d82fbc25cd1611882584ccdb0fd57760d195/abstract-concepts/observed-guard-repair-weighted-transversal-moore-seven.md).

By heredity it suffices to check 27 surviving vertices. There is an automorphism swapping the two 25-vertex shores: P(a,b)→Q(a,2b), Q(c,d)→P(−2c,2d), in the standard F₅ chart. The [near-shore census](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan_hoffman_singleton_nine_per_shore_necessary.md) covers every split with a shore of size at most eight, so the remaining splits are (18,9),(17,10),(16,11),(15,12),(14,13).

## A named coordinate symmetry, then exact exclusions

For ε=±1, u∈F₅^*, and v,s,t∈F₅, take
```
P(a,b) → P(ua+v, εb+sa+t)
Q(c,d) → Q(c', εd+t+v c'),  c'=(εc−s)/u.
```
These are bijections preserving both inner-shore edges and the cross-edge test d=b+ac, since b'+a'c'=ε(b+ac)+t+vc'. Thus it suffices to work with one erased P-set per orbit of these 1,000 maps. The replay verifies every full map preserves all 175 edges as an independent check on the formula.

For each marked P-set, project the complete hexagon bank to its Q-support after checking the P support survives. The Q-supports of size two give a compatibility graph, and larger Q-supports are forbidden subconfigurations. Enumerate Q subsets at the required size, pruning only when they fully contain one of those masks. Then check induced cycles by a chordless-path enumeration, guarding all P and Q vertex names. Counts in the table are *on representatives of the P-set orbit only*; Q-sets within each chart are not symmetry-merged.

| Split P+Q | P representatives | hexagon-free banks tested | also no induced nonagon | also no induced 12-cycle |
|---|---:|---:|---:|---:|
|18+9|545|201|140|0|
|17+10|1,182|132|67|0|
|16+11|2,177|16|0|0|
|15+12|3,448|574|455|0|
|14+13|4,662|784|525|0|

A chordless path starting at its least vertex extends only when the new vertex has no earlier neighbor except the preceding vertex. It closes a cycle only when its only additional earlier neighbor is the start. Thus the closing test detects precisely induced cycles of the lengths tested, independently of longer cycles. No candidate survives the 12-cycle test. This precisely closes the 23-read question while retaining pentagons as legal. It does not prove a corresponding result for the hypothetical degree-57 graph or the determinant cover.

## Replay

Run as JavaScript. The larger row orbits take roughly a minute in a modest engine.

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
function scan(r,keep=27){
 let seen=new Uint8Array(1<<25),res=[0,0,0,0,0],example=null;const want=keep-25+r;
 function work(del,ls){
  if(seen[del])return;res[0]++;
  for(const g of G){let k=0;for(let i of ls)k|=g[i];seen[k]=1;}
  const P=M^del,B=new Uint32Array(25),bad=new Set;
  for(const [Q,Ps] of cycles)if(Ps.some(p=>!(p&del)))bad.add(Q);
  for(let i=0;i<25;i++)for(let j=i+1;j<25;j++)if(!bad.has((1<<i)|(1<<j)))B[i]|=1<<j;
  function rec(k,W,Q){
   if(example)return;
   if(k===want){res[1]++;if(test(P,Q,9))return;res[2]++;if(test(P,Q,12))return;res[3]++;if(test(P,Q,keep))return;res[4]++;example=[P,Q];return;}
   while(W&&!example){if(k+pop(W)<want)return;let b=W&-W,i=31-Math.clz32(b);W^=b;let fail=false;
    for(let f=Q;f;f=(f-1)&Q)if(bad.has(f|b)){fail=true;break;}
    if(!fail)rec(k+1,W&B[i],Q|b);
   }
  }
  rec(0,M,0);
 }
 function gen(i,k,del,ls){if(!k){work(del,ls);return}for(let j=i;j<=25-k&&!example;j++){ls.push(j);gen(j+1,k-1,del|(1<<j),ls);ls.pop();}}
 gen(0,r,0,[]);return [r,res,example];
}
const expected=[[545,201,140,0,0],[1182,132,67,0,0],[2177,16,0,0,0],[3448,574,455,0,0],[4662,784,525,0,0]];
for(let r=7;r<=11;r++){
 let x=scan(r);console.log(x);
 if(JSON.stringify(x[1])!==JSON.stringify(expected[r-7])||x[2])throw Error("census mismatch");
}
```
