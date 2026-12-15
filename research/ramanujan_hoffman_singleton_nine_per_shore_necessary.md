# A 23-read Hoffman–Singleton bank must keep at least nine sites on both shores

The [24-read bank and false 22-read certificate](https://github.com/eliottcassidy2000/math/blob/c58c7f061d055da9da95571e5032cc11d4d46188/research/hoffman-singleton-ferrers-hidden-color-observer-seventeen-to-twenty-four.md) separate observation from imposed moves. The [opposite-shore pair screen](https://github.com/eliottcassidy2000/math/blob/76f1df1e7028ac638aa64b37db37501d1f024cc1/research/hoffman-singleton-opposite-shore-pair-screen.md) forces at least seven kept sites in each shore for any improvement on 24. Here an exhaustive marked search strengthens seven to **nine**. Length twelve is indispensable in the last two cases of the search.

Any better bank leaves at least 27 vertices. The property of having no induced 3-divisible cycle is hereditary. If a surviving shore has at most eight vertices, keep them all and trim the large shore until 27 remain. By swapping the shores this reduces exactly to (25−r,r+2) with r=0,…,6. One explicit shore swap is P(a,b)→Q(a,2b), Q(c,d)→P(−2c,2d) in the customary F₅ chart, preserving the attached cross equation d=b+ac.

For each set of r erased P sites, build a compatibility graph on the 25 Q sites. Retaining a pair is forbidden whenever a hexagon using *just that pair* on Q survives its P-side deletions. Thus check only cliques of size r+2 in the compatibility graph. Then check all remaining hexagon supports, followed by induced cycles of lengths 9 and 12. The search never discards a hereditary-safe candidate: every rejection has an actual forbidden cycle. The counts are

| erased P | pair-compatible | no hexagon | also no nonagon | also no 12-cycle |
|---:|---:|---:|---:|---:|
|0–3|0|0|0|0|
|4|250|250|0|0|
|5|8,250|7,500|6,000|0|
|6|75,250|58,750|45,000|0|

In particular a solver that stops at nine leaves 45,000 false candidates in the 19+8 case, not just the known isolated false example on a different shore split. This is a shape restriction, not a proof that a 23-read bank exists or does not exist. The remaining 27-site shapes, up to shore swap, are (18,9),(17,10),(16,11),(15,12),(14,13).

The [weighted-transversal atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b385d82fbc25cd1611882584ccdb0fd57760d195/abstract-concepts/observed-guard-repair-weighted-transversal-moore-seven.md) identifies the minimax observation value. Here the side of a read is a physical mark; a pairwise restriction is only a screening tool, and the longer cycles are the higher compatibility obstructions. None of this is a new statement about the degree-six geometric cover.

## Exact replay

```js
const n=50,V=Array.from({length:n},()=>[]),add=(a,b)=>{if(!V[a].includes(b)){V[a].push(b);V[b].push(a)}};
for(let a=0;a<5;a++)for(let b=0;b<5;b++){add(5*a+b,5*a+(b+1)%5);add(25+5*a+b,25+5*a+(b+2)%5);for(let c=0;c<5;c++)add(5*a+b,25+5*c+(b+a*c)%5);}
const by=Array.from({length:25},()=>Array.from({length:25},()=>[])),C=new Map();
for(let a=0;a<n;a++){let x=[a];function dfs(){
 let s=x.at(-1);if(x.length===6){if(V[s].includes(a)&&x[1]<s){let p=0,q=0;for(let j of x)if(j<25)p|=1<<j;else q|=1<<(j-25);if(!C.has(q))C.set(q,new Set());C.get(q).add(p);let b=q&(q-1);if(b&&!(b&(b-1)))by[31-Math.clz32(q&-q)][31-Math.clz32(q)].push(p);}return;}
 for(let j of V[s])if(j>a&&!x.includes(j)){x.push(j);dfs();x.pop();}
}dfs();}
const byQ=new Map([...C].map(([q,p])=>[q,[...p]]));
if([...byQ.values()].reduce((s,v)=>s+v.length,0)!==5250)throw Error("hexagon bank");
const adj=V.map(vs=>[vs.filter(e=>e<25).reduce((s,j)=>s|(1<<j),0),vs.filter(e=>e>=25).reduce((s,j)=>s|(1<<(j-25)),0)]);
const pop=x=>{let a=0;for(;x;x&=x-1)a++;return a};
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
function census(r){
 const want=r+2,counts=[0,0,0,0,0], M=(1<<25)-1;let witness=null,failed=null;
 function process(del){
  let B=new Uint32Array(25);for(let i=0;i<25;i++)for(let j=i+1;j<25;j++)if(by[i][j].every(p=>p&del))B[i]|=1<<j;
  function rec(k,W,Q){if(k===want){
    counts[0]++;
    for(let z=Q;z;z=(z-1)&Q){if(pop(z)<=2)continue;let L=byQ.get(z);if(L&&L.some(p=>!(p&del)))return;}
    counts[1]++;const P=M^del;
    if(test(P,Q,9))return;counts[2]++;
    if(test(P,Q,12))return;counts[3]++;
    return;
   }
   while(W){if(k+pop(W)<want)return;let b=W&-W,i=31-Math.clz32(b);W^=b;rec(k+1,W&B[i],Q|b);}
  }
  rec(0,M,0);
 }
 function gen(a,k,mask){if(!k){process(mask);return}for(let j=a;j<=25-k;j++)gen(j+1,k-1,mask|(1<<j));}
 gen(0,r,0);return [r,counts,witness];
}
for(let i=0;i<=6;i++)console.log(census(i).slice(0,2));
```
