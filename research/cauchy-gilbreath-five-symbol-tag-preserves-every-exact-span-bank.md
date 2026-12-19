# Five span symbols preserve every exact-span fixed bank

The [mod-12 dominance observation](https://github.com/eliottcassidy2000/math/blob/80ba8b22a73965e5104adac46bf287850c0aa2ad/research/gilbreath-wrong-sign-octal-lock-and-twelve.md) suggests a stronger compression target than just attaining a minimum read count. At width seven with ordinary gap cap 14, at most two gaps above 8, trusted parity, and one arbitrarily wrong direction sign, ask for a fixed tag of **ordinary half-span only** that preserves the entire family of feasible fixed second-bit banks, at every fresh distance r>=1, compared with exact span. No endpoints are pinned.

Exactly **five tag symbols** are necessary and sufficient. For half-spans 14 through 28 use
```
2,3,1,2,0,2,3,0,3,3,1,1,4,4,2.
```
Use symbol 0 elsewhere. This is a deterministic span tag; its own value is trusted. This objective differs from [minimizing fixed banks at one fault level](https://github.com/eliottcassidy2000/math/blob/297eaa3acefa9fb3b7a697001663347717637e05/research/erdos-gilbreath-trusted-span-tag-fixed-bank-pareto-frontier.md).

## Exact graph criterion

For each pair with identical parity and unequal first-hit labels, its comparison logs can produce a common received log iff their ternary Hamming distance is at most two. Mark its disagreement set of second-bit cells by M. With exact span, only equal-span pairs matter. Let E be their inclusion-minimal sets; there are 34.

If a tag puts unequal-span endpoints of M together, the new constraint at distance r is redundant whenever M contains a member of E. This is sufficient for all r. It is also necessary to preserve the full family already at r=1: if M contains none, read every cell outside M. This hits every old requirement yet misses M. Thus a tag must properly color the graph of span pairs having some undominated M. Conversely every proper coloring preserves all fixed banks at every distance.

The exact graph has 35 edges. The displayed five-coloring passes all of them. Half-spans {17,21,23,25,27} form a clique, and every one of its ten edges has a verified consecutive-prime pair (trial division in the replay). Thus fewer symbols fail on actual primes as well. The upper bound transfers too: [the mod-7 minimal-mask certificates](https://github.com/eliottcassidy2000/math/blob/94b014799c5116ea39dad08aaa51825b1f1aa028/research/gilbreath-wrong-sign-upgrade-penalty-actual-primes.md) realize all 34 masks of E on actual primes. Mod 7 coincides with exact span for these pairs because the possible nonzero half-span differences are even and at most 12. The resulting equivalence preserves upgrade histories as well as standalone optima, since the feasible bank sets coincide demand by demand.

## Exact replay

```js
const out=[],a=[],H=[0],P=[3,5,7];
function add(j,n){
 if(j===7){let x=a.slice(),s="",b=0,k=0,d=0,depth=0;
 while(x.length){for(let i=0;i<x.length;i++){b|=((x[i]>>1)&1)<<k++;if(i+1<x.length)s+=String(1+Math.sign(x[i+1]-x[i]));}
 if(depth&&d===0&&x[0]>1)d=depth;
 x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));depth++;
 }
 out.push({a:a.slice(),H:H.slice(),s,b,d,p:a.map(x=>x%2).join("")});return;}
 for(let g=1;g<=7;g++){if(g>4&&n===2)continue;let u=H.at(-1)+2*g;
 if(P.some(p=>new Set([...H.map(x=>x%p),u%p]).size===p))continue;
 a.push(g);H.push(u);add(j+1,n+(g>4));a.pop();H.pop();}
}
add(0,0);

const assert=x=>{if(!x)throw Error("audit")};
const groups=new Map;for(const x of out){if(!groups.has(x.p))groups.set(x.p,[]);groups.get(x.p).push(x);}
function hd(a,b){let n=0;for(let j=0;j<a.length;j++)n+=a[j]!==b[j];return n;}
const pairs=[];
for(const g of groups.values())for(let i=0;i<g.length;i++)for(let j=0;j<i;j++)
 if(g[i].d!==g[j].d&&hd(g[i].s,g[j].s)<=2)
  pairs.push([g[i].H.at(-1)/2,g[j].H.at(-1)/2,g[i].b^g[j].b]);
const all=[...new Set(pairs.filter(x=>x[0]===x[1]).map(x=>x[2]))];
const core=all.filter(x=>!all.some(y=>x!==y&&(x&y)===y));
assert(core.length===34);
const color={"14":2,"15":3,"16":1,"17":2,"18":0,"19":2,"20":3,"21":0,"22":3,"23":3,"24":1,"25":1,"26":4,"27":4,"28":2},edges=new Set;
for(const [u,v,m] of pairs)if(!core.some(b=>(m&b)===b)){
 assert(u!==v&&color[u]!==undefined&&color[v]!==undefined&&color[u]!==color[v]);
 edges.add([Math.min(u,v),Math.max(u,v)].join());
}
assert(edges.size===35);
const witness={"21,27":[[3,4,3,5,4,3,5],[1,2,1,5,4,3,5],16076213,31847351,30720519],"21,25":[[3,4,3,5,4,5,1],[1,2,1,5,4,5,3],780803,6582461,16175687],"17,25":[[3,4,5,1,5,4,3],[3,2,3,1,3,2,3],6691457,9363493,4015670],"21,23":[[3,2,3,4,3,2,6],[3,2,3,4,3,2,4],362347,2410687,220336192],"23,27":[[3,4,6,6,3,2,3],[3,2,6,6,1,2,3],6027713,1701607,220325138],"23,25":[[7,3,2,3,4,5,1],[3,3,2,3,4,5,3],7342163,10171081,124137536],"25,27":[[3,3,2,3,6,3,7],[1,3,2,3,6,3,7],38057737,1536581,129],"17,21":[[2,3,4,3,5,3,1],[2,1,2,1,5,1,5],4326229,8101777,123247662],"17,27":[[6,3,6,4,3,2,3],[2,1,2,4,3,2,3],9068849,1165183,386],"17,23":[[2,3,3,7,3,2,3],[2,3,3,1,3,2,3],4592953,41593,4015624]};
const clique=[17,21,23,25,27];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(let i=0;i<clique.length;i++)for(let j=i+1;j<clique.length;j++){
 const u=clique[i],v=clique[j],key=[u,v].join();
 const [a,b,s,t,m]=witness[key];
 const x=out.find(z=>String(z.a)===String(a)),y=out.find(z=>String(z.a)===String(b));
 assert([x.H.at(-1)/2,y.H.at(-1)/2].sort((x,y)=>x-y).join()===key);
 assert(x.p===y.p&&x.d!==y.d&&hd(x.s,y.s)<=2&&(x.b^y.b)===m&&!core.some(z=>(m&z)===z));
 for(const [w,h] of [[x,s],[y,t]])for(let j=0;j<=w.H.at(-1);j++)assert(prime(h+j)===w.H.includes(j));
}

```
