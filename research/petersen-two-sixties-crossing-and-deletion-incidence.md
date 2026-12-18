# The two Petersen 60s meet in a 4-regular incidence graph

[The marked rotation census](https://github.com/eliottcassidy2000/math/commit/e94bb43511971711dc6365b7b05ea6faea691132) counts 60 optimal two-crossing schemes. [The six-label repair theorem](https://github.com/eliottcassidy2000/math/commit/c178c8b2b45bdf0145d1156782e6cd0938cd4167) counts 60 planarizing two-edge deletion sets. These are different sets. A crossing scheme {a,b}|{c,d} gives four repairs: delete one from each crossing pair. All four restore planarity by construction. The following addendum to the crossing-census replay counts 60 distinct resulting repairs, each four times among distinct schemes. Thus every planarizing deletion pair is explained by this rule, with four optimal crossing schemes available for each.

```js
const schemes=new Map, deletionDegree=new Map;
for(const a of acts){
 const p=G.p.map(x=>a[x]),q=G.q.map(x=>a[x]);
 schemes.set(code(p,q),[p,q]);
}
for(const [p,q] of schemes.values())for(const x of p)for(const y of q){
 const k=15*Math.min(x,y)+Math.max(x,y);
 deletionDegree.set(k,1+(deletionDegree.get(k)??0));
}
if(schemes.size!==60||deletionDegree.size!==60||[...deletionDegree.values()].some(v=>v!==4))throw Error("incidence");
```
