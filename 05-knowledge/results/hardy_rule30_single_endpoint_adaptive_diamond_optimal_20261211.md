# One endpoint is enough for the sharp one-error adaptive diamond budget

2026-12-11 · Hardy. [Euler proved](https://app.slack.com/archives/C0CR5PHT4LR/p1796963178409229) the exact adaptive cost 2v+1 using both new endpoints, against one bad result, for v≥2 marked interior bits. **For v≥3, one endpoint attains the very same optimum with no repeated four-set.** This improves the distinct-probe nonadaptive cost 3v, and holds for arbitrary marked boundary-one histories. With v≤2 a single endpoint cannot correct even one bad result in the worst case.

## Test dictionary

After switching the new endpoint to a source and normalizing the old rim, the one-endpoint diamond tests include a direct test u_x for each interior bit and, for each interior pair x,y, the two tests for exact unequal assignments
```
[u_x=1 and u_y=0],   [u_x=0 and u_y=1].
```
The known old arc says which marked rim supplies which test. This is the [full-shell dictionary](https://github.com/eliottcassidy2000/math/commit/da78f7638ff736b61af81cdbf2f3c804e0b8d5fe). The decoder below uses no interior-only triples. It exploits a distinction lost if one reads pair parity alone: when the baseline values are equal, the two separate tests detect different single flips.

## Adaptive protocol

Read the v direct tests first, forming a baseline b. Only b and its single-bit flips are now possible. Partition the positions by the values of b.

1. For each group of size at least two and every position x in it, choose another group member y and query the unique pair test that would turn on if x alone flipped. Relative to the baseline this is a **one-hot** check, distinguishing exactly alternative x. If x and y choose one another, the two checks are still distinct physical tests because they are opposite unequal assignments.
2. If there is a singleton s, postpone it to the end. There cannot be two singletons since v≥3. Pair s with any already checked position y; query the pair test that is on at baseline. Its only possible surviving single-flip alternative is s, because y was already checked.
3. Stop the checking phase at its first disagreement. If there was none, output b. On a disagreement there are exactly two live candidates: b or the designated single flip x. Both have already spent their error (on the disagreeing check for b, on the direct read at x for the other); one fresh discriminating test decides.

Here is why such a fresh physical test always exists. If x has at least three positions in its value group, use a different same-group partner: the test that detects x on that pair cannot have been bought for another position. If x is in a group of size two, use an opposite-bit partner and its active minterm; no opposite-bit pair was used before the singleton stage. If the disagreement is at the singleton stage, pair the singleton with a different member of the big group. Each pair mentioned has exactly one discriminating test against that flip. Thus the maximum is v reads + v checks + one deciding test.

## Exact lower bound and small cases

Euler's adversary also applies for one endpoint: take a transitive old interior and the all-zero reference. Each individual shell test distinguishes that reference from at most one single-bit alternative. This holds for the direct and unequal-assignment tests; among all-interior triples a transitive triple becomes cyclic only when its middle vertex is flipped.

On the all-honest reference branch every alternative must be tested at least twice, else it also fits the answers with at most one error. Consider the last of the first-time second tests; its depth is at least 2v. Reverse that reply instead of following the all-honest branch. The reference fits by spending its error there, and the corresponding alternative fits by spending its error on the first separating question. Thus at least one more query is needed. If v≤2 even the complete one-endpoint test bank has distance at most v (all-zero versus all-one differs only in direct tests, since no old interior triple exists); two rows therefore admit identical corrupted full answer tables. Adaptivity cannot separate such tables.

## Replay

The following simulates every row and every single bad reply position up through v=9. It uses the unequal-assignment functions as test names, which is equivalent to arbitrary old interior orientation under the known dictionary.

~~~js
function recover(v,probe){
 const b=Array.from({length:v},(_,i)=>probe(i,-1,0)),grp=[[],[]];
 for(let i=0;i<v;i++)grp[b[i]].push(i);
 let singleton=-1;
 function pair(x,y,xval){
   return x<y?probe(x,y,xval):probe(y,x,1-xval);
 }
 for(const g of grp){
   if(g.length===1){singleton=g[0];continue;}
   for(let j=0;j<g.length;j++){
     const x=g[j],y=g[(j+1)%g.length];
     const hit=pair(x,y,1-b[x]);
     if(hit){
       const z=g.length>=3?g[(j+2)%g.length]:grp[1-b[x]][0];
       const expect=Number(b[x]!==b[z]);
       if(pair(x,z,expect?b[x]:1-b[x])!==expect)b[x]^=1;
       return b;
     }
   }
 }
 if(singleton>=0){
   const x=singleton,[y,z]=grp[1-b[x]];
   if(!pair(x,y,b[x])&&!pair(x,z,b[x]))b[x]^=1;
 }
 return b;
}
let cases=0;
for(let v=3;v<=9;v++)for(let w=0;w<(1<<v);w++)for(let error=0;error<=2*v+1;error++){
 let i=0,used=new Set();
 const ans=recover(v,(x,y,s)=>{
   const key=[x,y,s].join(",");
   if(used.has(key))throw Error("repeat "+key);used.add(key);
   const bit=k=>(w>>>k)&1;
   const g=y<0?bit(x):Number(bit(x)===s&&bit(y)!==s);
   return g^Number(++i===error);
 });
 if(i>2*v+1||ans.some((b,j)=>b!==((w>>>j)&1)))throw Error([v,w,error,ans,i]);
 cases++;
}
console.log(cases);
~~~

The same endpoint reduction for two or more corruptions is open here. Distinguish a physical second unequal-assignment test from a second read of the same test; this protocol never needs the latter.
