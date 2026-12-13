# The book-saturated Petersen fifteen has exact three-deletion repair radius

For the [45-edge determinant-plus-triangles graph](ramanujan_petersen_determinant_covers_and_book_saturated_fibers_20261213.md) on the 15 Petersen edge marks, the smallest number of deleted old edges in a **strictly edge-increasing** cap-two replacement on the same sites is **three**. One can delete one physical triangle and add four edges. This is a fixed-host result for the repair discussion in [Erdős #600](https://www.erdosproblems.com/600), not a claim that this host is an unrestricted extremizer.

No zero-deletion move works since every original nonedge has three witnesses. For a single deletion xy, every allowable new edge must lose an old common neighbor and hence is incident to x or y. Write xyz for the old triangle. The edge xz has lost its only page. A new common neighbor w would need zw old, since the only possible new edges from z would be zx or zy and both already exist. Then xw must be new, and to lose an old page when xy is removed it must have yw old. But y,z already had exactly one common neighbor x. Thus one deletion cannot even restore admissibility.

For two deletions, all 990 unordered pairs reduce under simultaneous five-letter relabeling to 17 cases. A candidate addition must have at most two *remaining old* witnesses after the deletions; an edge with more witnesses cannot be rescued by later additions. Enumerate every subset of these candidates of size at least three and check books on both surviving and inserted edges. There are 440,429 such subsets over the 17 representatives. None is admissible. The independently checked witness for the upper bound deletes edges [[0,1],[0,2],[1,2]] and adds [[0,4],[0,10],[1,5],[1,11]] in the numbering below. Hence the bound is sharp.

The reusable comparison is with the [three-square graceful trade](https://github.com/eliottcassidy2000/math/commit/f47355c4f8387084a52da0368c402bb0ee73b53d): a saturated configuration can require changing an *entire local witness*, not just exploiting a low codegree or an unused color. The moves and their admissibility tests are different.

```js
const X=[0,1,2,3,4],D=X.flatMap(a=>X.filter(b=>b>a).map(b=>(1<<a)|(1<<b))).sort((a,b)=>a-b);
const E=D.flatMap((a,i)=>D.slice(i+1).filter(b=>!(a&b)).map(b=>[a,b]));
const O=E.map(([a,b])=>Math.log2(31^a^b)),perms=t=>t.length?t.flatMap(x=>perms(t.filter(y=>y!==x)).map(a=>[x,...a])):[[]];
const P=[];for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)P.push([i,j]);
const A=(i,j)=>i!==j&&(O[i]===O[j]||E[i].some(u=>E[j].includes(u)));
const old=P.filter(p=>A(...p)),miss=P.filter(p=>!A(...p)),masks=E.map((_,i)=>E.reduce((t,_,j)=>t|(A(i,j)?1<<j:0),0));
const maps=perms(X).map(p=>{const act=E.map(e=>{let f=e.map(x=>X.reduce((t,j)=>t|((x>>j&1)<<p[j]),0));return E.findIndex(x=>x.includes(f[0])&&x.includes(f[1]));});return old.map(([a,b])=>old.findIndex(x=>x.includes(act[a])&&x.includes(act[b])));});
const nbit=[0];for(let i=1;i<32768;i++)nbit[i]=nbit[i>>1]+(i&1);
function bank(ids){const m=masks.slice();for(const i of ids){let [u,v]=old[i];m[u]^=1<<v;m[v]^=1<<u;}
 const cand=miss.filter(([u,v])=>nbit[m[u]&m[v]]<=2),surv=old.filter((_,i)=>!ids.includes(i));
 return [m,cand,surv];}
function good(m,surv,C){let t=m.slice();for(const [u,v] of C){t[u]|=1<<v;t[v]|=1<<u;}
 return [...surv,...C].every(([u,v])=>{const n=nbit[t[u]&t[v]];return n===1||n===2;});}
let orbits=0,tested=0;for(let a=0;a<45;a++)for(let b=a+1;b<45;b++){
 if(maps.some(p=>Math.min(p[a],p[b])*45+Math.max(p[a],p[b])<a*45+b))continue;
 orbits++;const [m,c,s]=bank([a,b]);
 for(let mask=0;mask<(1<<c.length);mask++)if(nbit[mask]>=3){
  tested++;if(good(m,s,c.filter((_,i)=>mask>>i&1)))throw Error("two deletions suffice");}
}
let wit=null;outer: for(let a=0;a<45;a++)for(let b=a+1;b<45;b++)for(let d=b+1;d<45;d++){
 const [m,c,s]=bank([a,b,d]);for(let i=0;i<c.length;i++)for(let j=i+1;j<c.length;j++)for(let k=j+1;k<c.length;k++)for(let l=k+1;l<c.length;l++){
  const adds=[c[i],c[j],c[k],c[l]];if(good(m,s,adds)){wit={ids:[a,b,d],dels:[old[a],old[b],old[d]],adds};break outer;}
 }
}
console.log({orbits,tested,wit});
```
