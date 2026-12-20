# With three or four weight-five rows, every six-row has at most one disjoint six-row

The [radical-coset condition](https://github.com/eliottcassidy2000/math/blob/6db6f63acb1a437f6af08165722da32deed9ce2f/research/euler-elliptic-nineteen-lane-residual-radical.md) places the projections of any two six-rows disjoint from the pinned six-row in the same radical coset. The 13-point code has only two types of coset containing multiple weight-six words: 16 of type (6,6,6,10) and 12 of type (6,6,6,6).

A projected weight-five row is a four-point plane meeting each of those two six-sets exactly once. The exact plane counts for a pair are seven and eight respectively, but in either case at most **two** compatible planes can be packed with pairwise intersections at most one. Therefore if there are three or four weight-five rows, any pinned six-row has at most one other six-row disjoint from it. In the graph on the weight-six names, disjointness is a matching. This improves the earlier maximum degree three in these two remaining profiles.

The replay enumerates all 256 residual words, 64 cosets, every pair of six-sets in each coset, and all compatible plane packs. No inside-bit assignments or unrelated cases are excluded.

```js

const rad=[0,0xf0f0,0xff00,0x0ff0], E=[];
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
for(let x=0;x<65536;x+=8){
 if(pc(x)%2)continue;
 let a=0;for(let y=x;y;y&=y-1)a^=31-Math.clz32(y&-y);
 if(!a)E.push(x);
}
const M=new Map();
for(const x of E){const a=Math.min(...rad.map(y=>x^y));if(!M.has(a))M.set(a,[]);M.get(a).push(x);}
const counts={}, representatives=E.filter(x=>pc(x)===4);
for(const vals of M.values()){
 const w=vals.map(pc).sort((a,b)=>a-b).join(",");
 counts[w]=(counts[w]??0)+1;
 const sixes=vals.filter(x=>pc(x)===6);
 if(!sixes.length)continue;
 const P=representatives.filter(x=>pc(x&sixes[0])%2);
 const common=P.filter(x=>sixes.every(y=>pc(x&y)===1));
 const expect=w==="6,6,6,6"?[32,0]:[31,6];
 if(P.length!==expect[0])throw Error("odd plane count");
 const h={};for(let i=0;i<sixes.length;i++)for(let j=i+1;j<sixes.length;j++){const Q=P.filter(x=>[i,j].every(t=>pc(x&sixes[t])===1));const count=Q.length;let b=0;function go(C,k){b=Math.max(b,k);for(let i=0;i<C.length;i++)go(C.slice(i+1).filter(x=>pc(x&C[i])<=1),k+1);}go(Q,0);h[[count,b]]=(h[[count,b]]??0)+1;}const key=w==="6,6,6,10"?"7,2":"8,2";if(JSON.stringify(h)!==JSON.stringify({[key]:w==="6,6,6,10"?3:6}))throw Error("pair spectrum");
}
if(counts["6,6,6,10"]!==16||counts["6,6,6,6"]!==12||M.size!==64)throw Error("coset spectrum");console.log(counts);

```
