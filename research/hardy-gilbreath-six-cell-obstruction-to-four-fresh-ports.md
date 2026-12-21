# Six extra cells certify the five-fresh-state cost of the 14-port seam

[Shannon's mixed rebuilding result](https://github.com/eliottcassidy2000/math/blob/1f7faf09c5fe825887d3daf3ca505e40e4900d0f/research/shannon-gilbreath-hybrid-cut-five-fresh-states-and-copying.md) gives width nine with exactly five fresh states, where a state built by copying and merging a safe set of old ports is not counted as fresh. The exact width-nine lower proof can be localized: in addition to Euler's nine fooling-set cells, only **six further required cells** are needed to force five fresh states. This is the minimum such set of extra cells for those fixed nine anchors.

## Missing-cell certificates and exact minimality

Each of the nine fooling-set cells is required and no all-ones rectangle can cover two. Hence any width-nine solution chooses exactly one rectangle for each anchor. Safe old-port blocks can be extended to maximal safe blocks for free. Fresh rectangles can be extended to maximal all-ones rectangles without increasing the fresh cost (they may turn into an old-block rectangle). Thus it is enough to enumerate these choices, as in the cited result. Extension is sound for the *partial* certificate too: feasibility of the smaller rectangles implies feasibility of the larger ones.

Fix the cap of four fresh rectangles. For each allowed anchored tuple, record the set of accepted cells that it misses. A set of extra required cells excludes all such tuples exactly when it hits every recorded missing set. Only inclusion-minimal missing sets matter. From 3,627 anchored tuples costing at most four, there are 469 distinct missing sets and just eight inclusion-minimal ones. In the same zero-based profile indices as Shannon's proof:
```
(4,1)
(0,7)
(8,1)
(8,8)
(2,4) (3,4)
(3,1) (11,2)
(1,2) (2,2) (11,2)
(1,2) (3,4) (11,2)
```
The first four lines are singletons and each cell in them is indispensable: some tuple covers every other word. The fifth and sixth lines are disjoint from one another and those first four, so any hit set needs at least two further cells. Choosing (2,4) and (11,2) covers all four remaining lines. Thus precisely six extra cells suffice, and fewer cannot. This is an exact deletion-critical statement conditional on retaining the fixed fooling-set anchors. It does not assert that 15 is the globally smallest witness set if different anchors or no anchored search are used.

## Standalone replay

```js
const A=[8309,10519,2583,515,11,3959,2064,128,5124,1,8,20,2049],
 B=[1537,1026,4300,8216,608,8608,288,1088,6144],
 C=[1,2,4,8,16,128,512,2048,96,8448,5120],
 F=[[0,4],[1,6],[2,1],[6,3],[7,5],[8,7],[9,0],[10,2],[12,8]];
const M=A.map(a=>B.reduce((z,b,i)=>z|((a&b)?1<<i:0),0)),
 full=M.reduce((z,c,i)=>z|(BigInt(c)<<BigInt(9*i)),0n),
 fm=F.map(([i,j])=>1n<<BigInt(9*i+j));
function rect(a,b) {
 let r=0n; for(let i=0;i<13;i++) if(a>>i&1) r|=BigInt(b)<<BigInt(9*i);
 return r;
}
const R=C.map(s=>({v:rect(A.reduce((z,x,i)=>z|((x&s)?1<<i:0),0),
 B.reduce((z,x,i)=>z|((x&s)?1<<i:0),0)),cost:0}));
for(let b=1;b<512;b++){
 let a=M.reduce((z,x,i)=>z|((x&b)===b?1<<i:0),0); if(!a)continue;
 let bb=511; for(let i=0;i<13;i++)if(a>>i&1)bb&=M[i];
 if(bb!==b)continue;
 let v=rect(a,b); if(!R.some(x=>x.v===v))R.push({v,cost:1});
}
const arr=fm.map(f=>R.filter(x=>x.v&f));
for(const x of R)if(fm.filter(f=>x.v&f).length>1)throw Error("not a fooling set");
let trials=0;const misses=new Set();
function dfs(t,c,v){
 if(c>4)return;
 if(t===9){trials++;misses.add(full^v);return;}
 for(const x of arr[t])dfs(t+1,c+x.cost,v|x.v);
}
dfs(0,0,0n);
const pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const small=[];
for(const m of [...misses].sort((a,b)=>pc(a)-pc(b)))if(!small.some(s=>(s&m)===s))small.push(m);
const expected=[[[4,1]],[[0,7]],[[8,1]],[[8,8]],[[2,4],[3,4]],[[3,1],[11,2]],[[1,2],[2,2],[11,2]],[[1,2],[3,4],[11,2]]].map(row=>row.reduce((m,[i,j])=>m|(1n<<BigInt(9*i+j)),0n));
if(trials!==3627||misses.size!==469||small.length!==expected.length||!small.every(m=>expected.includes(m)))throw Error("wrong obstruction core");
```

The same missing-set dual applies to any seam with a fooling set saturating the target width and any specified fresh-state budget. It makes the *words witnessing the repair price* explicit, rather than mistaking a geometric analogy or high path multiplicity for a lower bound. This is a local certificate refinement only; the wheel cutoff and its global peak are unchanged.
