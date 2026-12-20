# The maximum-double-coverage dyadic pattern is unique

The [exact critical-wheel Pareto frontiers](https://github.com/eliottcassidy2000/math/blob/438162778c08f80fe99a5d651fdf40acf9bb4f17/research/shannon-riesel-critical-wheel-exact-two-coverage-pareto.md) give the maximum double cover at periods 24,80,112. There is now a sharp structural classification of the dyadic placements which attain those extrema.

In all three cases the maximizing dyadic pattern is unique up to rooted binary-tree symmetry: put the order-2 guard on one parity half; place **all higher pure dyadic guards disjointly inside that same half**, covering all but one of its rows. Hence the other half is uncovered by pure guards, one row has pure multiplicity one, and every remaining row has pure multiplicity two. The labels of the pure guards determine a nested sibling decomposition relative to the unique singleton row in the chosen half.

This is the opposite of the ordinary complete-cover arrangement, in which the dyadic guards are disjoint across the entire axis and leave one globally uncovered row. Robust maximization does not simply reuse the ordinary nested cover. There are exactly 2^a maximizing labeled pure placements (choose the parity half and its singleton row).

```
q    period    optimal (C1,C2)   pure row load counts (0,1,2)
3      24           (16,13)                  (4,1,3)
5      80           (52,47)                  (8,1,7)
7      112          (68,65)                  (8,1,7)
```

The same recursion also classifies the extrema of occupied *odd columns* among placements attaining these robust Pareto endpoints: 1–2 at q=3, 2–3 at q=5, and 4–5 at q=7. Thus the full-cover requirement uses every odd column bijectively, whereas maximum double coverage forces an actual clustering into strictly fewer columns.

## Exact rooted-tree dynamic program

For each labelled pure phase family, canonically encode the rooted binary tree by sorting its two children recursively, keeping the guard mark at its depth. This yields exactly 6,26,26 types. The following calculation does not assume that the nested overlapping pattern wins. It enumerates all types.

For each type compute the optimal score 1000·C₂+C₁ of a single odd column assigned an arbitrary subset of mixed guard labels. At each dyadic node, the guards whose assigned depth equals the node must occupy that node; all deeper guards split arbitrarily among its children. A leaf's inherited mixed count can be capped at 2, since the score only tests multiplicity one and two. Then distribute the named mixed guard subsets among q odd columns, with no omissions or repetitions. Track the minimum and maximum number of occupied columns among tied optimal plans. The multiplier 1000 exceeds the total period, so the objective first maximizes double coverage and then ordinary coverage.

```js
const result=(()=>{
const all=[];
for(const {q,a,B} of [{q:3,a:3,B:[0,2,3]},{q:5,a:4,B:[0,1,2,3,4]},{q:7,a:4,B:[0,1,2,2,3,4,4]}]){
 const n=1<<a,m=B.length,full=(1<<m)-1,types=new Map;
 function sig(R,k=0,r=0){let mark=k>0&&R[k-1]===r?"1":"0";if(k===a)return mark;return mark+"("+[sig(R,k+1,r),sig(R,k+1,r+(1<<k))].sort().join(",")+")";}
 function f(k,R){if(k>a){let s=sig(R);if(!types.has(s))types.set(s,{R,orbit:0});types.get(s).orbit++;return;}for(let r=0;r<(1<<k);r++)f(k+1,[...R,r]);}f(1,[]);
 const at=Array.from({length:a+1},(_,k)=>B.reduce((s,b,i)=>s|(b===k?1<<i:0),0));
 let results=[];
 for(const {R,orbit} of types.values()){
  let base=Array.from({length:n},(_,y)=>R.reduce((s,r,i)=>s+Number(y%(1<<(i+1))===r),0)),memo=new Map();
  function col(k,r,M,h){
   let key=[k,r,M,h].join();if(memo.has(key))return memo.get(key);
   let here=M&at[k],p=here.toString(2).replaceAll("0","").length;h=Math.min(2,h+p);M&=~here;let v=-1;
   if(k===a){let z=base[r]+h;v=(z>=2?1000:0)+(z>=1?1:0);}
   else for(let L=M;;L=(L-1)&M){v=Math.max(v,col(k+1,r,L,h)+col(k+1,r+(1<<k),M^L,h));if(!L)break;}
   memo.set(key,v);return v;
  }
  let dp=Array(full+1).fill(-Infinity),mn=Array(full+1).fill(Infinity),mx=Array(full+1).fill(-Infinity);dp[0]=0;mn[0]=mx[0]=0;
  for(let j=0;j<q;j++){let next=Array(full+1).fill(-Infinity),nn=Array(full+1).fill(Infinity),xx=Array(full+1).fill(-Infinity);for(let M=0;M<=full;M++)for(let S=M;;S=(S-1)&M){let u=dp[M^S]+col(0,0,S,0),k=Number(!!S);if(u>next[M]){next[M]=u;nn[M]=mn[M^S]+k;xx[M]=mx[M^S]+k;}else if(u===next[M]){nn[M]=Math.min(nn[M],mn[M^S]+k);xx[M]=Math.max(xx[M],mx[M^S]+k);}if(!S)break;}dp=next;mn=nn;mx=xx;}
  let v=dp[full],bh={};for(const h of base)bh[h]=(bh[h]??0)+1;results.push({R,orbit,v,bh,columns:[mn[full],mx[full]]});
 }
 let best=Math.max(...results.map(z=>z.v));all.push({q,a,types:types.size,best:[best%1000,Math.floor(best/1000)],winners:results.filter(z=>z.v===best),maxDouble:results.filter(z=>Math.floor(z.v/1000)===Math.floor(best/1000)).map(z=>({...z,ordinary:z.v%1000}))});
}
return all;
})();
const want=[
 [3,3,6,16,13,8,[0,0,2],[1,2]],
 [5,4,26,52,47,16,[0,0,2,6],[2,3]],
 [7,4,26,68,65,16,[0,0,2,6],[4,5]]
];
for(let i=0;i<result.length;i++){const z=result[i],w=want[i],b=z.winners[0];
 if(z.q!==w[0]||z.a!==w[1]||z.types!==w[2]||String(z.best)!==String(w.slice(3,5))||
 z.maxDouble.length!==1||z.winners.length!==1||b.orbit!==w[5]||
 String(b.R)!==String(w[6])||String(b.columns)!==String(w[7]))throw Error("shape");
}
```

This is a marked binary-tree geometry for the tradeoff between covering and overdubbing, with the source [critical factorial cover theorem](https://github.com/eliottcassidy2000/math/blob/3976441fe20e8874c483f2f66614af68ec9b3a28/research/shannon-riesel-nested-wheel-exact-max-factorial-covers.md), the [critical erasure topology](https://github.com/eliottcassidy2000/math/blob/f6e1aedabdea9f599182e2f02314184e8655c036/research/riesel-critical-factorial-covers-erasure-and-hole-topology.md), and the [rectangular CRT ownership board](https://github.com/eliottcassidy2000/math/blob/a0fb4d148a15505e5493f8735ef5792247a71caf/research/riesel-24-crt-rectangularizations-torus-slicing.md). It proves the unique maximizing pure template in these three critical wheels, not a general theorem for arbitrary odd part or the Riesel minimum.
