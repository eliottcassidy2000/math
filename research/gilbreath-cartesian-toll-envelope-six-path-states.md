# Six extra path states for the twenty-toll Cartesian envelope

[The twenty-toll split-envelope certificate](https://github.com/eliottcassidy2000/math/blob/f5c43f677dad56b3c28cdeb5c8085379a2f31cf7/research/gilbreath-five-bit-cartesian-bank-split-envelope.md) combines twelve optimal banks at 6,553,909. Its three choice groups can instead be booked onto **one shallow replay with six extra scalar states in total** (at most one live per row), all retired by depth **12**, even though the common mandatory reads continue through depth 31. This computes the same worst score across banks, not a new prime endpoint.

## Exchange the bank maximum and the path maximum

The upper recurrence is max-plus. A path from row zero has base score given by its starting value minus every sibling toll on the path, using all common restorations and no optional ones. For one optional group, the worst bank chooses a named option whose edge the path misses, if there is one, and pays zero. If the path uses every toll in the group it pays the smallest restoration increment in that group. A path charges a cell at most once, since depths strictly increase. Since the groups form a Cartesian product, these worst choices are independent for each *fixed path*. Then maximize over paths. This is an exact exchange of two maxima; no disjointness of influence cones is required. In the stated groups every restoration increment is 32.

Each group charges only when all named locations lie on the path's sibling tape. For a path at column j, a left step ends at j−1 and charges j−1; a vertical step stays at j and charges j+1. These two options determine the following unique complete motifs (start depth and column, exact L/V word, end depth):

| Group | Start | Motif | End depth |
| --- | --- | --- | ---: |
| A | (3,152065) | LV | 5 |
| B | (7,209985) | LLVVV | 12 |
| C | (0,218232) | LV | 2 |

For B the first two named tolls force two left moves to column 209983. To pay the last toll at 209984 from there, the path must remain at 209983 through all three ensuing vertical steps. A and C are forced by the same two parent-edge choices. Zero compatible motifs would instead mean the group can be omitted entirely *from the worst-bank calculation*: every path misses some option, though the option can vary by path.

## Replay with a temporary path distinction

Keep the default max-plus score, but at each strict intermediate vertex of a motif retain one separate score for paths that have matched its complete prefix. Leaving the motif clears the mark. On the final motif edge subtract 32 only from the still-matched path, then merge with the unmarked score by max. For these motifs the intermediate times are respectively {4}, {8,9,10,11}, {1}. Hence there are exactly six extra scalar slots allocated in the sparse replay, never two live in one row. Subtracting 32 indiscriminately at the last edge would not be justified: other paths can use that edge without having paid the earlier siblings. Common restorations are simply charged on all paths at their own locations and may occur after the motif splice.

For arbitrary overlapping unique motifs, the same proof uses a set of still-matched prefixes as the state; discard each group as soon as it completes or mismatches. A Cartesian choice bank can always be reconstructed from a maximizing marked path by choosing one missed option in each unpaid group and a minimum-price option in each paid one. This gives a marked counterpart to the [guarded computation atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/guarded-computation) and separates the exact path constraint from an endpoint coalescence.

The JS below independently compares every coordinate of the three shallow actual-prime windows against the literal bank alternatives. The windows are disjoint, and no other optional or common restoration enters those collars by depth 12. Their equality plus the exact path argument suffices for the shared downstream envelope, where all mandatory tolls remain correctly priced. It does not rerun the full binary tail.

```js
function locate(g){
 const [d,x]=g[0],end=g.at(-1)[0],found=[];
 function rec(r,j,edges){
  if(r>end){found.push(edges);return;}
  const pin=g.find(([s])=>s===r);
  for(const b of [0,1])if(!pin||j+(b?-1:1)===pin[1])rec(r+1,j-b,[...edges,[r,j,b]]);
 }
 rec(d,x-1,[]);rec(d,x+1,[]);return found;
}
function sweep(top,R,groups,offset){
 const paths=groups.map(q=>locate(q));
 if(paths.some(x=>x.length!==1))throw Error("not unique");
 let g=top.slice(), f=g.map(v=>new Map([[0,v]])), cells=[];
 for(let r=0;r<R;r++){
  const h=f.slice(1).map(()=>new Map());
  for(let j=0;j<f.length;j++)for(const b of [0,1]){
   const k=j-b,t=j+(b?-1:1);
   if(k<0||k>=h.length)continue;
   for(const [mask,value] of f[j]){
    let s=mask,v=value-(g[t]&31);
    for(let a=0;a<paths.length;a++){
     const es=paths[a][0],i=r-es[0][0];if(i<0||i>=es.length)continue;
     const [,x,e]=es[i],same=j+offset===x&&b===e;
     if(i===0){if(same)s|=1<<a;}else if(!same)s&=~(1<<a);
     if(i===es.length-1){if(s>>a&1)v-=32;s&=~(1<<a);}
    }
    if(v>(h[k].get(s)??-Infinity))h[k].set(s,v);
   }
  }
  f=h;g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));
  cells.push(f.reduce((s,a)=>s+a.size-1,0));
 }
 return {values:f.map(x=>Math.max(...x.values())),cells};
}
function literal(g,R,pins,off){
 let f=g.slice();for(let r=0;r<R;r++){
 const T=(i)=>pins.some(([d,j])=>r===d&&off+i===j)?g[i]:g[i]&31;
 f=f.slice(1).map((v,i)=>Math.max(v-T(i),f[i]-T(i+1)));
 g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));
 }return f;
}
const N=6560000,z=new Uint8Array(N+1),p=[];
for(let q=3;q*q<=N;q+=2)if(!z[q])for(let j=q*q;j<=N;j+=2*q)z[j]=1;
for(let q=3;q<=N;q+=2)if(!z[q])p.push(q);
const G=[[[3,152064],[4,152065]],[[7,209984],[8,209983],[11,209984]],[[0,218231],[1,218232]]];
for(const q of G){
 const R=12,o=q[0][1]-40,top=Array.from({length:80},(_,i)=>(p[o+i+1]-p[o+i])/2-1);
 const a=sweep(top,R,[q],o),b=q.map(e=>literal(top,R,[e],o));
 if(a.values.some((v,i)=>v!==Math.max(...b.map(x=>x[i]))))throw Error("different envelopes");
 console.log(locate(q)[0],a.cells);
}
```
