# Thirty vertices realize the affine-cube nine-read code

In the clean mirror-triangle model, [Hardy](./hardy_blue_nine_reads_24_vertices_and_two_error_witness_20261211.md) proved that 24 physical vertices and nine reads suffice to correct one bad read on five bits, without requiring a full linear all-circuit bank. His cheapest code has six weight-three words. Euler showed that four is the abstract optimum among nine queries; [Kaczynski](https://github.com/eliottcassidy2000/math/commit/e7bc4978cd8c5899f0c39642abe70eab4f521ff6) found this abstract optimum at 60 vertices when restricted to the seven fixed full-bank cores.

**The affine-cube optimum actually costs exactly 30 vertices in the unrestricted clean model.** At 24 and 28 vertices the minimum is six weight-three words, as confirmed by the complete small-host census below. This treats physical boards with arbitrary selected induced circuits, not just puncturings of full banks. It uses no external graph catalogue.

## Thirty-vertex witness

Take the simple cubic interaction graph in the following edge order, and use one shared mirror pair per link (15 pairs, or 30 actual tournament vertices):
```
[[0,1],[0,2],[0,3],[1,2],[1,3],[2,4],[3,5],[4,6],
 [4,7],[5,8],[5,9],[6,8],[6,9],[7,8],[7,9]].
```
The nine induced circuit edge masks are
```
2790, 2808, 5350, 5368, 9062, 9080, 17766, 17784, 30720.
```
The first eight masks are seven-cycles; the ninth is a four-cycle. The 32 codewords have weight distribution
```
weight: 0  3   4  5  7  8
count : 1  4  14  8  4  1.
```
In a decoder of radius one, a uniformly random pair of wrong answers causes miscorrection on exactly 3 times the number of weight-three words among the 36 pairs: a radius-one ball around a weight-three codeword contains exactly three weight-two error vectors, and the balls are disjoint. Thus the best conditional two-error miscorrection rate drops from 1/2 at 24 or 28 physical vertices to 1/3 at 30. This is not a model for arbitrary correlated hardware errors.

## Why the census covers all costs below 30

The clean all-equality realization uses each mirror pair in at most two triangle orbits. It follows that nine-query recovery on five bits must come from at most nine marked triangle orbits if there are fewer than 30 physical vertices. The comparison graph is simple and subcubic. An induced circuit lies entirely in a connected component, and all link signs can be set independently, so reads supported on different components yield a direct product of their local linear codes. If at least two components carry positive rank whose ranks sum to five, nine queries cannot give distance three in each component: the minimum lengths at ranks 1,2,3,4 are at least 3,5,6,7 respectively, by disjoint radius-one balls. The cheapest rank split is therefore 1+4, costing ten queries. Components with no selected reads can be dropped; they cannot make the retained component cheaper.

The retained connected component must have cycle rank at least five. For at most seven vertices a connected subcubic graph has cycle rank at most four, by its degree sum. With eight vertices it therefore has 12 edges and is cubic. With nine vertices it has 13 edges, with one degree-two site and all others cubic. These are all possibilities under 30; the excess-rank case on ten marks already costs at least 30. The eight-site and nine-site hosts have no adjacent spare slots that could double a link; their ordinary physical costs are respectively 24 and 28. This also explains why no omitted order in that interval needs separate treatment.

The generator fixes the neighbors of one vertex to 1,2,3 in the cubic case and the two neighbors of the unique degree-two vertex to 1,2 in the second case. A relabeling puts every possible graph into the corresponding normalized family. It lists 553 and 10,095 labeled edge sets respectively, including disconnected sets that are then discarded. In each connected graph a spanning tree gives a literal cycle basis. Every cycle-space word with nonzero support and connected degree-two support is a simple circuit; testing the omitted edges rejects precisely the chorded words. For every nine-element subset of the induced circuit list, evaluating the five-dimensional characters is exhaustive. The two lower rows have six minimum-weight words. The same script finds the above ten-site witness quickly (it is not an exhaustive ten-site graph census, nor is one needed).

## Exact replay

```js
function pc(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return ((((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24);}
const tally={}, minima={};
function generate(n,deg,start, stopAtFour=false){
 let E=start.slice();deg=deg.slice();
 const blocked=new Set(E.map(([a,b])=>a*n+b));
 for(const [a,b] of E){deg[a]--;deg[b]--;}
 function rec(i){
  while(i<n&&deg[i]===0)i++;
  if(i===n){tally[n]=(tally[n]??0)+1;return inspect(n,E)&&stopAtFour;}
  const candidates=[];for(let j=i+1;j<n;j++)if(deg[j]>0&&!blocked.has(i*n+j))candidates.push(j);
  const k=deg[i];if(candidates.length<k)return false;
  function choose(t,q){
   if(!q){deg[i]=0;const yes=rec(i+1);deg[i]=k;return yes;}
   for(let z=t;z+q<=candidates.length;z++){
    const j=candidates[z];deg[j]--;E.push([i,j]);const yes=choose(z+1,q-1);
    E.pop();deg[j]++;if(yes)return true;
   }
   return false;
  }
  return choose(0,k);
 }
 return rec(0);
}
function inspect(n,E){
 const N=E.length,parent=Array.from({length:n},(_,i)=>i),tree=Array.from({length:n},()=>[]),outside=[],find=i=>parent[i]===i?i:find(parent[i]);
 for(const [j,[u,v]] of E.entries()){const a=find(u),b=find(v);if(a===b)outside.push(j);else{parent[a]=b;tree[u].push([v,j]);tree[v].push([u,j]);}}
 if(outside.length!==N-n+1)return false;
 function path(u,t,p){if(u===t)return 0;for(const [v,j] of tree[u])if(v!==p){const r=path(v,t,u);if(r>=0)return r^(1<<j);}return -1;}
 const bas=outside.map(j=>{const [a,b]=E[j];return path(a,b,-1)^(1<<j);});
 const total=1<<bas.length, fat=E.map(([a,b])=>(1<<a)|(1<<b)),mask=(1<<N)-1;
 const words=Array.from({length:total},(_,u)=>bas.reduce((s,b,j)=>s^((u>>j&1)?b:0),0));
 const ok=[];
 for(let x=1;x<total;x++){
  const w=words[x],V=fat.reduce((s,z,j)=>s|((w>>j&1)?z:0),0);
  let r=V&-V,o=0;while(r!==o){o=r;for(let z=w;z;z&=z-1){const m=fat[31-Math.clz32(z&-z)];if(r&m)r|=m;}}
  if(r!==V)continue;
  let chord=false;for(let z=mask^w;z;z&=z-1){const m=fat[31-Math.clz32(z&-z)];if((m&V)===m){chord=true;break;}}
  if(!chord)ok.push(x);
 }
 if(ok.length<9)return false;
 for(let f=total===32?0:1;f<(total===32?1:total);f++){
  const A=ok.filter(x=>!(pc(f&x)&1));if(A.length<9)continue;
  const C=[...new Set(Array.from({length:total},(_,j)=>A.reduce((s,a,i)=>s|((pc(a&j)&1)<<i),0)))].filter(Boolean);
  if(C.length!==31)continue;
  function rec(m,k,w){
   if(k===0){let t=0;for(const c of C){const d=pc(c&w);if(d<3)return false;t+=+(d===3);}
    if(t<(minima[n]?.weight??99)){minima[n]={weight:t,E:E.slice(),reads:A.filter((x,i)=>w>>i&1).map(x=>words[x])};}
    return t===4;
   }
   while(pc(m)>=k){const b=m&-m;m^=b;if(rec(m,k-1,w|b))return true;}
   return false;
  }if(rec((1<<A.length)-1,9,0))return true;
 }
 return false;
}
generate(8,Array(8).fill(3),[[0,1],[0,2],[0,3]]);
generate(9,[2,3,3,3,3,3,3,3,3],[[0,1],[0,2]]);
if((minima[9]?.weight??99)>4)generate(10,Array(10).fill(3),[[0,1],[0,2],[0,3]],true);
console.log({tally,minima});
```
