# A Petersen comparison bank survives two erasures but has no two disjoint decoders

Transfer the [two-palette Pascal certificate](https://github.com/eliottcassidy2000/math/blob/69a32f332c5fa79a474171037948cb05b1748899/research/gilbreath-pascal-two-color-cut-certificate.md) to the [cubic Moore collar](https://github.com/eliottcassidy2000/math/blob/main/research/petersen-four-thirds-oriented-two-factor-matrix-collar.md). Label the ten sites by the 2-subsets of a five-set. A Petersen comparison is the XOR of bits at two disjoint labels. The target marks all ten sites. A one-shot decoder is a spanning odd-degree edge set, and palettes must be edge-disjoint. Code below independently builds the graph from the five-set and checks every reported bank.

The minimum odd cut has size three. For an odd side take the smaller side of size 1, 3 or 5, and use the degree sum 3|S|−2e(S). The graph is triangle-free because three pairwise disjoint duads require six labels; the size-three side has at most two edges and the size-five side at most six by Mantel. Singleton cuts attain three. Thus any two flagged erasures still permit one decoder, and some three erasures do not.

But two disjoint odd-degree decoders in a cubic graph must both be perfect matchings: at each vertex their odd degrees must sum to at most three. The Petersen bank has six perfect matchings and none are disjoint (the replay checks all 15 pairs). In the union-of-palettes language, two color classes would make an even-cycle 2-factor, while the Petersen collar only offers two pentagons. This is stronger than just importing the ordinary failure of a cubic three-edge-coloring: Petersen has no *two* independent full palettes even though *every two* erased comparisons are tolerable.

## Minimum extra comparisons

Only additional distinct simple comparisons are allowed. The exact additions needed for two, three and four palettes are **1, 2 and 5** respectively.

| Palettes | Minimum added | Number of banks attaining it |
|---|---:|---:|
| 2 | 1 | all 30 single nonedges |
| 3 | 2 | 150 of 435 two-nonedge sets: 90 disjoint and 60 meeting |
| 4 | 5 | all 144 nonedge perfect matchings |

For three palettes and just one added edge, all vertex degrees in the union are exactly three (any available degree is at most four, and the union degree has to be odd). A used added edge could thus be balanced only by deleting the very same edge, which was not in the base bank. So one extra does not work. For two extras with disjoint endpoints the union must again be cubic. The two removed old edges must pair the four endpoints; exactly 90 candidate pairs of nonedges have such an alternate pairing and all pass the replay. When the two added edges meet at v, their outer endpoints must be adjacent in the base, because at minimum the union omits precisely that edge and uses degree five at v. There are six such edges among the six nonneighbors of v (these induce a hexagon), giving 60 successful pairs. A program that searched only for perfect matchings would miss all 60 meeting repairs. In each of those 60, one decoder uses a three-edge star at v plus three independent dyads, while the other two can be perfect matchings. For four palettes every vertex needs degree at least four, so five added comparisons is a lower bound and any equality bank adds a matching. Each repaired graph at equality is 4-regular, so perfect matchings are now sufficient to search.

This is an exact obstruction and repair for a finite comparison bank on freely varying bits. The adjacent-depth Pascal path bank still has the original red/blue certificate; these extra edges are not claimed to be legal Pascal reads and the result gives no integer sign theorem.

## Replay

```js
const V=Array.from({length:5},(_,i)=>i)
  .flatMap(i=>Array.from({length:4-i},(_,j)=>[i,i+j+1]));
const P=[],N=[];
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)
  (V[i].some(x=>V[j].includes(x))?N:P).push([i,j]);
function flags(E){
  let parity=0,old=0,J=[];
  const B=E.map(([i,j])=>(1<<i)|(1<<j));
  for(let g=1;g<(1<<E.length);g++){
    const v=g^(g>>1),z=v^old;
    parity^=B[31-Math.clz32(z)];
    if(parity===1023)J.push(v);
    old=v;
  }
  return J;
}
function pack(E,k){
  const J=flags(E);
  function find(used,need,i){
    if(!need)return true;
    for(;i<J.length;i++)
      if(!(used&J[i])&&find(used|J[i],need-1,i+1))return true;
    return false;
  }
  return find(0,k,0);
}
if(flags(P).length!==64||pack(P,2))throw Error("base bank");
let ones=0,meet=0,apart=0;
for(let i=0;i<N.length;i++){
  if(pack([...P,N[i]],2))ones++;
  for(let j=i+1;j<N.length;j++)if(pack([...P,N[i],N[j]],3)){
    if(N[i].some(x=>N[j].includes(x)))meet++;else apart++;
  }
}
function match(v){
  if(!v.length)return [[]];
  return v.slice(1).flatMap(b=>{
    const e=[v[0],b];
    return match(v.filter(x=>x!==e[0]&&x!==b)).map(M=>[e,...M]);
  });
}
const add=match([...Array(10).keys()]).filter(M=>
  M.every(([i,j])=>N.some(([a,b])=>i===a&&j===b)));
const fours=add.filter(M=>pack([...P,...M],4)).length;
if(ones!==30||meet!==60||apart!==90||add.length!==144||fours!==144)
  throw Error([ones,meet,apart,add.length,fours]);
```
