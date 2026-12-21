# Complete nonsystematic two-lie depth frontier and shallow graph census

Combines [the 15-read optimal fixed bank](https://github.com/eliottcassidy2000/math/blob/67a8ec4bc6f6df8a016c30c63bc8f67a28e1a413/research/gilbreath-two-lie-optimal-fifteen-read-physical-bank.md), [Gauss's systematic depth frontier](https://github.com/eliottcassidy2000/math/blob/6f946dfb4a360c2ee00b32628b36944fbf6c2ee1/research/gauss-gilbreath-two-row-cycle-all-distance-law.md), and [Shannon's shallow mixed-fault census](https://github.com/eliottcassidy2000/math/blob/6439b3023a64a68ccb5a2d25cdcdab3fb0bdfebf/research/shannon-gilbreath-shallow-mixed-fault-double-triangle-classification.md). All reads refer to Weil's 128-state actual-prime lane of length15 beginning at depth25.

The exact nonsystematic fixed totals for relative depths 1,2,3,4,5,6 are **20,16,16,16,15,15**. Thus depth27 already achieves 16, but the optimal 15 cannot appear until depth30. This is separate from Hadamard's adaptive 14 at depth28.

## 1. Shallow graph

At depth≤2 each physical read is a singleton (edge to a root) or a pair (phase edge of cyclic distance1 or2). Hamming distance on an even phase support is exactly its graph cut size. The all-eight support requires at least five root edges. If an E=15 bank existed, phase degree sum would be S=2E−s≤25. Every phase pair needs d_i+d_j−2m_ij≥5. So d_i≥2 (degree1 would force all other degrees≥4, giving S≥29), and at most one degree2. All phases of degree≤3 form an independent set. With all degrees≥3, S≤25 forces at least seven degree-three phases. If one degree2 exists, writing L for the number of degree≤3 phases gives S≥31−L, hence L≥6. In either case their total degree exceeds 15, impossible for an independent set in a 15-edge graph. Therefore 16 is the exact minimum at depth≤2 once a 16-bank is exhibited.

One 16-bank is
```
2 5
1 2
2 1
1 5
2 6
1 7
2 3
2 0
0 7
0 6
0 4
1 3
1 0
2 11
0 2
0 1
```
At depth≤1 Gauss's adjacent-pair argument gives 20 exactly; depth0 alone has at most15 cells and cannot meet the sphere bound.

## 2. Complete 15-bank depth test

At relative depths 3 and4 the palette gains four interval-of-four hyperedges (complement-equivalent masks). Depth4 also adds phase pairs at separation4. At depth5 two new square-wave four-sets arrive. Retain hyperedge multiplicities separately; do not replace them with ordinary edges. This is the exact tournament/hypergraph distinction.

For a candidate 15-bank choose its q four-set hyperedges, with the actual physical multiplicity bounds. At least five singleton/root edges s are required since every non-singleton read vanishes on the all-eight difference. Thus q≤10. The graph phase degrees must sum to 30−2q−s. Write
```
u_ij = 5 − (# chosen hyperedges separating phases i and j),
m_ij ≤ floor((d_i+d_j−u_ij)/2).
```
Every pair constraint requires d_i+d_j≥u_ij. Enumerate bounded integer degrees with that pair constraint, then enumerate graph edge multiplicities satisfying the displayed cap, and fill the remaining degree with root edges. The final check is all 127 nonzero even cuts, hyperedges included. This is exhaustive: every physical bank has its unique hyperedge multiset, singleton count, degree vector and graph-edge multiset. Degree and remaining-incidence pruning only removes impossible choices. Exact outputs:
```
depth 3: 251 hyperedge profiles, 1462 degree profiles, 8842 edge-search nodes, impossible.
depth 4: 251 hyperedge profiles, 1462 degree profiles, 201235 edge-search nodes, impossible.
depth 5: explicit 15-bank exists, found within the first 44 hyperedge profiles.
```
One depth5 optimum:
```
3 3
5 0
5 1
0 0
0 1
0 2
0 3
0 7
2 6
4 1
2 2
2 3
1 4
1 5
1 6
```

## 3. Full physical shallow census at distance5

At E=16, degree sum≤27 and again degrees≥2 with at most one degree2. The low-degree vertices are independent and total degree≤16. Enumerate s=5..9 (since minimum degree sum23) and degree profiles satisfying these conditions; then choose graph edge multiplicities and check every even cut. There are only **18 labeled mask banks**, splitting into exactly two dihedral types, and **43,008 distinct named physical banks**. Both use precisely five singleton reads. The profile breakdown is:
```
10 banks: phase degrees 2,3,3,3,3,4,4,5
8 banks:  phase degrees 3,3,3,3,3,4,4,4.
```
The two canonical mask multisets (minimum numeric complement represents each mask) are:
```
1,2,5,6,8,12,16,20,40,48,63,64,95,95,125,126   labeled=10
1,2,5,6,8,12,16,20,40,48,63,64,95,96,125,126   labeled=8
```
The complete physical count is obtained by multiplying binomial(capacity,multiplicity) for each mask and summing over the labeled banks. Each shallow cell mask has capacity1 or2 on this length15 lane. The two types are different degree profiles, not just alternative rooted drawings of one graph. Compare the earlier mixed-fault doubled triangle and the deep Gray comb.

## Exact replay of the depth exclusion

```js

function run(depth){
 const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
 const all=new Map();for(let s=0;s<=depth;s++)for(let i=0;i+s<15;i++){let m=0;for(let j=0;j<=s;j++)if((j&s)===j)m^=1<<((i+j)%8);m=Math.min(m,255^m);if(m){if(!all.has(m))all.set(m,[]);all.get(m).push([s,i])}};
 const can=m=>Math.min(m,255^m),cap=new Map([...all].map(([m,p])=>[m,p.length])),single=Array.from({length:8},(_,i)=>can(1<<i)),pair=[],quads=[...all.keys()].filter(m=>pc(m)===4),diffs=Array.from({length:255},(_,i)=>i+1).filter(d=>!(pc(d)&1));
 for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){let m=can((1<<i)|(1<<j));if(cap.has(m))pair.push([i,j,m,cap.get(m)])}
 const degreeMax=Array.from({length:8},(_,i)=>cap.get(single[i])+pair.filter(e=>e[0]===i||e[1]===i).reduce((s,e)=>s+e[3],0));let tested=0,nodes=0,profiles=0,found=null,byquad={};
 function test(qm){
  let q=qm.length;if(q>10)return false;
  let need=Array.from({length:8},()=>Array(8).fill(0));for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)need[i][j]=need[j][i]=5-qm.reduce((s,m)=>s+(pc(m&((1<<i)|(1<<j)))&1),0);
  let d=Array(8).fill(0),kmin=Array(8).fill(0),qdist=diffs.map(x=>qm.reduce((s,m)=>s+(pc(x&m)&1),0));
  function edges(s){tested++;let E=pair.map(([i,j,m,c])=>[i,j,m,Math.min(c,Math.floor((d[i]+d[j]-need[i][j])/2))]).filter(e=>e[3]>0);let rem=d.slice(),mult=Array(E.length).fill(0),suffix=Array.from({length:E.length+1},()=>Array(8).fill(0));
   for(let k=E.length-1;k>=0;k--){suffix[k]=suffix[k+1].slice();suffix[k][E[k][0]]+=E[k][3];suffix[k][E[k][1]]+=E[k][3]}
   function walk(k,p){nodes++;if(p<0)return false;for(let i=0;i<8;i++)if(rem[i]<0||rem[i]>suffix[k][i]+cap.get(single[i]))return false;
    if(k===E.length){if(p||rem.reduce((a,b)=>a+b,0)!==s)return false;let a=qm.slice();for(let i=0;i<8;i++)for(let j=0;j<rem[i];j++)a.push(single[i]);for(let i=0;i<E.length;i++)for(let j=0;j<mult[i];j++)a.push(E[i][2]);if(!diffs.every(x=>a.reduce((s,m)=>s+(pc(x&m)&1),0)>=5))return false;found=a.map((m,i)=>all.get(m)[a.slice(0,i).filter(x=>x===m).length]);return true}
    let [i,j,m,c]=E[k];for(let v=0;v<=c&&v<=rem[i]&&v<=rem[j]&&v<=p;v++){mult[k]=v;rem[i]-=v;rem[j]-=v;let ok=walk(k+1,p-v);rem[i]+=v;rem[j]+=v;if(ok)return true}return false}
   return walk(0,15-q-s)
  }
  for(let s=5;s<=15-q;s++){
   let target=30-2*q-s;
   // pair requirements and max degrees prune exact composition search
   function degrees(i,remain){if(i===8){if(remain!==0)return false;return edges(s)}
    let min=0;for(let j=0;j<i;j++)min=Math.max(min,need[i][j]-d[j]);
    let max=Math.min(degreeMax[i],remain);
    for(let v=min;v<=max;v++){
     d[i]=v;let low=0,high=0;for(let j=i+1;j<8;j++){let b=0;for(let k=0;k<=i;k++)b=Math.max(b,need[j][k]-d[k]);low+=b;high+=degreeMax[j]}
     if(remain-v<low||remain-v>high)continue;
     if(degrees(i+1,remain-v))return true
    }return false
   }
   if(degrees(0,target))return true
  }
  return false
 }
 function quadgen(i,marks){if(i===quads.length){profiles++;return test(marks)}let m=quads[i];for(let count=0;count<=cap.get(m)&&marks.length+count<=10;count++){if(quadgen(i+1,marks.concat(Array(count).fill(m))))return true}return false}
 let ok=quadgen(0,[]);return {depth,ok,profiles,tested,nodes,found};
}

for(let d of [3,4,5])console.log(run(d))
```

## Physical census replay

The 18 canonicalized labeled banks are listed below as degree vector; each bank is the multiset of mask integers, followed by its number of named physical placements. The graph sweep is independently reproducible by the same degree/edge enumeration above with q=0, E=16, s=5..9 and the low-degree constraints (do not stop on the first found bank).
```
3,3,4,2,5,3,3,4  1,2,5,6,8,20,20,24,32,48,63,64,80,95,125,126  1024
3,3,4,3,3,4,3,4  1,2,5,6,8,12,16,20,40,48,63,64,95,96,125,126  4096
3,3,4,3,4,3,3,4  1,2,5,6,8,12,20,24,32,48,63,64,80,95,125,126  4096
3,3,5,2,4,3,3,4  1,2,5,6,8,12,20,20,32,48,63,64,80,95,125,126  1024
3,4,2,5,3,3,4,3  1,3,4,10,10,12,16,24,32,40,63,65,80,96,125,127  1024
3,4,3,3,4,2,5,3  1,3,4,6,8,10,20,24,32,63,65,80,80,96,125,127  1024
3,4,3,3,4,3,3,4  1,3,4,6,8,10,20,24,32,48,63,64,80,95,125,126  4096
3,4,3,3,4,3,4,3  1,3,4,6,8,10,20,24,32,48,63,65,80,96,125,127  4096
3,4,3,3,5,2,4,3  1,3,4,6,8,10,20,24,32,48,63,65,80,80,125,127  1024
3,4,3,4,3,3,4,3  1,3,4,6,10,12,16,24,32,40,63,65,80,96,125,127  4096
3,5,2,4,3,3,4,3  1,3,4,6,10,10,16,24,32,40,63,65,80,96,125,127  1024
4,2,5,3,3,4,3,3  2,5,5,6,8,12,16,20,40,48,64,65,95,96,126,127  1024
4,3,3,4,2,5,3,3  2,3,4,5,10,12,16,40,40,48,64,65,95,96,126,127  1024
4,3,3,4,3,3,4,3  2,3,4,5,10,12,16,24,32,40,63,65,80,96,126,127  4096
4,3,3,4,3,4,3,3  2,3,4,5,10,12,16,24,40,48,64,65,95,96,126,127  4096
4,3,3,5,2,4,3,3  2,3,4,5,10,12,16,24,40,40,64,65,95,96,126,127  1024
4,3,4,3,3,4,3,3  2,3,5,6,8,12,16,20,40,48,64,65,95,96,126,127  4096
5,2,4,3,3,4,3,3  2,3,5,5,8,12,16,20,40,48,64,65,95,96,126,127  1024
```

Historical dictionary: the old K4 graph-XOR microcosm really is a cut graph at depths0–2, while the first triangular Lucas hyperedge at depth3 supplies new higher interactions; the Ferrers staircase budget is the sum of residual degrees; the earlier doubled-cycle degree-two versus degree-three Moore transition becomes the switch from the shallow graph to a mixed graph/hypergraph bank. This is exact parity correction against two wrong reports under the specified observation model, not a bound on actual prime gap heights.
