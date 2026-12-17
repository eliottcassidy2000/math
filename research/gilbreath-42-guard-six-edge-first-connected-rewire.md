# Six edges are necessary and sufficient to rewire the pinned 42-cycle into one cycle

Fix every site and every distinct prime label of the [published span-1103 placement](https://github.com/eliottcassidy2000/math/blob/82e54738fbe8b45e1cd614b09e27aebe3187eb43/research/fermat-gilbreath-full-wheel-sharp-42-cycle-span.md). Count a move by the number of removed edges, equally the number of inserted edges. The exact spectrum through size 6 is:

| Edges changed | All degree-two replacements | Connected |
|---:|---:|---:|
| 1–4 | 0 | 0 |
| 5 | 1 | 0 |
| 6 | 3 | 1 |

The connected six-edge switch removes
     
    (234,935) (18,959) (48,1031) (90,1061) (114,1001) (258,1085)

and inserts

    (234,1061) (18,1001) (48,935) (90,1031) (114,1085) (258,959).

The prime palette is unchanged, as is the site set and hence the entire wheel. The unique five-edge move is a hostile control: all degrees and all labels agree, but it forms more than one cycle.

## When two rectangles trade together

This answers the concrete question in the [three-edge trade note](https://github.com/eliottcassidy2000/math/blob/a8d814c8c3963a76fc5a32040e2247cc851b86ac/research/ramanujan-gilbreath-fixed-vertex-rainbow-three-edge-trades.md). A four-edge balanced difference consists of a simple alternating octagon or two alternating rectangles; take a shortest alternating circuit, and if it is a rectangle the complement must also be a rectangle. In each rectangle each new length differs from both old lengths, since the new edge shares one endpoint with each of the old edges. Thus two rectangles preserve the rainbow palette iff each supplies exactly the other's old pair of lengths.

For low-endpoint spacing a and high-endpoint spacing b, the two possible pairs of lengths have the same mean c, and their respective gaps are |a−b| and a+b. Consequently, for a disjoint-in-edges update with no inserted duplicates or preserved-edge collision, the exact test is: same mean c, same unordered pair {a,b}, and one old matching aligned and one crossed. A literal connected witness occurs at [the span-1061 40-cycle](https://github.com/eliottcassidy2000/math/blob/aa75239b79c0021659bc67d29392b4eea66a1763/research/fermat-gilbreath-full-wheel-sharp-36-40-cycle-spans.md):

    Remove (366,923) (24,683) (114,1025) (126,935).
    Insert (366,1025) (24,935) (114,923) (126,683).

The rectangles have spacings (252,102) and (102,252), both centers 734, and opposite changes of 51,408 in squared-length sum. The resulting graph is one cycle. At four edges the respective total/connected counts for the pinned lengths 20,22,24,26,28,30,32,34,36,38,40,42 are 0/0, 1/1, 0/0, 0/0, 4/1, 1/1, 1/1, 1/0, 1/1, 2/1, 2/1, 0/0 (36 uses the three-edge note's independent placement). Counts are for the named tables, not for all minimum-span placements.

## Exact replay

Choose the removed edges, treating repeated endpoints as separately marked slots. Degree conservation makes every insertion a bijection of those lower and upper slots. Reject existing edges, repeated inserted edges, and length marks not in the chosen removed set. Deduplicate by the two sets of edges, not by the choice of slot bijection. Finally test connectedness separately. This is the same distinction as the [boundary-versus-Gram archive](https://github.com/eliottcassidy2000/math/blob/f76f954e196f6127fbce4ff4cf8180d945b063b6/07-reflections/jc-boundary-relations-are-a-mod-two-presentation-not-a-gram-kernel-20260728.md): degree conservation, marked lengths, and connectivity are distinct checks. Here a preserved wheel does not even test the last two.

```js

function scan(w,k){
 const n=w.length,X=[],Y=[],L=[],pair=Array.from({length:n},()=>new Int16Array(n).fill(-1)),Lmap=new Map,Ekey=new Set;
 for(let t=0;t<n;t++){const a=w[t],b=w[(t+1)%n];X.push(Math.min(a,b));Y.push(Math.max(a,b));L.push(Math.abs(a-b));Lmap.set(L[t],t);Ekey.add(X[t]*2048+Y[t]);}
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(!Ekey.has(X[i]*2048+Y[j]))pair[i][j]=Lmap.get(Y[j]-X[i])??-1;
 const I=new Int8Array(k),T=new Int8Array(k), pos=new Int8Array(n).fill(-1), counted=new Set, ans=[];
 function match(row,used,len){
  if(row===k){
   const edges=Array.from(T,(j,h)=>[X[I[h]],Y[I[j]]]),mark=edges.map(([a,b])=>a*2048+b),key=[...I].join(",")+";"+mark.sort((a,b)=>a-b).join(",");
   if(new Set(mark).size<k||counted.has(key))return;counted.add(key);
   const E=Array.from({length:n},(_,i)=>[X[i],Y[i]]).filter((_,j)=>pos[j]<0).concat(edges);
   const seen=new Set([w[0]]),Q=[w[0]];
   for(let v=0;v<Q.length;v++)for(const [a,b] of E){const h=a===Q[v]?b:b===Q[v]?a:-1;if(h>=0&&!seen.has(h)){seen.add(h);Q.push(h)}}
   ans.push({R:Array.from(I,i=>[X[i],Y[i]]),S:edges,connected:seen.size===n});return;
  }
  const p=pair[I[row]];
  for(let j=0;j<k;j++)if(!(used>>j&1)){const a=p[I[j]],b=a<0?-1:pos[a];if(b<0||len>>b&1)continue;T[row]=j;match(row+1,used|1<<j,len|1<<b)}
 }
 function combos(t,x){if(t===k){match(0,0,0);return}for(let j=x;j<=n-k+t;j++){I[t]=j;pos[j]=t;combos(t+1,j+1);pos[j]=-1}}
 combos(0,0);return ans;
}
const w=[0,1103,150,791,234,935,366,1049,18,959,360,1013,426,1073,96,839,30,941,60,833,270,989,396,1055,6,1025,168,1031,48,1061,90,1019,180,1001,114,875,258,1085,24,971,294,1091];
const sizes=[1,2,3,4,5,6].map(k=>{const a=scan(w,k);return [a.length,a.filter(x=>x.connected).length]});
if(JSON.stringify(sizes)!=="[[0,0],[0,0],[0,0],[0,0],[1,0],[3,1]]") throw Error(JSON.stringify(sizes));
```

The pair encoding uses stride 2048 solely for the displayed placements, where all coordinates are <2048. Nothing here claims a consecutive-prime realization or a bound on Gilbreath's leading entry.
