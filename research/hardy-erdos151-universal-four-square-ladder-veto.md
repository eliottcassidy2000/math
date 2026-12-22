# Erdős #151: four-square ladder veto without any odd-cycle restriction

The earlier [bipartite ladder compiler](https://github.com/eliottcassidy2000/math/commit/974e71c644f300d0df36c14e4750b839c342007d) excluded four consecutive squares when there is no pentagon. The restriction is unnecessary for this particular subgraph. I replayed all seven boundary matchings, including direct same-rail connections that create pentagons. Every one of the 7*8192=57344 internal matching charts fails the relaxed novel-neighbor capacity test.

**Theorem.** A fully pinched cubic module graph in the reduced degree-nine setting contains no four-square ladder as a subgraph, whether or not it contains pentagons. In particular any square cluster attaining volume N_Q=2S+2 has at most three squares. Combined with the [singleton and double-square exclusion](https://github.com/eliottcassidy2000/math/commit/363bc4ad45fabb006ef7fc1849a18414d6f171b2), every volume-tight cluster is exactly a three-square open ladder. This is applicable to the [three-halves pentagon equality](https://github.com/eliottcassidy2000/math/commit/3d92f59bccc88f4c542afa5e49ad0a24bc60ac5c).

## Exact boundary coverage
There are five rungs 01,23,45,67,89 and eight rail edges. The six interior vertices already have cubic degree. Each boundary vertex has one outstanding edge. The only possible additional INTERNAL edges are between the two end rungs (each rung already exists), hence an arbitrary partial matching of K2,2: empty, any of four single edges, or either perfect matching. Remaining stubs lead outside. Their exterior endpoints may coincide, without changing distinct stub edge labels. They cannot be incident to a tested site whose two endpoints are internal. A tested site has all four possible ordinary closing connectors among the 13 original edges; the matching on each determines every known low closing neighbor there. Thus a novel-return failure at any tested site is independent of unenumerated boundary sewing and external sharing. This is exactly the previous compiler, with no parity restriction on added chords. Both same-rail matchings are now included.

The counts for matching masks 0,1,2,4,6,8,9 are all zero, including same-rail singletons 1 and 8 and same-rail perfect matching 9.

## Standalone replay (original compiler with only boundary list widened)
```js

const ladder=Array.from({length:5},(_,i)=>[2*i,2*i+1]).concat(Array.from({length:4},(_,i)=>[[2*i,2*i+2],[2*i+1,2*i+3]]).flat());
function chart(E,m,safe,closed){
 const n=1+Math.max(...E.flat()),A=Array.from({length:n},()=>[]);
 E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
 let capacity=0,free=0,pages=0,final=0;
 for(let mask=0;mask<2**m;mask++){
  let M=[],O=[],L=E.map(()=>[]),R=E.map(()=>new Set),G=E.map(()=>new Set),H=E.map(()=>new Set);
  const put=(i,j)=>{G[i].add(j);G[j].add(i)};
  for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++)if(E[i].some(u=>E[j].includes(u))){put(i,j);H[i].add(j);H[j].add(i)}
  for(let e=0;e<m;e++){let[u,v]=E[e],p=A[u].filter(x=>x!==e),q=A[v].filter(x=>x!==e);M[e]={};O[e]={};
   for(let k=0;k<2;k++){let a=p[k],b=q[k^((mask>>e)&1)],c=q[k^1^((mask>>e)&1)];M[e][a]=b;M[e][b]=a;O[e][a]=c;O[e][c]=a;L[a].push(b);L[b].push(a);put(a,b)}
  }
  for(let i=0;i<E.length;i++)for(let v=0;v<m;v++){let f=O[v][i];if(f===undefined||f>=m)continue;let x=M[f][v];if(H[i].has(x)||L[i].includes(x)||i===x)continue;R[i].add(x);R[x].add(i);put(i,x)}
  if(R.some((r,i)=>safe[i]&&r.size>1+L[i].length-new Set(L[i]).size))continue;
  capacity++;if(!closed)continue;
  let K4=false;for(let i=0;i<m;i++)for(let j of G[i])if(j>i)for(let k of G[j])if(k>j&&G[i].has(k))for(let l of G[k])if(l>k&&G[i].has(l)&&G[j].has(l))K4=true;
  if(K4)continue;free++;
  const pg=(i,j)=>[...G[i]].filter(k=>G[j].has(k)).length;
  if(G.some((s,i)=>[...s].some(j=>pg(i,j)>(L[i].includes(j)?3:4))))continue;
  pages++;
  // If all forced neighbors are high-face or known low, a saturated known
  // low edge cannot accommodate the distinct extra center common neighbor.
  if(G.some((s,i)=>s.size===H[i].size+new Set(L[i]).size&&L[i].some(j=>pg(i,j)===3)))continue;
  final++;
 }return [capacity,free,pages,final];
}

for(let p=0;p<16;p++){
 let pair=[];for(let j=0;j<4;j++)if((p>>j)&1)pair.push([j>>1,8+(j&1)]);
 if(new Set(pair.flat()).size!==2*pair.length)continue;
 let E=ladder.map(x=>x.slice()).concat(pair),ext=10;
 for(let u of [0,1,8,9])if(!pair.some(e=>e.includes(u)))E.push([u,ext++]);
 let safe=E.map(([u,v],i)=>i<13&&u>=2&&v>=2&&u<8&&v<8);
 let r=chart(E,13,safe,false);
 console.log(p,pair,r);
 if(r[0]!==0)throw Error("survivor");
}

```

No proof of unrestricted #151 is claimed. The next precise target is closure of the general triangle-free square-union catalog under the universal ladder veto, then the four-contact three-square ladder.
