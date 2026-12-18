# Eleven cyclic Steiner sheets on 31 tournament labels

The [six power sheets](./littlewood-tournament-31-six-disjoint-power-steiner-banks.md) can be retained, and five cyclic Steiner triple systems added. No power exponent is reused. In particular the [omission-degree criterion](./weil-tournament-triangle-omission-degree-for-mixed-fault-distance.md) now gives the exact minimum through q=9 lost triangles per edge:

    target distance 22: 3,410 distinct reads
    target distance 21: 3,255 distinct reads
    target distance 20: 3,100 distinct reads.

At q=10,11 there are full edge-capacity omission designs as well, but that criterion alone does not prove their switching distances. In all cases the state is a labeled switching difference, not an unlabeled tournament or Hamilton-path count.

## Construction

Work on the cyclic log labels Z/31 of the nonzero elements of F32, with generator t in the polynomial model t^5+t²+1. The six previous power sheets are translation invariant on these labels. Develop each line of five triples below by all 31 translations, independently for the five lines:

```
{0,1,3}  {0,5,15}  {0,8,17}  {0,4,11}  {0,6,18}
{0,1,4}  {0,8,22}  {0,2,12}  {0,5,16}  {0,6,13}
{0,1,6}  {0,4,12}  {0,2,11}  {0,7,17}  {0,3,16}
{0,1,8}  {0,2,21}  {0,3,18}  {0,4,9}  {0,6,17}
{0,1,26}  {0,8,18}  {0,4,24}  {0,3,12}  {0,2,16}
```

In each line the fifteen unordered cyclic pair distances, identified with the integers 1 through 15, occur once. Thus the developed triangles cover each pair exactly once: each distance has one cyclic orbit of 31 pairs. Distinct canonical translation representatives across the five lines and the six old power sheets certify disjointness. The following replay checks the developed sets directly, requiring neither the search for the lines nor classification of Steiner systems. A greedy exact cover on the 15 distance names produced the lines.

```js
const n=31;
function times(a,b){let c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&32)a^=37;}return c;}
function pow(a,e){let b=1;for(;e;e>>=1){if(e&1)b=times(a,b);a=times(a,a);}return b;}
const log=[];
for(let i=0;i<n;i++)log[pow(2,i)]=i;
const power=[1,3,5,7,11,15].map(e=>{
  const T=[];
  for(let x=1;x<=31;x++)for(let y=x+1;y<=31;y++)if((x^y)>y)
    T.push([x,y,x^y].map(z=>e*log[z]%n));
  return T;
});
const starts=[[[0,1,3],[0,5,15],[0,8,17],[0,4,11],[0,6,18]],[[0,1,4],[0,8,22],[0,2,12],[0,5,16],[0,6,13]],[[0,1,6],[0,4,12],[0,2,11],[0,7,17],[0,3,16]],[[0,1,8],[0,2,21],[0,3,18],[0,4,9],[0,6,17]],[[0,1,26],[0,8,18],[0,4,24],[0,3,12],[0,2,16]]];
const more=starts.map(S=>S.flatMap(t=>Array.from({length:n},(_,i)=>t.map(x=>(x+i)%n))));
const all=new Set();
for(const T of [...power,...more]){
  const pairs=new Map();
  if(T.length!==155)throw Error("size");
  for(const t of T){
    t.sort((a,b)=>a-b);
    const a=t.join(",");
    if(all.has(a))throw Error("overlap "+a);
    all.add(a);
    for(let u=0;u<3;u++)for(let v=u+1;v<3;v++){
      const p=t[u]+","+t[v];
      pairs.set(p,1+(pairs.get(p)??0));
    }
  }
  if(pairs.size!==465||[...pairs.values()].some(x=>x!==1))throw Error("pair index");
}
if(all.size!==1705)throw Error("union");
```

For 7≤q≤9 each omitted edge-capacity unit removes exactly 155 triangles, so the above bounds attain the edge-counting lower bound. The relevant move is to keep the additive-field charts and look for new translates in the multiplicative log chart, with disjointness checked at the level of physical triangle addresses.
