# The Gold32 bridge register has an exact tournament median completion

The [minimal isometric bridge register](https://github.com/eliottcassidy2000/math/blob/a6884d2b0b5cd0805273769d138170e8b6f134da/research/elliptic-gold32-minimal-geodesic-bridge-register.md) has 42 core orders (84 when the two-name tail can swap). Encode each by its fifteen pair comparisons on the six core names. An arbitrary bit string now represents a tournament orientation instead of necessarily a strict order. The median of three such strings is pairwise majority.

**The smallest majority-closed family containing the register has exactly 70 core tournaments, or 140 with the free tail.** All 28 additions on the core are genuinely nontransitive, and their distances are ordinary comparison distances. For starts 56 and 57 no tail choice is present.

Use the common [block schedule](https://github.com/eliottcassidy2000/math/blob/6ca3e5f5b7420a0e850b9a70532306adf28bdcee/research/elliptic-gold32-reunion-orders-cubes-and-hexagons.md). The large component is C6 × C6: each C6 consists of the six transitive orientations on a triple, missing the two opposite directed cycles in the 3-cube. Each missing vertex is the majority of its three Hamming neighbors. Keep the other triple fixed, and then do the same in that triple. This forces all of Q3 × Q3 = Q6 into the completion, with no change to interblock comparisons. The 28 new orientations are exactly the choices with at least one cyclic triple: 12 with only the first triple cyclic, 12 with only the second cyclic, and 4 with both cyclic.

No more vertices are needed. The square on the small side meets the bridge strip P3 × K2 along an edge. The other end of the strip meets the large-side Q6 along an edge. To check closure across either join, the shared edge is a cube face, and the pieces on opposite sides have disjoint varying comparison coordinates outside its one free coordinate. For the square and strip, the square's additional coordinate is the comparison 340 versus 543; the strip varies the two comparisons of 543 with 1564 and 782 by taking them in a fixed order. For the strip and Q6, the strip's nonshared coordinates are those same two comparisons, now fixed on the whole large block; the square's additional coordinate is also fixed there. Project the lone input from the opposite piece onto the shared edge, retaining its free bit. The majority with the two inputs in the original piece is unchanged. Each piece is itself majority-closed, proving closure of the union. Projection and chaining along the shared edges also give shortest paths that flip each differing bit exactly once, so the completion is isometric in the comparison cube. Free tail swaps factor as K2 in both the register and its completion.

Thus an isometric geodesic register made entirely of orders does **not** have to admit internal medians. The missing median is exactly a Condorcet cycle in one or both named three-vertex blocks; even allowing every order on the core cannot supply such a median. This is a local finite graph statement, not a claim about elliptic ranks.

The number of unordered pairs at positive distances 1 through 9 in the 70-vertex core is 201, 500, 686, 562, 292, 114, 44, 14, 2.

```js
console.log((()=>{

const core=[340,543,1564,782,603,1865];
const P=a=>a.length?a.flatMap((v,i)=>P(a.filter((_,j)=>i!==j)).map(u=>[v,...u])):[[]];
const block=B=>B.reduce((A,b)=>A.flatMap(a=>P(b).map(s=>[...a,...s])),[[]]);
const m=a=>{let b=0,j=0;for(let i=0;i<core.length;i++)for(let k=i+1;k<core.length;k++,j++)if(a.indexOf(core[i])>a.indexOf(core[k]))b|=1<<j;return b};
const Ss=block([[340,543],[1564],[782],[603,1865]]).map(m),Ll=block([[340,782,1564],[543,603,1865]]).map(m),Bb=block([[340],[1564],[543],[782],[603,1865]]).map(m);
const med=(a,b,c)=>(a&b)|(a&c)|(b&c);
function cl(V){let T=[...V],Q=new Set(T);for(let i=0;i<T.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++){let z=med(T[i],T[j],T[k]);if(!Q.has(z)){Q.add(z);T.push(z)}}return T;}
const count=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
const active=V=>count(V.reduce((s,x)=>s|(x^V[0]),0));
const T=cl([...Ss,...Ll,...Bb]),A=cl(Ll),U=[...Ss,...Ll,...Bb],set=new Set(P(core).map(m));
if(T.length!==70||A.length!==64||T.filter(x=>set.has(x)).length!==42||active(T)!==9)throw Error("wrong median closure");
const H={};for(let i=0;i<T.length;i++)for(let j=0;j<i;j++)H[count(T[i]^T[j])]=(H[count(T[i]^T[j])]??0)+1;
return {lengths:[Ss.length,Ll.length,Bb.length,T.length],active:active(T),distanceHist:H};

})());
```
