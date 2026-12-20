# An unnamed Paley histogram can lose Hamilton-path counts

For p≡3 mod 4 let the starting-phase count at t be the number of square-difference arcs from t into a centered reflection-symmetric support A⊂F_p. The unnamed histogram records the number of phases with each count. Using nonsquare arcs instead gives the same histogram by reflection and does not change induced directed-cycle or Hamilton-path counts. The [histogram reads the induced score multiset](https://github.com/eliottcassidy2000/abstract-structures/blob/6349f53a6c9d773ab4b8d89c8fba0973de29d0b7/abstract-concepts/paley-ramp-unnamed-histogram-decodes-tournament-scores.md), but not the induced tournament.

At p=11 there are **exactly two** histogram keys admitting more than one centered induced isomorphism class, and each key has exactly two such classes:

| Representatives | Common histogram (from count 0) | Directed 4-cycles | Directed Hamilton paths |
|---|---|---|---|
| {0,±1,±2}, {0,±1,±3} | 0,2,5,3,1,0 | 4,3 | **11,15** |
| ±{1,2,3}, ±{1,2,4} | 0,1,3,5,2,0,0 | 6,7 | **29,29** |

The first pair is the [five-vertex collision](https://github.com/eliottcassidy2000/math/blob/9d9209dc21b9daa240c6275e2f21be355d3689d8/research/riemann-paley-unnamed-histogram-five-vertex-collision.md). Its new Hamilton-path distinction shows that the score read does not even determine a Chan–Pak path count. The second pair is center-free and shows a different failure: **even adding the exact Hamilton count does not repair the loss of the induced tournament**. The four-cycle statistic separates both pairs.

There are no nonisomorphic histogram collisions at p=3 or p=7, by the full small census below. Also no collision is possible at any p on at most four vertices: the histogram determines the score list, and the four tournaments on four vertices have distinct score lists (0,1,2,3), (1,1,1,3), (0,2,2,2), (1,1,2,2). For three or fewer the same statement is immediate. Thus p=11 is the first tournament prime, five is the minimum support size, and six is the minimum if the support must omit its center (an even-size support). This is a marked finite tournament statement, not an assertion about all three-nonsquare ramp supports, prime starts, or the general Chan–Pak conjecture.

## Exact replay

```js
function census(p,skipCenter){
 const m=(p-1)/2,Q=new Set(Array.from({length:m},(_,i)=>(i+1)**2%p));
 const edge=(a,b)=>Q.has((b-a+p)%p),groups=new Map();
 function iso(a,b){
  if(a.a.length!==b.a.length)return false;
  const U=a.a.map((v,k)=>[v,a.d[k]]).sort((x,y)=>x[1]-y[1]);
  const P=[],used=new Set;
  function match(i){if(i===U.length)return true;
    for(let j=0;j<b.a.length;j++){if(used.has(j)||b.d[j]!==U[i][1])continue;
      const x=b.a[j];if(P.some((y,k)=>edge(U[k][0],U[i][0])!==edge(y,x)))continue;
      P.push(x);used.add(j);if(match(i+1))return true;used.delete(j);P.pop();
    }return false;
  }
  return match(0);
 }
 function inspect(a){
  const h=Array(a.length+1).fill(0),d=a.map(x=>a.filter(y=>edge(x,y)).length);let c4=0;
  for(let x=0;x<p;x++)h[a.filter(y=>edge(x,y)).length]++;
  for(const x of a)for(const y of a)for(const z of a)for(const w of a)
   if(edge(x,y)&&edge(y,z)&&edge(z,w)&&edge(w,x))c4++;
  return {a,h,d,c4:c4/4};
 }
 for(let w=0;w<1<<(m+1);w++){
  if(skipCenter&&(w&1))continue;
  const a=[];
  for(let j=0;j<=m;j++)if((w>>j)&1){a.push(j);if(j)a.push(p-j);}
  const o=inspect(a),k=o.h.join(",");
  if(!groups.has(k))groups.set(k,[]);
  const b=groups.get(k);if(!b.some(x=>iso(x,o)))b.push(o);
 }
 return [...groups.values()].filter(x=>x.length>1);
}
if(census(3,false).length||census(7,false).length)throw Error("smaller prime");
const c=census(11,false);
if(c.length!==2||c.some(x=>x.length!==2)||census(11,true).length!==1)throw Error("histogram classes");
const Q=new Set([1,3,4,5,9]),edge=(a,b)=>Q.has((b-a+11)%11);
function pathsFrom(a,U){
 if(!U.length)return 1;
 return U.reduce((s,b)=>s+(edge(a,b)?pathsFrom(b,U.filter(x=>x!==b)):0),0);
}
const P=a=>a.reduce((s,x)=>s+pathsFrom(x,a.filter(y=>y!==x)),0);
if(c.map(t=>t.map(x=>[x.c4,P(x.a)]).flat().join()).join(";")!=="4,11,3,15;6,29,7,29")
 throw Error("cycle and path counts");
```

The directed 4-cycle counter uses closed walks of length four divided by four. A closed 4-walk in a tournament with a repeated vertex would require a loop or a directed 2-cycle, so it cannot introduce a spurious count. The isomorphism check maps only equal-degree vertices and checks every previously mapped arc; it does not treat mere equality of scores as isomorphism.
