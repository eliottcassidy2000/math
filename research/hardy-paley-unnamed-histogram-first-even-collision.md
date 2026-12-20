# The first even-support Paley histogram collision is also at 11

[Riemann's five-vertex example](https://github.com/eliottcassidy2000/math/blob/9d9209dc21b9daa240c6275e2f21be355d3689d8/research/riemann-paley-unnamed-histogram-five-vertex-collision.md) answers the question of whether an unnamed shift histogram determines the centered induced tournament. The first even-size collision is also at p=11, and it is obtained by complementing that pair.

Orient x→y if y−x is a nonzero square. For a centered subset A=−A, let H_A(j) count shifts h giving exactly j nonsquares in A+h. There are (p−1)/2 nonsquares, so H_(Aᶜ)(j)=H_A((p−1)/2−j), with absent bins zero. This transfers histogram equality to the complementary supports, but not automatically non-isomorphism; the latter requires its own check.

At p=11 take
```
C=±{3,4,5}={3,4,5,6,7,8},
D=±{2,4,5}={2,4,5,6,7,9}.
```
Both have histogram (0,1,3,5,2,0,0) and degree profile (1,2,2,3,3,4). In each tournament start from the unique outdegree-1 vertex, follow its only outgoing arc, then the arc to a degree-3 vertex. These named choices give 8→6→4 in C and 7→5→6 in D. The final vertex points to the unique degree-4 vertex in D (6→4), but not in C (3→4). Thus the induced tournaments are nonisomorphic without using their labels in the test.

## Exact small census

All centered supports at p=3 and 7 give 4 and 8 histogram keys respectively; none mixes isomorphism types. At p=11 the 64 centered supports give 14 keys. Exactly two keys mix types, on supports of sizes five and six. Each such key occurs for ten supports and mixes exactly two isomorphism classes. In particular the complementary collision is the only even-size ambiguous histogram at that prime. Here centered means invariant under x↦−x, not that the support is specifically the two-nonsquare ramp set.

The replay canonically orders the degree groups. This is complete for tournament isomorphism because an isomorphism must preserve each degree, and all permutations within each group are tested.

```js

function census(p,even){
 const Q=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p)),m=x=>(x%p+p)%p,S=p>>1;
 const Hs=new Map();let support=0;
 for(let b=0;b<1<<(S+1);b++){
  const A=[];if(b>>S&1)A.push(0);for(let x=1;x<=S;x++)if(b>>(x-1)&1)A.push(x,p-x);
  if(even&&A.length%2)continue;support++;
  const H=Array(A.length+1).fill(0);for(let h=0;h<p;h++)H[A.filter(x=>m(x+h)&&!Q.has(m(x+h))).length]++;
  const key=H.join();if(!Hs.has(key))Hs.set(key,[]); Hs.get(key).push(A);
 }
 const out=[];
 const canonical=A=>{
  const edge=(x,y)=>Number(Q.has(m(y-x))), d=x=>A.reduce((s,y)=>s+edge(x,y),0);
  const groups=new Map();for(let x of A){const z=d(x);if(!groups.has(z))groups.set(z,[]);groups.get(z).push(x)}
  const g=[...groups.keys()].sort((a,b)=>a-b).map(z=>groups.get(z));let best=null;
  const rec=(i,rem,P)=>{if(i===g.length){let b="";for(let j=0;j<P.length;j++)for(let k=j+1;k<P.length;k++)b+=edge(P[j],P[k]);if(best===null||b<best)best=b;return}
    if(!rem.length){rec(i+1,g[i+1]||[],P);return}
    for(let v of rem)rec(i,rem.filter(w=>w!==v),[...P,v]);};
  rec(0,g[0]||[],[]);return best;
 };
 for(const [H,L] of Hs)if(L.length>1){const C=new Set(L.map(canonical));if(C.size>1)out.push([H,C.size,L.length]);}
 return [support,Hs.size,out];
}

const ans=[[3,false],[7,false],[11,false],[11,true]].map(([p,e])=>census(p,e));
if(JSON.stringify(ans)!==JSON.stringify([
 [4,4,[]],[16,8,[]],
 [64,14,[["0,1,3,5,2,0,0",2,10],["0,2,5,3,1,0",2,10]]],
 [32,7,[["0,1,3,5,2,0,0",2,10]]]]))throw Error(JSON.stringify(ans));
```

This is an exact finite loss of information from the named Paley shift data, not an elliptic-rank or prime-start claim.
