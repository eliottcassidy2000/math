# Smallest connected hidden-port obstruction for three disjoint deleted matchings

If diameter four is allowed, the [diameter-three hidden-port pair at 7+7](https://github.com/eliottcassidy2000/math/commit/f98178250018f806c1c6c10d370d4fc6c16f2e2a) can be reduced to **6+6**, which is minimal among connected crossing blocks with three edge-disjoint deleted perfect matchings. The diameter-three minimality question is left separate.

Take as the positive crossing graph the hexagonal prism C6 square K2 with its bipartition enumerated below, or equivalently with neighbor rows
     
    015,012,123,234,345,045.

Here row i contains its right-neighbor labels, not the deleted edges. The prism product is isometric in l1: the six-cycle has cube words 000,100,110,111,011,001 in cyclic order, and append one additional bit for the prism layer. Thus every possible port set works.

Mark left a0,a1 and right b0. In the second crossing graph switch only unmarked endpoints: remove crossing edges a2 b1 and a4 b5 and add a2 b5 and a4 b1. The new rows are

    015,012,235,234,134,045.

The three port neighborhoods are unchanged, every site still has crossing degree three, and both graphs are connected. Accordingly their missing graphs are cubic bipartite and are unions of three edge-disjoint perfect matchings by repeated Hall.

## Negative certificate

Apply the [root-monotone cut criterion](https://github.com/eliottcassidy2000/math/commit/24da3e058b5a23e885abb9961e0643516b272ffd) to the switched graph. Order vertices a0,…,a5,b0,…,b5, fix b5 to bit zero to avoid complementary duplicates, and enumerate all 2047 nonconstant cuts. The only cuts monotone for all three ports are

    {a0,a1,b0,b1} and {a3,a4,b3,b4}.

Neither cut separates a0 and b0, an actual crossing edge incident to two ports. Hence no nonnegative combination of admissible cuts can give unit length to that edge. This refutes the exact-port metric, without any numerical optimization.

The enumeration is small and completely integral:

```javascript
const rows = ["015","012","235","234","134","045"];
const E = rows.flatMap((s,i)=>Array.from(s,x=>[i,6+Number(x)]));
const adj = Array.from({length:12},()=>[]);
for(const [u,v] of E){adj[u].push(v); adj[v].push(u);}
const ps=[0,1,6];
const ds=ps.map(p=>{
  const d=Array(12).fill(-1), q=[p]; d[p]=0;
  for(let i=0;i<q.length;i++) for(const v of adj[q[i]]) if(d[v]<0){
    d[v]=d[q[i]]+1; q.push(v);
  }
  if(q.length!==12) throw Error("disconnected");
  return d;
});
const out=[];
for(let s=1;s<2048;s++){
  const b=v=>s>>v&1;
  const admissible=ps.every((p,i)=>E.every(([u,v])=>{
    if(ds[i][u]>ds[i][v]) [u,v]=[v,u];
    return b(u)===b(p)||b(v)!==b(p);
  }));
  if(admissible)out.push(s);
}
if(String(out)!=="195,1560" || out.some(s=>((s>>0)^(s>>6))&1))
  throw Error(String(out));
```

**Minimality in the connected class.** For n≤4, deleting three edge-disjoint perfect matchings from K_(n,n) either is impossible or leaves crossing maximum degree at most one, so there is no connected instance of the required size. For n=5 the crossing graph is 2-regular; connectedness forces C10, which is an isometric even cycle in l1 (take the five opposite-edge cuts). Thus below n=6 every available connected crossing graph is exact for all ports. The 6+6 example therefore attains the smallest order in this formulation. The switched graph has diameter four, so this proof does not replace the separate 7+7 diameter-three construction.

Archive links: [threshold-sweep port LP](https://github.com/eliottcassidy2000/math/commit/06e2ecc0ad4debccf7cebd76a0aa93684d3cdc12), [three-port completion](https://github.com/eliottcassidy2000/each-problem/commit/1d80b14b67cbcaba952fd8c3fbe01fc1381598b3), and [two-ended stress supplement](https://github.com/eliottcassidy2000/math/commit/40e11b1d140c3683ac8cd1a5b0c2c67ccaf9fc48). The local certificate concerns preservation of physical graph distances, not the general weighted Erdős bound.
