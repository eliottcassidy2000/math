# Finding a cheapest triangle carrier is easier than counting all of them

The optimization boundary is [four flags tractable by shared-star compression](https://github.com/eliottcassidy2000/math/commit/64344edbfa6ed4e652868875163a999f8ef02b6b) (independent [Kaczynski](https://github.com/eliottcassidy2000/math/commit/18c0ac5e1d1cfea8b559de7825c60693869113e8) and [Shannon](https://github.com/eliottcassidy2000/math/commit/53726d1a9d8f12382e7c1a502e020d51f8d9bee7) proofs), versus [five flags APX-complete](https://github.com/eliottcassidy2000/math/commit/74c6b418d9a66cecf8c1a7551852828e4e2d7e82). Exact counting of minimum carriers makes the jump **one flag earlier**. For unweighted edges, with proper blocks of size at most three, counting minimum carriers is polynomial at three flags and #P-complete at four flags (under polynomial-time counting reductions). At four flags hardness holds with no heavy optional side and with their omission graph bipartite.

## Turn a cubic bipartite graph into four flags of triangles

Use the [Dagum–Luby #P-complete problem](https://www.sciencedirect.com/science/article/pii/0304397592902347) of counting perfect matchings of 3-regular bipartite graphs. For each vertex build a separate physical triangle, all of flag 0. Assign its three incident graph edges to its three sides cyclically: if the triangle vertices are \(x_0,x_1,x_2\), side i is \((x_i,x_{i+1})\) with indices mod 3. Its second endpoint is marked as the retained endpoint. For each graph edge, connect the assigned sides by a strip of eight triangles, using the successive triples of physical vertices \(s_0,\ldots,s_9\). The left side is \((s_0,s_1)\) with retained endpoint \(s_1\), the right is \((s_8,s_9)\) with retained endpoint \(s_8\), and the intervening six physical vertices are private. Consecutive strip triangles share one side, and no other pair inside the strip shares a side.

At each central triangle the first strip triangles on its sides 0,1,2 have flags 1,2,3 respectively. At an old physical vertex there are two such first triangles and exactly one second triangle (the one retaining that vertex). Give that second triangle the remaining flag among 1,2,3. This fixes two distinct colors at each end of each strip. Fill the eight strip flags from 0,1,2,3 so that no equal pair of colors is at distance one or two. This is always feasible for the prescribed four end colors. In the order \(12,13,21,23,31,32\) for the first and last pairs, the completion counts are:
\[
\begin{pmatrix}
8&6&4&2&7&6\\
6&8&7&6&4&2\\
4&2&8&6&6&7\\
7&6&6&8&2&4\\
2&4&6&7&8&6\\
6&7&2&4&6&8
\end{pmatrix}.
\]
This table is computed by six steps of the 12-state transition \((a,b)\to(b,c)\) for \(c\notin\{a,b\}\). It can also be checked by enumerating the four interior positions for each endpoint pair. Equal flags now have completely disjoint physical triangles: along a strip this is the distance-two restriction, and at each old vertex the four incidences have the distinct specified flags.

Every central triangle has three shared sides. Every strip triangle has one private side, its two-step chord; force that side by the lower pair of its flag. All other sides are shared exactly twice, and are optional. Choosing omissions is therefore choosing a matching in the dual graph of triangles. That dual is the original cubic graph with every edge replaced by a length-nine path (eight new vertices), with no spurious adjacencies. It remains bipartite. Each perfect matching of the original graph extends uniquely over these paths: zero or two endpoint edges can be used, according to whether the original edge is unused or used. Conversely perfection forces one of these two states by parity. Since the original regular bipartite graph has a perfect matching, optimum omissions are exactly the perfect matchings of the dual. Given the bond forced sides and global connectivity cost, this is a count-preserving reduction.

For multiple connected components one may add a fixed connecting chain of allowed external edges, with the other external edges forbidden. If a complete host is required instead, the additional optimum choices are exactly the spanning trees of the contracted multigraph (parallel edges correspond to distinct physical original edges). Their number is positive and polynomial-time computable by the matrix–tree theorem, so divide that known factor from the carrier count. The flags use just four primes and exponents 0,1,2. Membership in #P follows from polynomial-time computation of the optimum and direct verification of any carrier.

## Why three flags allow counting as well as optimization

In the [three-flag algorithm](https://github.com/eliottcassidy2000/math/commit/8d2d0f1a503750c3c327c41c3f312c56ca5ef007) a side shared by three triangles gives a genuinely isolated star; count its optimum ties locally. In what remains, a triangle chooses a flag containing it. Within either of the other two flags it can share a side with at most one different triangle, since distinct triangles of one flag are disjoint and two sides of the same triangle meet. Thus the graph whose edges are shared optional sides has degree at most two. Its components are paths or cycles. Private optional sides only introduce a constant number of one-vertex choices per triangle, and a path/cycle DP can keep both the best saving and the number of ways to obtain it. The optimum external connection is a spanning tree of the contracted host, so multiply by its matrix–tree count. This proves the polynomial counting side (also for strictly positive weights using the usual weight-tier version of the tree count). Arbitrary zero-weight external additions are not covered by that last weighted extension.

## Replay

The strip-color completions and every physical shared side are checked on ten cubic bipartite graphs. The replay computes the perfect matching counts directly both before and after the construction, covering 1,300 actual triangles; the counts include 6 for K_(3,3) and 9 for the four-by-four derangement graph.

~~~js
const options=[1,2,3].flatMap(a=>[1,2,3].filter(b=>b!==a).map(b=>[a,b]));
const fill=(a,b)=>{function f(s){if(s.length===8)return s[6]===b[0]&&s[7]===b[1]?s:null;for(let c=0;c<=3;c++)if(!s.slice(-2).includes(c)){const v=f([...s,c]);if(v)return v;}return null;}return f(a);};
for(let a of options)for(let b of options)if(!fill(a,b))throw Error('boundary colors');
const key=(a,b)=>[a,b].sort((x,y)=>x-y).join(',');
function physical(n,E){
 let T=Array.from({length:n},(_,i)=>({c:0,v:[3*i,3*i+1,3*i+2]})),idx=Array(n).fill(0),V=3*n,expected=new Set,forced=new Set;
 for(let [u,v] of E){
  const i=idx[u]++,j=idx[v]++,s=[3*u+i,3*u+(i+1)%3,...Array.from({length:6},()=>V++),3*v+(j+1)%3,3*v+j];
  const q=fill([i+1,(i+2)%3+1],[(j+2)%3+1,j+1]),a=T.length;
  for(let x=0;x<8;x++){T.push({c:q[x],v:s.slice(x,x+3)});forced.add(key(s[x],s[x+2]));}
  expected.add(key(u,a));for(let x=0;x<7;x++)expected.add(key(a+x,a+x+1));expected.add(key(a+7,v));
 }
 const seen=new Set,actual=new Map;
 for(let [i,{c,v}] of T.entries()){for(let a of v){const k=c+','+a;if(seen.has(k))throw Error('flag overlap');seen.add(k);}
  for(let l=0;l<3;l++){let x=key(v[l],v[(l+1)%3]);if(!actual.has(x))actual.set(x,[]);actual.get(x).push(i);}
 }
 const shares=new Set;
 for(let [p,a] of actual)if(a.length===2){if(forced.has(p))throw Error('forced overlap');shares.add(key(...a));}
 else if(a.length!==1||!forced.has(p))throw Error('private side');
 if(shares.size!==expected.size||[...shares].some(x=>!expected.has(x)))throw Error('dual graph');
 return [T.length,[...shares].map(x=>x.split(',').map(Number))];
}
function countPM(n,E){
 let A=Array(n).fill(0n);for(let [u,v] of E){A[u]|=1n<<BigInt(v);A[v]|=1n<<BigInt(u);}
 const memo=new Map([[0n,1n]]);
 function f(mask){if(memo.has(mask))return memo.get(mask);let best=-1,P=0n;
  for(let j=0;j<n;j++)if(mask>>BigInt(j)&1n){let c=A[j]&mask;if(!c){memo.set(mask,0n);return 0n;}
    if(best<0){best=j;P=c;}if(!(c&(c-1n))){best=j;P=c;break;}
  }
  let M=mask^(1n<<BigInt(best)),z=0n;while(P){const b=P&-P;z+=f(M^b);P^=b;}
  memo.set(mask,z);return z;
 }
 return f((1n<<BigInt(n))-1n);
}
let cases=0,triangles=0,values=[];
for(let n=3;n<=6;n++)for(let d=2;d<n;d++){
 const E=Array.from({length:n},(_,i)=>[0,1,d].map(x=>[i,n+(i+x)%n])).flat();
 let [N,F]=physical(2*n,E),a=countPM(2*n,E),b=countPM(N,F);if(a!==b)throw Error('perfect count');
 cases++;triangles+=N;values.push(String(a));
}
console.log({cases,triangles,values,colors:36});
~~~
