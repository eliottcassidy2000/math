
# Every finite rooted-quartet bank amplifies to arbitrary sizes

This is the transitive-order promise in the [121-label bank](https://github.com/eliottcassidy2000/math/commit/4154ee88cd03adbfda9ed9115a6dd98769806aeb), with one common root apart from the n order labels. Each probe gives the product of two comparison signs with a shared order label (up to a fixed known sign normalization). The goal is to recover the order up to global reversal. Write f(n) for the minimum number of fixed probes. In particular f(121)≤5896; exactness of 5896 is claimed only within the specified affine architecture in that construction.

**Theorem.** For any fixed k≥2 and every n≥2,

    f(n)+1 ≤ [(f(k)+1)/C(k,2)] C(n,2) + O_k(n log(2n)).
    lim_(n→∞) (f(n)+1)/C(n,2) = inf_(k≥2) (f(k)+1)/C(k,2).

Thus the 5896 chart yields upper density **5897/7260 ≈ 0.812259** for *arbitrary* label counts, not only finite-field powers. The component lower bound (no proper component of at most four comparisons) gives limiting density at least 4/5. The argument below is elementary and does not require a prime nearby, or the existence of exact block designs at the desired n.

## Modular transversal decomposition

At a recursion node with n' labels, choose m≤floor(n'/k) coprime to all 1,…,k−1, as large as possible. If n'≥k, m≥1 exists, and it differs from floor(n'/k) by a constant depending only on k: one can take the largest positive m≡1 mod (k−1)!. Split off the remaining O_k(1) labels, assigning all pairs incident to them to singleton pieces. Partition the other km labels into k groups with points (i,u), u in Z/mZ.

For every (x,y) in (Z/mZ)^2, place one k-label chart with vertices (i,x+iy) for i=0,…,k−1. Every cross-group pair (i,u),(j,v) is in exactly one chart: y=(v−u)/(j−i), x=u−iy. The inverse exists even when m is composite. When m=1 there is simply the one chart. Recurse within each group. At fewer than k labels give every pair a singleton piece.

There is no overlap of pair pieces: each pair is assigned at the first node where its labels separate, or where at least one label is split off. Each depth has at most n active labels, so it contributes O_k(n) singleton pairs, and the depth is O(log n). If C is the number of charts and S the number of singletons, then C C(k,2)+S=C(n,2), with S=O_k(n log(2n)).

## Glue exactly one orientation bit per piece

If two global orders collide, all comparison flips in any chart agree, by its local promise, and singleton pieces each have one bit. Contract the pieces in the line graph of K_n, whose adjacent vertices are comparisons sharing a label. The quotient is connected because the line graph is connected; a piece need not be connected in the chosen probe graph. Select one additional allowed probe per edge of a spanning tree of the quotient. Each compares two incident comparison signs in different pieces and equates their flips. No more than C+S−1 extra probes are needed, so f(n)+1≤C(f(k)+1)+S.

Let α be the infimum displayed above. The normalized cost is always at least α by definition, and its limsup is at most each fixed local ratio; hence it converges to α. Fixing one local k propagates its upper density to all sufficiently large n. This does not prove the 121-label chart minimizes the local ratio.

For the asymptotic lower endpoint, any proper connected component of the physical probe graph defines a set of comparisons that can be flipped without changing the probes. If the graph formed by those comparison edges is a permutation graph, two actual linear orders realize exactly that change. Graphs with at most four edges are permutation graphs: componentwise it suffices to check the connected trees with at most five vertices (paths, stars, and the subdivided three-star), the triangle and four-cycle, and the triangle with a leaf. This gives the existing 4/5 comparison-component lower bound before choosing any chart. The improved even-order lower bound uses odd degrees of the full pair graph and doesn't change the 4/5 limiting floor.

## Replay

This checks 682,560 pair covers under recursive partitions with arbitrary sizes, and 71,258 explicit modular inversions including the 121-group chart construction. The local 121-label decoder itself is the separate linked certificate.

```js

const gcd=(a,b)=>b?gcd(b,a%b):a;
let tests=0;
function inversePairTest(k,m,full){
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++){
  if(gcd(j-i,m)!==1)throw Error("nonunit");
  const inv=Array.from({length:m},(_,s)=>s).find(s=>((j-i)*s)%m===1%m);
  const z=full?[...Array(m).keys()]:[0,1,m-1];
  for(const u of z)for(const v of z){
   const y=((v-u)*inv%m+m)%m,x=((u-i*y)%m+m)%m;
   if((x+i*y)%m!==u||(x+j*y)%m!==v)throw Error("wrong chart");
   tests++;
  }
 }
}
for(const [k,m] of [[3,5],[4,5],[5,7],[6,11],[8,11],[121,127]])inversePairTest(k,m,k<121);

function partition(n,k){
 const map=new Uint8Array(n*n);
 let pieces=0,singletons=0;
 function e(u,v){const a=Math.min(u,v)*n+Math.max(u,v);if(++map[a]!==1)throw Error("double");}
 function rec(s,t){
  let m=Math.floor((t-s)/k);
  while(m>1&&Array.from({length:k-1},(_,i)=>i+1).some(i=>gcd(i,m)>1))m--;
  if(!m){for(let u=s;u<t;u++)for(let v=u+1;v<t;v++){e(u,v);singletons++;}return;}
  const end=s+k*m;
  for(let u=s;u<t;u++)for(let v=Math.max(u+1,end);v<t;v++){e(u,v);singletons++;}
  for(let x=0;x<m;x++)for(let y=0;y<m;y++){
   const chart=Array.from({length:k},(_,i)=>s+i*m+(x+i*y)%m);
   for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)e(chart[i],chart[j]);
   pieces++;
  }
  for(let i=0;i<k;i++)rec(s+i*m,s+(i+1)*m);
 }
 rec(0,n);
 let seen=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)seen+=map[i*n+j];
 if(seen!==n*(n-1)/2||seen!==pieces*k*(k-1)/2+singletons)throw Error("missing");
 return seen;
}
let checks=0;for(let n=2;n<=80;n++)for(let k=2;k<=9;k++)checks+=partition(n,k);
console.log({tests,checks});

```
