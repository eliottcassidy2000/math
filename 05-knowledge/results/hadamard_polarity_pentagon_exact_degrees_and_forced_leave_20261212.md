# The polarity pentagon hypergraph: exact degrees and an isotropic forced leave

This sharpens the [polarity anchor construction](https://github.com/eliottcassidy2000/math/commit/2be280d763a67ffe6570aaedb49437ec5f461f16). Its matching hypergraph is not merely almost regular. It has exactly two degrees, and a local conservation law says precisely which comparisons would have to be left out if a packing reaches the smallest possible leave.

Use the q^2+q+1 points of PG(2,q), q odd, with polarity from the symmetric bilinear form
```
B(x,y)=x_0 y_2 + x_2 y_0 - 2 x_1 y_1.
```
Two distinct projective points are anchored when orthogonal. The absolute points are the conic C: x_0 x_2=x_1^2, of size q+1. An absolute point has anchor degree q, all others q+1, giving q(q+1)^2/2 anchors. The guardable pentagon hypergraph has nonanchor pairs as vertices, and its edges are step-two pentagons of induced step-one anchor pentagons.

## Exact local census and linearity

Fix a nonanchor pair {x,y}. The unique possible middle point of the short anchor route is u=x^perp intersect y^perp. It is distinct from x,y. Write the cyclic guard as (x,u,y,z,w). Choose w on x^perp; it cannot be y, and z=w^perp intersect y^perp is uniquely defined. As w varies, the map w -> z is a bijection of projective lines: the inverse arises by intersecting x^perp with z^perp, and z cannot be x.

The only exclusions are **w=u or z=u**. Indeed, x-z or y-w is anchored only when z=u or w=u respectively. The two other unwanted diagonals u-z and u-w are anchored exactly when w=u and z=u respectively, by uniqueness of the corresponding polar intersections. A repeated label also falls into these exclusions: w=x forces z=u, z=y forces w=u, and w=z forces both polar incidences and hence w=u. These exclusions specify the same choice exactly when B(u,u)=0. The degree at {x,y} is therefore
```
q-1 + [u in C].
```
A second nonanchor pair can only be xz, yw, uz or uw. In the last two roles its other point is on y^perp or x^perp respectively, so it can occupy at most one of those roles unless that point is u itself, which is impossible. Thus the hypergraph is linear (codegree at most one).

Every absolute point u has q distinct neighbors on its tangent, and no two of these are anchored: the form on u^perp has radical the line u and rank one, so its pairing is nonzero on any two projective points other than u. Therefore exactly (q+1) binom(q,2) comparisons have degree q. There are q^3(q+1)/2 nonanchor comparisons in all. Summing degrees and dividing by five gives **exactly q(q^4-1)/10 guardable pentagons**. The multiplicity count has no dihedral ambiguity since the nonanchor sides recover the guard cycle.

## A stronger obstruction than parity

For a set S of nonanchor comparisons define deg_S(v) as its ordinary degree at v, and ctr_S(v) as the number of comparisons whose unique common anchor neighbor is v. Every packed pentagon makes the same point v spend **two comparison incidences and one centered comparison**. Consequently, for the leave U of any edge-disjoint guardable packing, the exact vector identity is
```
deg_U(v)-2 ctr_U(v) = deg_all(v)-2 ctr_all(v).
```
For an absolute point v the right side is q^2-2 binom(q,2)=q. For a nonabsolute v let h be the number (zero or two) of absolute points on v^perp. The involution on the q+1 points of its nondegenerate polar line, taking each point to its orthogonal mate within that line, has h fixed points. Thus (q+1-h)/2 pairs on that line are anchored and ctr_all(v)=(q^2-1+h)/2. Since deg_all(v)=q^2-1, the right side is -h.

It follows that every absolute point has at least **q** unmatched comparisons, not just the one required by parity. Hence every leave has at least binom(q+1,2) comparisons. Equality forces every unmatched comparison to join two absolute points, so the leave must be exactly K_C, the entire clique on the absolute points. This candidate satisfies *all* the local balance identities: each absolute point has degree q and does not center any pair of other absolute points; each nonabsolute point with secant polar line centers exactly one absolute pair; a point with external polar line centers none. The comparison count outside this candidate leave is q(q-1)(q+1)^2/2, so divisibility by five further restricts equality to q=0,+1,-1 mod 5. Existence of a packing with exactly this leave is not asserted.

The identity is useful beyond this geometry: once centers are unique, any purported almost-perfect packing has a testable integral residual at each label. The conic is exactly where a degree obstruction that would look innocuous after averaging becomes visible.

## Independent literal census

This replay builds the point-pair relation and checks the degree and total-pentagon formula at seven odd primes through 19. Through 13 it also checks codegree at most one for every pair occurring together.

```js
function sample(q,replayCodeg){
 const P=[];for(let a=0;a<q;a++)for(let b=0;b<q;b++)P.push([1,a,b]);
 for(let a=0;a<q;a++)P.push([0,1,a]);P.push([0,0,1]);
 const n=P.length, dot=(x,y)=>(x[0]*y[2]+x[2]*y[0]-2*x[1]*y[1])%q===0;
 const A=P.map(x=>P.map(y=>dot(x,y))), adj=A.map(r=>r.flatMap((v,i)=>v?[i]:[]));
 const ids=(x,y)=>Math.min(x,y)*n+Math.max(x,y);
 const h=new Map(),co=new Set();let high=0, low=0, edges=0, e=0;
 for(let x=0;x<n;x++)for(let y=x+1;y<n;y++){
   if(A[x][y]){e++;continue;}
   const U=adj[x].filter(i=>A[y][i]);if(U.length!==1)throw Error('common');
   const [u]=U;let count=0;
   for(const w of adj[x]){
    const Z=adj[w].filter(i=>A[y][i]);if(Z.length!==1)throw Error('partner');
    const [z]=Z, G=[x,u,y,z,w];
    if(new Set(G).size!==5 || G.some((v,i)=>A[v][G[(i+2)%5]]))continue;
    count++;
    const S=G.map((v,i)=>ids(v,G[(i+2)%5])).sort((a,b)=>a-b);
    if(S[0]!==ids(x,y))continue;
    edges++;
    if(replayCodeg){
      const key=S.join();if(h.has(key))throw Error('repeated edge');h.set(key,1);
      for(let i=0;i<5;i++)for(let j=0;j<i;j++){
        const key=S[i]*n*n+S[j];if(co.has(key))throw Error('codegree > 1');co.add(key);
      }
    }
   }
   if(count!==q-1+Number(A[u][u]))throw Error('degree');
   if(A[u][u])high++;else low++;
 }
 if(e!==q*(q+1)**2/2||high!==(q+1)*q*(q-1)/2||high+low!==q**3*(q+1)/2||
 edges!==q*(q**4-1)/10)throw Error('census');
 return {q,n,anchors:e,low,high,edges};
}
console.log([3,5,7,11,13,17,19].map(q=>sample(q,q<=13)));
```
