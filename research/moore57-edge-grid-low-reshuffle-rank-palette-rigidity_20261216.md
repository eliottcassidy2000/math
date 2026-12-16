# Ranks 55 and 56 force rigid palettes on a Moore edge grid

**PROVED, conditional shape exclusion.** Root at an edge and use the [reversible 56×56 satellite grid](https://github.com/eliottcassidy2000/math/blob/965b89aa4c6c0a3ce97db39319bbb6ffe21c517f/05-knowledge/results/moore_fixed_order_spectra_20261124/EDGE-ROOTED-GRID-AND-NATIVE-WINDOW.md). Reshape its adjacency so a row is indexed by an ordered pair of distinct grid rows and a column by an ordered pair of distinct grid columns:
```
D[(i,j),(a,b)] = 1 iff (i,a) and (j,b) are adjacent.
```
Let q be the grid size (56 here). Over any field, rank(D)≥q−1, and equality forces one common palette of q−1 permutations on the column addresses. Over fields of characteristic different from two, **rank(D)=q forces exactly one two-color replacement of that palette**, shared by all grid rows that deviate from it. As a bipartite support graph D then consists of q−3 copies of K_(q,q) and one nonuniform blow-up of an 8-cycle. This is a restriction on low-rank completion models, not on the rank of an unrestricted degree-57 graph.

## Rank 55: all stars are the same

For fixed grid row i, the q−1 matchings to other rows are disjoint permutations covering all ordered off-diagonal column pairs: at each cell there is exactly one neighbor in each other column. Call their supports P_1,…,P_(q−1), a partition of the column addresses of D. Their vectors are independent over any field. A permutation in their span must be constant (0 or 1) on each support. Since every support already has q entries, a permutation in their span is one of the palette members. At rank q−1 the support graph is consequently q−1 complete bipartite blocks. This is not a claim that these permutations form a group.

## Rank 56: one common two-color exchange

Let S be the palette span above, and choose a matching V outside it. V is nonconstant on at least one support P_i. On every mixed support, V takes both values 0 and 1. Any other matching W outside S has form W=λV+Σ c_i P_i. On a mixed support, to remain Boolean, λ must be +1 or −1. These are different in the stated characteristic, and the *same* λ applies to every support. On a nonmixed support W is constant; it must be zero there, because taking a value of one on any whole support would already make it a palette member. Thus λ=1 gives only V, and λ=−1 gives exactly the complement of V on the union of the mixed supports.

The destination star containing V must contain a second off-palette matching: it must cover the missing positions in each mixed support, and cannot contain any whole mixed support because it overlaps V. That second matching is therefore the complement described above. Since both contain exactly q positions, the mixed union consists of exactly two palette supports. Both V and its complement must occur together in any star that uses either. All other colors persist. This is a global statement about the same two supports, not a per-interface diversity bound.

Let R be the number of stars keeping the original palette (strictly between 0 and q), and let a be the number of positions of V in the first mixed support (strictly between 0 and q). Each unchanged color contributes an isolated K_(q,q). On the remainder the four row types are the two originals and the two substitutions, with multiplicities R,R,q−R,q−R. The four column types are their four nonempty intersections (one original and one substitute each), with multiplicities a,q−a,q−a,a in matching order. Their incidence is exactly an 8-cycle, with no zero-size vertex classes. If reversal of ordered pairs exchanges the two palettes, the two exceptional colors give a 2-regular bipartite graph between their row types, forcing R=q/2. If it preserves them, they give a separate simple 2-factor on each type. This provides a further exact distinction without asserting that reversal must exchange the palettes.

This uses the [row/column route identity and matching chart](https://github.com/eliottcassidy2000/math/blob/965b89aa4c6c0a3ce97db39319bbb6ffe21c517f/05-knowledge/results/moore_fixed_order_spectra_20261124/EDGE-ROOTED-GRID-AND-NATIVE-WINDOW.md), and extends the [rooted palette constraints](https://github.com/eliottcassidy2000/math/blob/965b89aa4c6c0a3ce97db39319bbb6ffe21c517f/05-knowledge/results/square_sum_7_8_moore_palette_bounds_20261130/README.md) by coupling *all* stars through a rank hypothesis. In the actual Hoffman–Singleton controls, q=6 but rank is 10 for all 175 edges, over Q and each of the tested fields 2,3,5,7,101. This is rank of the rearranged matrix, not rank or spectrum of its adjacency. The control shows why the low-rank condition cannot be inferred merely from being a Moore graph.

## Hoffman–Singleton control (exact JavaScript)

```js
const n=50,G=Array.from({length:n},()=>new Uint8Array(n));const edge=(i,j)=>G[i][j]=G[j][i]=1;
for(let i=0;i<5;i++)for(let j=0;j<5;j++){edge(5*i+j,5*i+(j+1)%5);edge(25+5*i+j,25+5*i+(j+2)%5);for(let k=0;k<5;k++)edge(5*i+j,25+5*k+(j+i*k)%5);}
function fr(A,p){const md=x=>(x%p+p)%p;let d=0;for(let j=0;j<A[0].length&&d<A.length;j++){let i=d;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;[A[d],A[i]]=[A[i],A[d]];let inv=1;while(inv*A[d][j]%p!==1)inv++;for(let i=d+1;i<A.length;i++){const t=A[i][j]*inv%p;for(let k=j;k<A[i].length;k++)A[i][k]=md(A[i][k]-t*A[d][k]);}d++;}return d;}
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function qr(A){let d=0;for(let j=0;j<A[0].length&&d<A.length;j++){let i=d;while(i<A.length&&!A[i][j])i++;if(i===A.length)continue;[A[d],A[i]]=[A[i],A[d]];for(let i=d+1;i<A.length;i++)if(A[i][j]){let x=A[d][j],y=A[i][j];for(let k=j;k<A[i].length;k++)A[i][k]=x*A[i][k]-y*A[d][k];const g=A[i].reduce(gcd,0n);if(g)for(let k=j;k<A[i].length;k++)A[i][k]/=g;}d++;}return d;}
let E=0;
for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)if(G[u][v]){const ids=Array.from({length:n},(_,i)=>i),A=ids.filter(i=>i!==v&&G[u][i]),B=ids.filter(i=>i!==u&&G[v][i]),cells=A.map(a=>B.map(b=>ids.find(i=>G[a][i]&&G[b][i]))),M=[];
for(let i=0;i<6;i++)for(let j=0;j<6;j++) if(i!==j)M.push(cells[i].flatMap(x=>cells[j].map(y=>G[x][y])));
if(qr(M.map(r=>r.map(BigInt)))!==10||[2,3,5,7,101].some(p=>fr(M.map(r=>r.slice()),p)!==10))throw Error([u,v]);
E++;}
if(E!==175)throw Error(E);
```
