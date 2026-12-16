# Two depleted fibers: exact 617, 594, and 576 caps in the order-62 Schläfli page lift

Extend [the corrected one-depletion census](https://github.com/eliottcassidy2000/math/blob/296c41e159c6ba1c87a3d6e136d1a719a9b32de9/research/erdos600-order62-large-fibers-one-depletion-exact-623-596.md) for Erdős #600. Work on the same 27-line independent-fiber host, total order 62, at least one fiber of size ≥6, and **exactly two fibers of size below two**. The sharp maxima are:

| Depleted sizes | Edges | In one triangle | In two triangles |
|---|---:|---:|---:|
| 1,1 | **617** | 142 | 475 |
| 1,0 | **594** | 108 | 486 |
| 0,0 | **576** | 84 | 492 |

Each maximum uses size six at line 0. All rows use the **corrected (2,3,3) score 18**, not 17; see the [628 no-depletion correction](https://github.com/eliottcassidy2000/math/blob/7d767bc6a596af49255a06a028afd9a1304618c5/research/littlewood-erdos600-order62-no-depletion-cap-corrected-628.md). The table proves that exactly two depleted fibers do not rescue this particular route to 648. More depletions, non-page edges and other hosts are not covered.

[Ramanujan’s concurrent independent census](https://github.com/eliottcassidy2000/math/blob/3614eb98d3a5513e3be8f64fd0f03eb4d506f1f2/research/ramanujan-erdos600-order62-large-fibers-two-singletons-exact-617.md#addendum-all-exactly-two-depleted-cases-including-empty-lines) obtains the same three global maxima and witnesses. The distinct pieces here are the six-orbit quotient for equal depleted sizes and the local board-versus-degree bound. On (6,6,6), the three-count relaxation used in that census gives at most 81 because 6E−432≤2E/3; the board-degree argument below sharpens this to 76.

## Orbit and page audit

Fix a largest line at 0 (vertex transitivity and the one-depletion replay already certify that this is allowed). Its ten neighbors form five pairs. A nonneighbor is encoded by which side of each pair it meets; in the supplied labels the 16 words have odd parity. Every permutation of the five positions and every even bit mask yields a rooted automorphism, checked on every adjacency in the replay. The resulting orbit count is six for an unordered equal-size depleted pair, eight for a mixed ordered pair. This uses actual rooted automorphisms rather than assuming that two pictures with the same pair adjacency are equivalent. Starting with 24 other fibers of size two, distribute exactly 14−m−s−t increments among them, capping at the fixed largest size m. The verifier checks **87,269,946 representative profiles**, including both equal and mixed depletion sizes; this counts re-used representatives when the largest size ties.

Empty pages contribute zero. A singleton with two positive fibers b≤c contributes at most min(3b+c,5b); the 111 cap is three. Every edge is on only one host page, so each local bound adds globally. The replay imports the verified small local scores from the corrected one-depletion table; extra page types use safe upper bounds. For any page of sizes a,b,c, each third-part vertex is incident to at most min(a+b,3min(a,b)) edges, since its two neighbor sets have ratio at most two (use the link's maximum degree two and no isolated neighbors). A second bound is 5ab: each opposite-board edge supports at most two triangles, and incident edges on that part are no more than twice the triangle count. Permuting parts and the earlier delete-one estimate further tighten the new entries.

The only initially uncontrolled contender is a page of sizes **6,6,6**, which the raw deletion bound overprices at 91. Here a sharper local bound is 76. Write T for the largest of the three board edge counts. At a vertex of the opposite part with i,j neighbors on the two board shores, the i×j subboard has at most 2 min(i,j) edges; hence T ≤36−ij+2 min(i,j). If T≤24 there are at most 72 total edges. If 25≤T≤28 each opposite vertex has degree ≤8 (any i+j≥9 would give T≤24), so E≤T+48≤76. If 29≤T≤32 the degree bound is 7, giving E≤74. If 33≤T≤36 the degree bound is 6, giving E≤72. This analytic exclusion removes the 91-point page artifact without claiming to know the true optimum of the 666 page itself.

Upper-score rows by largest size m are shown here; only each column's overall maximum is asserted attained, not every nonmaximal row.

| m | 1,1 | 1,0 | 0,0 |
|---:|---:|---:|---:|
| 6 | 617 | 594 | 576 |
| 7 | 606 | 584 | 571 |
| 8 | 598 | 575 | 565 |
| 9 | 586 | 566 | 550 |
| 10 | 572 | 552 | 539 |
| 11 | 558 | 538 | 523 |
| 12 | 541 | 522 | 508 |
| 13 | — | 504 | 490 |
| 14 | — | — | 472 |

## Explicit witness profiles

Unlisted fibers have size two. Each has a size-six fiber at line 0; the 2,3,3 pages use the corrected local construction.

* 617: singletons 1,6; size-three fibers 2,7,9,10,13,24.
* 594: singleton 1, empty 6; size-three fibers 8,9,12,15,21,23,25.
* 576: empty 1,6; size-three fibers 8,9,10,12,16,21,22,24.

### Exhaustive upper replay

```cpp
#include <bits/stdc++.h>
using namespace std;
const int n=27,Z=19;
using T=array<int,3>; using P=array<int,2>;
bool adj[n][n];vector<T> pages,inc[n];
int U[Z][Z][Z],a[n];int best,qpos,vpos;long long cnt,ties;vector<int> win;
int pg(T t){
 int x=a[t[0]],y=a[t[1]],z=a[t[2]];
 if(x>y)swap(x,y);if(y>z)swap(y,z);if(x>y)swap(x,y);
 if(!x)return 0;
 if(x==1)return y==1&&z==1?3:min(3*y+z,5*y);
 int c=U[x][y][z];assert(c>=0);return c;
}
void dfs(int i,int rem,int m,int e){
 if(!rem){
  cnt++;
  if(e>best){best=e;ties=1;win=vector<int>(a,a+n);}
  else if(e==best)ties++;
  return;
 }
 for(int j=i;j<n;j++)if(j!=qpos&&j!=vpos){
  int E=e;for(T t:inc[j])E-=pg(t);
  for(int dx=1;dx<=min(rem,m-2);dx++){
   a[j]=2+dx;int F=E;for(T t:inc[j])F+=pg(t);
   dfs(j+1,rem-dx,m,F);
  }
  a[j]=2;
 }
}
void makeHost(){
 vector<P>P2;for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)P2.push_back({i,j});
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
  bool v=false;
  if(j<12)v=i<6&&j>=6&&i!=j-6;
  else if(i<12)v=P2[j-12][0]==i%6||P2[j-12][1]==i%6;
  else v=P2[i-12][0]!=P2[j-12][0]&&P2[i-12][0]!=P2[j-12][1]&&P2[i-12][1]!=P2[j-12][0]&&P2[i-12][1]!=P2[j-12][1];
  adj[i][j]=adj[j][i]=v;
 }
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(adj[i][j])for(int k=j+1;k<n;k++)if(adj[i][k]&&adj[j][k]){
  T t={i,j,k};pages.push_back(t);for(int d:t)inc[d].push_back(t);
 }
 assert(pages.size()==45);for(int i=0;i<n;i++)assert(inc[i].size()==5);
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(adj[i][j]){int c=0;for(int k=0;k<n;k++)c+=adj[i][k]&&adj[j][k];assert(c==1);}
}
vector<P> orbit(bool unordered){
 vector<P> pairs;int toword[n],vword[32];fill(toword,toword+n,-1);fill(vword,vword+32,-1);
 for(int i=1;i<n;i++)if(adj[0][i])for(int j=i+1;j<n;j++)if(adj[0][j]&&adj[i][j])pairs.push_back({i,j});
 assert(pairs.size()==5);
 for(int i=1;i<n;i++)if(!adj[0][i]){
  int s=0;for(int h=0;h<5;h++){auto [x,y]=pairs[h];assert(adj[i][x]!=adj[i][y]);s+=adj[i][y]<<h;}
  assert(__builtin_popcount((unsigned)s)%2==1&&vword[s]<0);toword[i]=s;vword[s]=i;
 }
 int f[27],perm[5]={0,1,2,3,4};vector<array<int,n>> group;
 do{for(int mask=0;mask<32;mask++)if(__builtin_popcount((unsigned)mask)%2==0){
  f[0]=0;for(int h=0;h<5;h++)for(int b=0;b<2;b++)f[pairs[h][b]]=pairs[perm[h]][b^(mask>>h&1)];
  for(int i=1;i<n;i++)if(toword[i]>=0){int q=toword[i]^mask,s=0;for(int h=0;h<5;h++)s|=(q>>h&1)<<perm[h];assert(vword[s]>=0);f[i]=vword[s];}
  set<int>check(f,f+n);assert(check.size()==n);
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)assert(adj[i][j]==adj[f[i]][f[j]]);
  array<int,n> g;copy(f,f+n,g.begin());group.push_back(g);
 }}while(next_permutation(perm,perm+5));
 vector<P> out;bool seen[n][n]={};
 for(int i=1;i<n;i++)for(int j=1;j<n;j++)if(i!=j&&!seen[i][j]&&(!unordered||i<j)){
  out.push_back({i,j});for(auto &g:group){seen[g[i]][g[j]]=true;if(unordered)seen[g[j]][g[i]]=true;}
 }
 return out;
}
void makeLocal(){
 for(auto &h:U)for(auto &j:h)for(auto &k:j)k=-1;
 const int prior[][4]={{0,0,0,0},{0,0,1,0},{0,0,2,0},{0,0,3,0},{0,0,4,0},{0,0,5,0},{0,1,1,0},{0,1,2,0},{0,1,3,0},{0,1,4,0},{0,1,5,0},{0,2,2,0},{0,2,3,0},{0,2,4,0},{0,2,5,0},{0,3,3,0},{0,3,4,0},{0,3,5,0},{0,4,4,0},{0,4,5,0},{0,5,5,0},{1,1,1,4},{1,1,2,5},{1,1,3,5},{1,1,4,5},{1,1,5,5},{1,2,2,8},{1,2,3,9},{1,2,4,10},{1,2,5,10},{1,3,3,12},{1,3,4,13},{1,3,5,14},{1,4,4,16},{1,4,5,17},{1,5,5,20},{2,2,2,12},{2,2,3,14},{2,2,4,16},{2,2,5,17},{2,3,3,18},{2,3,4,20},{2,3,5,22},{2,4,4,24},{2,4,5,26},{2,5,5,30},{3,3,3,21},{3,3,4,25},{3,3,5,28},{3,4,4,30},{3,4,5,32},{3,5,5,37},{4,4,4,36},{4,4,5,38},{4,5,5,44},{5,5,5,51},{2,2,6,18},{2,2,7,19},{2,2,8,20},{2,2,9,20},{2,3,6,24},{2,3,7,25},{2,3,8,26},{2,3,9,27},{2,4,6,28},{2,4,7,30},{2,4,8,32},{2,4,9,33},{2,5,6,32},{2,5,7,34},{2,5,8,36},{2,5,9,38},{2,6,6,36},{2,6,7,38},{2,6,8,40},{2,7,7,42},{3,3,6,30},{3,3,7,32},{3,3,8,34},{3,3,9,36},{3,4,6,36},{3,4,7,38},{3,4,8,40},{3,4,9,42},{3,5,6,42},{3,5,7,44},{3,5,8,46},{3,6,6,48},{3,6,7,50},{4,4,6,43},{4,4,7,45},{4,4,8,49},{4,5,6,50},{4,5,7,52},{2,2,10,20},{2,2,11,20},{2,2,12,20},{2,3,10,28},{2,3,11,29},{2,4,10,34},{3,3,10,37},{4,6,6,61},{5,5,6,62}};
 for(auto &g:prior) U[g[0]][g[1]][g[2]]=g[3];
 for(int s=6;s<=18;s++)for(int x=2;3*x<=s;x++)for(int y=x;2*y+x<=s;y++){
  int z=s-x-y;if(U[x][y][z]>=0)continue;int u=5*x*y;
  for(T g:vector<T>{{x,y,z},{x,z,y},{y,z,x}}){
   auto [a,b,c]=g;u=min(u,a*b+c*min(a+b,3*min(a,b)));
   if(c>2){T w={a,b,c-1};sort(w.begin(),w.end());int v=U[w[0]][w[1]][w[2]];
    if(v>=0)u=min(u,(2*c*v+3*a*b)/(2*c-1));
   }
  }
  U[x][y][z]=u;
 }
}
int main(int argc,char**argv){
 makeHost();makeLocal(); U[6][6][6]=76;
 auto R=orbit(true),S=orbit(false);
 cerr<<"orbits "<<R.size()<<" "<<S.size()<<"\n";
 for(P st:vector<P>{{1,1},{1,0},{0,0}}){
  auto [s,t]=st;
  if(argc>1&&atoi(argv[1])!=s+t)continue;
  for(int m=6;m<=14-s-t;m++){
   int top=-1;long long total=0,tt=0;P op{};vector<int> W;
   for(P qv:(s==t?R:S)){
    qpos=qv[0];vpos=qv[1];fill(a,a+n,2);a[0]=m;a[qpos]=s;a[vpos]=t;
    int E=0;for(T pg1:pages)E+=pg(pg1);
    best=-1;cnt=ties=0;
    dfs(1,14-m-s-t,m,E);total+=cnt;
    if(best>top){top=best;W=win;op=qv;tt=ties;}else if(best==top)tt+=ties;
   }
   cout<<s<<','<<t<<','<<m<<' '<<top<<' '<<total<<' '<<tt<<' '<<op[0]<<','<<op[1]<<' ';
   for(int w:W)cout<<w<<',';cout<<endl;
  }
 }
}

```

### Graph witness replay

Copy just `const local=…` and `const schlafli=…` from the pinned [one-depletion graph checker](https://github.com/eliottcassidy2000/math/blob/296c41e159c6ba1c87a3d6e136d1a719a9b32de9/research/erdos600-order62-large-fibers-one-depletion-exact-623-596.md), before `const {tri,edge}=schlafli()`, then append the following. This rebuilds the actual 62-vertex graphs and checks every edge's triangle multiplicity (not just a page-score sum).

```js
const tri=schlafli().tri,cache={};
function verifyGraph(a){
 let n=0;const off=a.map(x=>{const v=n;n+=x;return v;});
 const G=Array.from({length:n},()=>new Uint8Array(n));
 function add(x,y){if(G[x][y])throw Error("duplicate");G[x][y]=G[y][x]=1}
 for(const p of tri){const [u,v,w]=p.slice().sort((i,j)=>a[i]-a[j]);const [x,y,z]=[u,v,w].map(i=>a[i]);if(!x)continue;
 const k=[x,y,z].join();
 const q=cache[k]??=local(x,y,z),{row,seq}=q.W;
 for(let i=0;i<x;i++)for(let j=0;j<y;j++)if(row[i]>>j&1)add(off[u]+i,off[v]+j);
 for(let k=0;k<seq.length;k++){const [I,J]=seq[k];for(let i=0;i<x;i++)if(I>>i&1)add(off[u]+i,off[w]+k);for(let j=0;j<y;j++)if(J>>j&1)add(off[v]+j,off[w]+k);}
 }
 let e=[0,0,0];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(G[i][j]){
 let c=0;for(let k=0;k<n;k++)c+=G[i][k]&G[j][k];if(c!==1&&c!==2)throw Error("cap");e[c]++;
 }
 return [n,e[1]+e[2],e[1],e[2]];
}


const W=[[6,1,3,2,2,2,1,3,2,3,3,2,2,3,2,2,2,2,2,2,2,2,2,2,3,2,2],[6,1,2,2,2,2,0,2,3,3,2,2,3,2,2,3,2,2,2,2,2,3,2,3,2,3,2],[6,0,2,2,2,2,0,2,3,3,3,2,3,2,2,2,3,2,2,2,2,3,3,2,3,2,2]];
const want=[[62,617,142,475],[62,594,108,486],[62,576,84,492]];
for(let i=0;i<W.length;i++)if(String(verifyGraph(W[i]))!==String(want[i]))throw Error("attainment");
```

## Exact local sharpening: the (6,6,6) maximum is 72

The 76 upper bound suffices for the global table. Link non-isolation and the geometry of the missing board edges give the stronger bound 73. Write T for the largest board edge count and look at the six vertices on the opposite fiber. Their link shore sizes i,j satisfy max(i,j)≤2min(i,j), by minimum degree one and maximum degree two in each nonempty link. In particular, if an opposite vertex has degree 7, its link has shores (3,4); if it has degree 8, its shores are (3,5), (4,4), or (5,3). Call a row or column of the chosen board heavy if it has at least two missing edges.

* If T≤24, the total is ≤72. If T≥29, the earlier board bound gives opposite degrees ≤7. A degree-seven link would have shores (3,4) and forces T≤30. Thus at T=29 or 30 the bound is ≤72, and at T≥31 degree ≤6 also gives ≤72.
* If T=28, a degree-eight link must use a 4×4 rectangle containing all eight missing edges, exactly two in each row and column. Those same four rows and columns are forced for every degree-eight link; any occupied edge of the rectangle permits at most two such links. The opposite degrees therefore sum to ≤44 and the total to ≤72.
* If T=27 and the total were ≥74, at least five opposite vertices would have degree eight. A 3×5 link must contain all nine missing edges, at least three per selected row. This rules out 4×4 degree-eight links (no other heavy row) and the opposite 5×3 type (the common 3×3 rectangle would consist entirely of missing edges, leaving isolated link columns). All degree-eight links would then have the same orientation, so five provide 25 edges to one board shore; the last vertex, of degree at least seven, has at least three neighbors there. This contradicts that every board has ≤27 edges. If there is no 3×5 or 5×3 type, the 4×4 links all use the same heavy rows and columns (there are at most four of each with nine missing edges), so at most two of them are possible. Thus the total is ≤73.
* If T=26 and the total were ≥74, all six opposite vertices would have degree eight. A 3×5 link contains at least nine of the ten missing edges, at least three per selected row. This again prevents 4×4 links. If both orientations 3×5 and 5×3 occurred, their intersection 3×3 rectangle would contain at least eight missing edges. At least two of its columns would be wholly empty on these three rows; the 3×5 link can omit only one of the six columns, a contradiction to non-isolation. All six links would consequently have one orientation, giving 30 edges to one shore. In the remaining case all links are 4×4. There are at most five heavy rows and five heavy columns. If either side has only four heavy positions, all links share that set, and any used opposite-side position can appear in at most two links (it then has the same nonempty neighborhood). This would give at most ten selections, instead of the required 24. If both sides have five heavy positions, the ten missing edges give each of those positions degree exactly two in the missing graph. A 4×4 link would omit one heavy column; its two missing neighbors cannot both be in the single omitted heavy row. At least one selected row would then have degree >2 in the link. This excludes 74.
* At T=25, degree ≤8 gives at most 73 directly.

The last possible value 73 is also excluded. Its largest board must have 25≤T≤27 by the bounds above.

* **T=27:** At least four opposite vertices have degree eight. A 3×5 link uses all nine missing edges in its three chosen rows; its five selected columns are non-isolated and thus each contains at most two missing edges within those rows. All five columns must have a missing edge, so the omitted column is the unique clean one. The same three rows and same five columns are forced in every such link; at most two vertices can reuse that rectangle. The opposite 5×3 type is incompatible (all nine missing edges would fill the common 3×3 rectangle), and there are no 4×4 links if a 3×5 link occurs (only three rows are heavy). If only 4×4 links occur, at most two can reuse their forced rectangle. Both contradict four degree-eight vertices.
* **T=26:** Exactly five opposite vertices have degree eight and one has degree seven, whose link necessarily has shores 3 and 4. As in the 74 exclusion above, 3×5 and 5×3 cannot coexist, nor can either coexist with 4×4. Five links of one 3×5 orientation give at least 25+3>26 edges on one board. Five 4×4 links are impossible: with a fixed side of four heavy positions there are at most ten selections on the other side, not twenty; with five heavy positions on both sides every omitted heavy column has two missing neighbors and cannot be omitted. These arguments do not need the sixth link to have degree eight.
* **T=25:** All six opposite vertices have degree eight. Let a and b count the two 3×5 orientations. The two other board sizes are 24+a−b and 24−a+b, so |a−b|≤1. If both orientations occur, their two missing-edge rectangles contain at least nine zeros each, so their common subrectangle contains at least seven of the eleven zeros. It must be the full 3×3 (a smaller intersection has at most six cells). But none of its columns is all zero on the three rows of the 3×5 link, which bounds the intersection at six zeros. Thus a+b≤1. If there is one 3×5 link, its three rows already contain at least nine zeros, so there are at most four heavy rows altogether. The five other 4×4 links would share those four rows, giving the same ten-versus-twenty contradiction.
  
  It remains that all six links are 4×4. Four heavy positions on either side is again impossible, so each side has five heavy positions. An omitted heavy column cannot contain missing entries in two heavy rows of missing degree exactly two: only one row is omitted, and the other would then have degree three in the link. If all five heavy rows have missing degree two, at most one missing entry is in the light row; any omittable heavy column must use that entry. If one heavy row has missing degree three, every omittable heavy column must contain one of its three missing entries. Either way at least two heavy columns are present in all six links. For one such column let z be its number of zeros on the five heavy rows; z≤3 since each of the other four heavy columns uses at least two of the eleven zeros. Each of the six links uses at least 4−z edges at this column, whereas the 5−z available edges can support at most two links apiece. The strict inequality 6(4−z)>2(5−z) for z≤3 is a contradiction.

For 72 edges, label all three shores mod 6. The allowed differences from the first shore to each of the other two are {0,1,3,4}, and the differences from the second to the third are {1,2,4,5}. All 72 edges lie in exactly two triangles, as the following verifies. This attains the local upper bound. It leaves all three previously verified global caps unchanged; their attaining profiles do not use a 666 page.

```js
const mod=x=>(x%6+6)%6,A=[0,1,3,4],B=[1,2,4,5];
const E=new Map();
for(let i=0;i<6;i++)for(let j=0;j<6;j++){
 if(A.includes(mod(j-i))){E.set(`0,${i},1,${j}`,0);E.set(`0,${i},2,${j}`,0);}
 if(B.includes(mod(j-i)))E.set(`1,${i},2,${j}`,0);
}
for(let i=0;i<6;i++)for(let j=0;j<6;j++)for(let k=0;k<6;k++){
 const T=[`0,${i},1,${j}`,`0,${i},2,${k}`,`1,${j},2,${k}`];
 if(T.every(e=>E.has(e)))for(const e of T)E.set(e,E.get(e)+1);
}
if(E.size!==72||[...E.values()].some(t=>t!==2))throw Error("circulant page");
```
