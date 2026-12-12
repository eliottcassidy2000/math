# Exact maxima for positive transitive extreme triples: endpoint stars beat middle stars

December 12, 2026. Let \(n=4H+3\), \(H\ge1\), and let \(T\) be a regular tournament with degree \(m=2H+1\). Call a transitive triple **positive extreme** when it has \(H\) more common predecessors than common successors, the maximum possible imbalance. Previous [middle-root bounds](https://github.com/eliottcassidy2000/math/commit/5cb0697acb42520cd440955bd81fb87fb0f7ba69) pinning the middle do not bound a family whose marked vertex serves as an endpoint.

**Exact endpoint maximum.** The most positive extreme transitive triples sharing a fixed endpoint \(p\), allowed to be top in some and bottom in others, is
\[
 3H-1-1_{\{H\ {\rm even}\}}.
\]
The sharp values for the two roles are \(2H-1\) as top and \(H-1_{\{H\ {\rm even}\}}\) as bottom, attained simultaneously.

**Exact global maximum.** Without fixing any vertex, the same formula is sharp for every \(n\ge11\) in this residue class. At \(n=7\) the answer is instead 3 (where the endpoint bound is 2). Reversal gives the same maxima for the negative sign. These are maxima over regular tournaments for the **transitive** extreme class alone.

## Saturation and the two endpoint roles

Outside a marked triple let \(t_j\) count vertices beating \(j\) of the marks. Degree balance gives \(3(t_3-t_0)=t_1-t_2\); the outside size is \(4H\). Thus imbalance \(H\) is equivalent to every outside vertex beating an odd number of marks. Fix \(p\), write \(O\) for its out-neighbors and \(I\) for its in-neighbors, and \(X\) for the \(O\to I\) cross matrix. Regularity gives \(\sum_{i\in O}X_{i,b}=1+d_I(b)\) for each \(b\in I\).

* **Top:** The two remaining vertices \(u,v\) lie in \(O\). They have identical cross rows and opposite contacts to every vertex of \(O\setminus\{u,v\}\). Conversely those two conditions give saturation. Form the graph of qualifying pairs on \(O\). Its maximum degree is two: if one vertex had three partners then each of the three partners would send either both or neither arcs to the other two, impossible since the three-vertex score sum is odd. Along any path the skew signs strictly alternate by distance: for \(i<j\) on that path, \(S_{ij}=\eta(-1)^{j-i-1}\) for one sign \(\eta\). Use the pair condition on every adjacent pair and the preceding vertex to force the same sign on successive arcs; then propagate from distance one. Therefore an even cycle cannot close. An odd cycle cannot leave another vertex in \(O\), because that vertex's contacts must alternate around the cycle. But any connected component spanning \(O\) would make every cross row identical. This is impossible: each column sum is positive by the displayed regularity identity, so identical rows would force all columns to be full, giving \(d_I(b)=m-1\) for every \(b\). Consequently the qualifying-pair graph is a union of paths with at least two components, giving the \(m-2=2H-1\) bound.
* **Bottom:** The two others lie in \(I\), have identical contacts within \(I\) outside the pair, and have complementary cross columns. Conversely these conditions give saturation. These pairs form a matching: two such edges on a common vertex force a transitive three-vertex path with identical outside contacts in \(I\). Its endpoints have internal degrees differing by two, but their cross columns are identical, contradicting regularity. Each matched pair has internal degrees \(H,H-1\): complementary columns give degree sum \(m-2=2H-1\) and the identical outside contacts give difference one. If there are \(H\) pairs, the remaining vertex in \(I\) has internal degree \(2H\), by summing degrees, so it beats all the pairs. Between any two matched pairs the arcs are uniform. The lower-score vertex of a matched pair therefore has even internal degree, forcing \(H\) odd. This gives the claimed bound in both parities.

## Both bounds are attainable in the same board

Split \(O\) consecutively into groups of sizes \(H,H+1\) in alternating order. Use the regular alternating carousel on \(O\): for \(i<j\), direct \(i\to j\) exactly when \(j-i\) is odd. Every within-group consecutive pair has the required opposite contacts within \(O\). All vertices in a group will use the same cross row.

In \(I\), make \(k=H-1_{\{H\ {\rm even}\}}\) pairs, with a regular tournament on the \(k\) pair indices, each contact expanded uniformly. Within each pair its high vertex beats its low vertex. Connect the group of size \(H\) in \(O\) to every low vertex, and the larger group to every high vertex (all other pair contacts go the other way).

* If \(H\) is odd, one vertex \(S\) remains in \(I\). Let it beat every pair, and let every vertex of \(O\) beat \(S\).
* If \(H\) is even, three vertices \(S,R,T\) remain. Let \(S\) beat both \(R,T\) and every pair; let \(R\to T\). Choose \(H/2\) pairs beating \(R\) and losing to \(T\), with the other \(H/2-1\) pairs beating \(T\) and losing to \(R\). Thus the internal degrees of \(S,R,T\) are \(2H,H-1,H\), respectively. Every vertex of \(O\) beats \(S\); only the small group beats \(R\), and only the large one beats \(T\).

Each pair has internal degrees \(H,H-1\), and all column sums are one more than the internal degree in \(I\). Each row of \(X\) has \(H+1\) wins, and \(O\) is internally regular, so the entire tournament is regular. The \(m-2\) consecutive within-group pairs in \(O\) give the top bound. The \(k\) pairs constructed in \(I\) give the bottom bound.

## From endpoint families to the global maximum

The following incidence restriction turns the local result into a global count. For a positive extreme transitive triple \(S\), let \(x_S\) be its indicator and \(e_S\) the indicator of its two endpoints. With the adjacency matrix \(A\) over \(\mathbb F_2\), saturation gives \(A(\mathbf1+x_S)=e_S\): outside vertices see an odd contact, and among the three marks the middle has odd internal outdegree. The vectors \(\mathbf1+x_S\) are even and \(A+A^{\mathsf T}=I+J\), so
\[
 1+|S\cap S'|\equiv |S\cap\operatorname{end}(S')|+
 |S'\cap\operatorname{end}(S)|\pmod2 .
\]
It follows that triples with one middle have pairwise disjoint endpoint pairs; triples with different middles must have a **common endpoint**, and cannot have both endpoints in common. To verify the latter, if they had no common endpoint, an intersection of size one would have to be a middle of exactly one triple and would give the wrong parity. An intersection of size two without a common endpoint has to consist of the two middles, and again gives the wrong parity. Disjoint triples and identical endpoint pairs both violate the identity directly.

If some middle occurs at least three times, no different middle can meet its three disjoint endpoint pairs. A one-middle family has size at most \(m-2\) by the [middle bound](https://github.com/eliottcassidy2000/math/commit/5cb0697acb42520cd440955bd81fb87fb0f7ba69). If a middle occurs twice and there are other middles, every other endpoint pair must connect its two disjoint pairs, leaving only four possible further edges and hence size at most six. Finally, if every middle occurs just once, the endpoint pairs form an intersecting family of 2-sets, hence either an endpoint star or have size at most three (the edges of a triangle). The sharp endpoint construction dominates these other bounds from \(n=15\) on.

At \(n=11\), a family of size five not already excluded must have two triples around one middle and three endpoint pairs crossing between their disjoint endpoint pairs. Two of those three cross edges are disjoint and must share a second middle. The last edge has a third middle. Label the first middle 0, its ordered endpoint pairs \((1,2),(3,4)\), and the second middle 5, which cannot lie among their four endpoints. The last middle is either an unused endpoint of its edge (one of the other two labels in \(1,2,3,4\)), or an external vertex, which may be called 6. The replay checks all \(4\cdot3\cdot2^3=96\) marked configurations. Impose all marked orientations, outside parity, and row-degree parity as binary linear equations, then enumerate the remaining linear solution space and test the exact degrees 5. Twelve systems are consistent (eight of nullity 12 and four of nullity 14); none is regular. The endpoint construction with four marks is therefore optimal. At \(n=7\) the separate exhaustive labeled regular census checks all 2,640 boards: 960 have no positive transitive extremes and 1,680 have exactly three.

## Archive draws

* [Alternating square-sum projected-simple paths](https://github.com/eliottcassidy2000/math/commit/1682c7cd72286ecf96c201c3a3e7706d189760b4): use alternation to rule out closed components before counting edges.
* [Rank-two Paley Gram twins as transpositions](https://github.com/eliottcassidy2000/math/commit/e4620c3656b75a7699874f2535794c0af90da496): distinguish identical from opposite contacts, since the two endpoint roles reverse that rule.
* [Ferrers matching and polygonal parity](https://github.com/eliottcassidy2000/math/commit/79e1640e0a1cbc24024cef9c584c3aaf9472ec73): first use matching capacity, then check the arithmetic parity defect at equality.

## Self-contained JavaScript replay

```javascript
{
function construct(H){
 const m=2*H+1,n=4*H+3,O=Array.from({length:m},(_,i)=>i+1),I=O.map(v=>v+m);
 const A=Array.from({length:n},()=>Array(n).fill(-1));
 function arc(u,v){if(u===v||A[u][v]!==-1)throw Error("duplicate or loop");A[u][v]=1;A[v][u]=0;}
 for(let u of O)arc(0,u);for(let v of I)arc(v,0);
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)
  if((j-i)%2)arc(O[i],O[j]);else arc(O[j],O[i]);
 const k=H-(1-H%2), low=[],high=[];
 for(let i=0;i<k;i++){low.push(I[2*i]);high.push(I[2*i+1]);arc(high[i],low[i]);}
 for(let i=0;i<k;i++)for(let j=0;j<k;j++)if((j-i+k)%k>0&&(j-i+k)%k<=(k-1)/2)
  for(let x of [low[i],high[i]])for(let y of [low[j],high[j]])arc(x,y);
 const S=I[2*k];
 for(let i=0;i<k;i++)for(let x of [low[i],high[i]])arc(S,x);
 if(k<H){
  const R=I[2*k+1],T=I[2*k+2];
  arc(S,R);arc(S,T);arc(R,T);
  for(let i=0;i<k;i++)for(let x of [low[i],high[i]])if(i<H/2){arc(x,R);arc(T,x);}else{arc(R,x);arc(x,T);}
  O.forEach((u,i)=>{if(i<H){arc(u,R);arc(T,u);}else{arc(R,u);arc(u,T);}});
 }
 for(let i=0;i<m;i++){
   const u=O[i];arc(u,S);
   for(let j=0;j<k;j++)if(i<H){arc(u,low[j]);arc(high[j],u);}else{arc(low[j],u);arc(u,high[j]);}
 }
 if(A.some((r,i)=>r.filter(a=>a===1).length!==m||r.some((a,j)=>i!==j&&a<0)))throw Error("regularity");
 function count(side){
  let f=0;
  for(let i=0;i<side.length;i++)for(let j=i+1;j<side.length;j++){
   const mark=[0,side[i],side[j]];
   let d=0;for(let x=1;x<n;x++)if(!mark.includes(x)){
    if(mark.every(y=>A[x][y]===1))d++;
    if(mark.every(y=>A[y][x]===1))d--;
   }
   f+=d===H;
  }
  return f;
 }
 let t=count(O),b=count(I);
 if(t!==m-2||b!==k)throw [H,t,b];
 return {n,H,top:t,bottom:b,total:t+b};
}
console.log(Array.from({length:20},(_,i)=>construct(i+1)));
}
{
let n=7,m=3,P=[],A=Array.from({length:n},()=>Array(n).fill(0)),d=Array(n).fill(0),l=Array(n).fill(n-1);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)P.push([i,j]);
let count=0,max=0,hist={};let witness;
function rec(b){
 if(b===P.length){
  count++;let C=0;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
   if(A[i][j]===A[j][k]&&A[j][k]===A[k][i])continue;
   let a=0;for(let u=0;u<n;u++)if(u!==i&&u!==j&&u!==k){
    let r=A[u][i]+A[u][j]+A[u][k];a+=(r===3)-(r===0);
   }
   C+=a===1;
  }
  hist[C]=(hist[C]??0)+1;if(C>max){max=C;witness=A.map(r=>r.slice());}
  return;
 }
 let [i,j]=P[b];l[i]--;l[j]--;
 for(let [x,y] of [[i,j],[j,i]]){
  A[x][y]=1;A[y][x]=0;d[x]++;
  if(d[i]<=m&&d[j]<=m&&d[i]+l[i]>=m&&d[j]+l[j]>=m)rec(b+1);
  d[x]--;
 }
 l[i]++;l[j]++;
}
rec(0);
if(count!==2640||max!==3)throw Error(JSON.stringify({count,max,hist,witness}));
console.log({count,max,hist});
}
{
function check(n,L){
 const m=(n-1)/2, pairs=[], bit=Array.from({length:n},()=>Array(n));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   let x=1n<<BigInt(pairs.length);bit[i][j]=x;bit[j][i]=x;pairs.push([i,j]);
 }
 const B=Array(pairs.length).fill(0n),b=Array(pairs.length).fill(0);
 function eq(a,c){
   for(let i=0;i<pairs.length;i++)if(a>>BigInt(i)&1n){
     if(B[i]){a^=B[i];c^=b[i];}else{B[i]=a;b[i]=c;return true;}
   }
   return !c;
 }
 for(let i=0;i<n;i++){
   let a=0n,c=m%2^(i%2);for(let j=0;j<n;j++)if(j!==i)a^=bit[i][j];
   if(!eq(a,c))return null;
 }
 for(let [a,i,c] of L){
   for(let [u,v] of [[a,i],[i,c],[a,c]])if(!eq(bit[u][v],+(u<v)))return null;
   for(let p=0;p<n;p++)if(p!==a&&p!==i&&p!==c)
      if(!eq(bit[p][a]^bit[p][i]^bit[p][c],1^(+(p>a)^+(p>i)^+(p>c))))return null;
 }
 const absent=[];let pre=0n;
 for(let i=pairs.length-1;i>=0;i--){
  if(!B[i]){absent.push(i);continue;}
  let v=B[i]&pre, p=b[i];while(v){v&=v-1n;p^=1;}
  if(p)pre^=1n<<BigInt(i);
 }
 const basis=absent.map(k=>{
  let z=1n<<BigInt(k);
  for(let i=k-1;i>=0;i--)if(B[i]){
   let v=B[i]&z,p=0;while(v){v&=v-1n;p^=1;}if(p)z^=1n<<BigInt(i);
  }
  return z;
 });
 return {pairs,B,pre,basis};
}
function trySolution(x,n){
 const m=(n-1)/2,{pairs,pre,basis}=x; if(basis.length>22)return "large"+basis.length;
 let v=pre;
 for(let s=0;s<2**basis.length;s++){
  if(s){let col=31-Math.clz32(s&-s);v^=basis[col];}
  let d=Array(n).fill(0),h=v;
  for(let k=0;k<pairs.length;k++,h>>=1n)d[pairs[k][h&1n?0:1]]++;
  if(d.every(i=>i===m))return v.toString();
 }
 return false;
}
let total=0,valid=0,depth={},sol=[];
let cross=[[1,3],[1,4],[2,3],[2,4]];
for(let drop=0;drop<4;drop++){
 let E=cross.filter((_,i)=>i!==drop);
 let singleton=E.findIndex(([a,b],i)=>E.every(([c,d],j)=>i===j||a===c||b===d));
 for(let mid of [...[1,2,3,4].filter(x=>!E[singleton].includes(x)),6])
 for(let bits=0;bits<8;bits++){
 const T=[[1,0,2],[3,0,4],...E.map(([a,b],i)=>bits>>i&1?[a,i===singleton?mid:5,b]:[b,i===singleton?mid:5,a])];
 const x=check(11,T);total++;if(x){valid++;depth[x.basis.length]=(depth[x.basis.length]??0)+1;let s=trySolution(x,11);if(s)sol.push([T,s]);}
 }
}
if(total!==96||valid!==12||depth[12]!==8||depth[14]!==4||sol.length)throw Error("11 census");
console.log({total,valid,depth,sol});
}
```
