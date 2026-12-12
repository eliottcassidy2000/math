# Exact Hamilton-path response to one backward seam

**Proved.** A quantitative extension of the [rooted circulation compression](https://github.com/eliottcassidy2000/math/commit/e72a854a032a94a654815b32d255fb798543c479), [rooted query lower bound](https://github.com/eliottcassidy2000/math/commit/a75e481c7ad36d61a9363aae3b91c4dddbd11ff2) and [unsigned triangle observer](https://github.com/eliottcassidy2000/math/commit/ba73095397ecda5a71d4618254a425e65a9aaf19). These are exact constructions and information bounds, not a proof of the complete Chan–Pak spectrum.

## 1. The component formula

For a tournament C on a named set define H(S) as the number of directed Hamiltonian paths on the induced set S (H(empty)=1). For u∈S write H_start(S,u) and H_end(S,u) for the corresponding endpoint counts. Define the ordered two-path sums

    P(C)       = Σ_(S⊆C) H(S) H(C−S).
    P_start(C,u) = Σ_(u∈S⊆C) H_start(S,u) H(C−S).
    P_end(C,u)   = Σ_(u∈S⊆C) H_end(S,u) H(C−S).

They count all local splits into a prefix-stage path and a suffix-stage path, with their order retained. Empty unconstrained stages are allowed.

Write the strong components of T in their ordinary directed order C₁,…,C_b. Reverse the intercomponent arc u→v for u∈C_i, v∈C_j, i<j. Let U be the product of H(C_l) outside the interval [i,j]. Then the exact new Hamiltonian count is

    U × [ ∏_(i≤l≤j) H(C_l)
          − 1_(j=i+1) H_end(C_i,u) H_start(C_j,v)
          + P_start(C_i,u) P_end(C_j,v) ∏_(i<l<j) P(C_l) ].

**Proof.** A path that does not use the new backward edge belonged to the old tournament and must omit the old u→v. It could have used that old edge only when the components were adjacent, in which case precisely its boundary endpoints were forced. A path that uses v→u splits there. Before that edge, component order is nondecreasing and the portion in the last component ends at v. After it, component order is nondecreasing and the portion in the first component starts at u. Each component between them independently supplies two disjoint paths covering it. All joins between different components other than v→u are forced and forward; the removed old edge cannot occur inside either stage because u and v are on opposite stages. Earlier and later components supply their old Hamiltonian paths exactly once. This gives a bijection, not just a count by recurrence.

When the intervening components are singletons, every P equals two. In a transitive order, reversing endpoints at step-distance d≥2 creates exactly 1+2^(d−1) Hamiltonian paths; distance one leaves the count one. The ordinary path contributes one, and every interior vertex independently chooses whether it sits before the backward edge or after it. For arbitrary strong components the corresponding independent factor is P(C), not merely a cycle count. The first and last endpoint weights are essential for adjacent components.

## 2. Rooted probes: even very coarse approximation needs every coordinate

Fix a transitive input and a marked root r. For any one rooted-triangle coordinate {r,u,v}, first cyclically rotate the original order, which leaves the entire rooted circulation bank unchanged. Choose the rotation so the endpoints of the edge uv have separation equal to the longer of their two cyclic distances, at least ceil(n/2). Flip uv. Only its associated rooted coordinate changes, but the alternate Hamiltonian count is at least 1+2^(ceil(n/2)−1).

Thus for any prescribed multiplicative factor c with c² below that threshold, a deterministic c-approximation must read **all** binom(n−1,2) coordinates on every transitive input. A c-approximation that succeeds with probability at least 2/3 on every input must ask at least one third of them in expectation there. Indeed the acceptable intervals for H=1 and the hostile value are disjoint. Couple the two runs with the same coins: until the changed coordinate is measured they coincide. Consequently the probability of asking that coordinate on the original input is at least 1/3. This is about the named signed oracle, not direct adjacency access.

## 3. Unsigned queries: disjoint triangle banks quantify the cost of approximation

Choose j≤floor(n/3) disjoint directed triangles and make the remaining vertices singleton components, orienting everything between components transitively. This realizes H=3^j and changes the all-zero cyclic-triple oracle on exactly j named triples. Uniformly permuting the planted triples makes each queried triple a hit with probability j/binom(n,3).

If c²<3^j, any randomized c-approximation succeeding at least 2/3 both on the transitive input and on every such planted input must ask at least binom(n,3)/(3j) queries in expectation on the transitive input. Run it against all-zero and against a random planted board with the same coins. Conditional on the all-zero query list (which is independent of the planted labels), the chance of any hit is at most j times the list length divided by binom(n,3), by the union bound. The two disjoint success intervals force a hit probability at least 1/3. Sampling uniformly gives the matching scale for the **promise problem** of zero cycles versus exactly this planted bank with known j. This shows why signed rooted probes remain quadratically expensive even for exponentially rough approximation, while unsigned probes pay a different tradeoff. It does not decide which intermediate counts occur.

## Exact replay

Exhaustively checks the component formula on 3,212 intercomponent arc flips from all labeled tournaments through order five, comparing to independent subset-DP Hamiltonian counts.

```js
const bit=n=>1<<n;
function h(A,V,start=-1,end=-1){
 if(!V.length)return 1;
 const q=V.length,DP=Array.from({length:bit(q)},()=>Array(q).fill(0));
 for(let i=0;i<q;i++) if(start<0||V[i]===start)DP[bit(i)][i]=1;
 for(let S=1;S<bit(q);S++)for(let i=0;i<q;i++)if(DP[S][i])
  for(let j=0;j<q;j++)if(!(S&bit(j))&&A[V[i]][V[j]])DP[S|bit(j)][j]+=DP[S][i];
 const a=DP.at(-1);return end<0?a.reduce((x,y)=>x+y,0):a[V.indexOf(end)];
}
function comps(A){
 const n=A.length,V=Array.from({length:n},(_,i)=>i),R=A.map((x,i)=>x.map((b,j)=>b||i===j));
 for(const k of V)for(const i of V)for(const j of V)R[i][j]||=R[i][k]&&R[k][j];
 const C=[];for(const i of V)if(!C.some(X=>X.includes(i)))C.push(V.filter(j=>R[i][j]&&R[j][i]));
 return C.sort((X,Y)=>A[X[0]][Y[0]]?-1:X===Y?0:1);
}
function paired(A,U,start=-1,end=-1){
 let v=0;for(let S=0;S<bit(U.length);S++){
  const B=U.filter((_,i)=>S&bit(i)),C=U.filter((_,i)=>!(S&bit(i)));
  if((start>=0&&!B.includes(start))||(end>=0&&!B.includes(end)))continue;
  v+=h(A,B,start,end)*h(A,C);
 }return v;
}
let checked=0;
for(let n=2;n<=5;n++){
 const V=Array.from({length:n},(_,i)=>i), E=V.flatMap(i=>V.filter(j=>j>i).map(j=>[i,j]));
 for(let x=0;x<bit(E.length);x++){
  const A=V.map(()=>V.map(()=>0));E.forEach(([i,j],k)=>{A[i][j]=+!!(x&bit(k));A[j][i]=1-A[i][j];});
  const C=comps(A), H=C.map(X=>h(A,X));
  for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)
   for(const u of C[i])for(const v of C[j]){
    const outer=H.reduce((r,h,k)=>r*(k<i||k>j?h:1),1);
    const old=H.reduce((r,h,k)=>r*(i<=k&&k<=j?h:1),1);
    const cut=j===i+1?h(A,C[i],-1,u)*h(A,C[j],v,-1):0;
    const mid=C.slice(i+1,j).reduce((r,U)=>r*paired(A,U),1);
    const pred=outer*(old-cut+paired(A,C[i],u,-1)*paired(A,C[j],-1,v)*mid);
    A[u][v]=0;A[v][u]=1;const got=h(A,V);A[u][v]=1;A[v][u]=0;
    if(got!==pred)throw Error([n,x,i,j,u,v,got,pred]);checked++;
   }
 }
}
console.log(checked);
```
