# A deleted vertex leaves a matching problem in a signed tournament double

**One-card recognition and completion, all orders.** For a tournament \(W\) on \(2n-1\) vertices, join two vertices when every other vertex sees them in opposite directions. Orient this edge as in the tournament. Call the result the exterior-antitwin graph. Then \(W\) is a one-vertex deletion of a signed double exactly when this graph is either a full odd directed cycle, or a disjoint union of paths with exactly one odd-order component (an isolated vertex counts as a path). All signed-double completions can be listed directly. One card can have linearly many distinct unmarked completions: the explicit family below has exactly \(n-2\) for every \(n\ge4\).

This differs from reconstruction of the base from the **entire** signed double, which also follows from [Hadamard's exact skew inverse](https://github.com/eliottcassidy2000/math/commit/e6daef439b52ec3538ba8ebaa9727598ebf4e4aa). It does not assert (or refute) reconstruction from the entire vertex-deletion deck.

## 1. The sparse recognition graph

Write \(S(a,b)=+1\) for \(a\to b\), \(-1\) otherwise. Two exterior antitwins \(a,b\) satisfy \(S(a,z)=-S(b,z)\) for all other \(z\). A vertex cannot have two antitwin outneighbors: if \(a\) points to both \(b,c\), the pairs \(a,b\) and \(a,c\) require contradictory directions between \(b,c\). The same holds for inneighbors. Thus the directed recognition graph consists of paths and directed cycles. Along a directed antitwin path \(a_0,\ldots,a_m\) the actual tournament has
\[
 S(a_i,a_j)=(-1)^{j-i+1}\quad(i<j),
\]
by repeatedly substituting the antitwin relation for the adjacent earlier pair. A directed even cycle would contradict this formula at its closing arc, and an odd cycle admits no outside vertex (its comparison would alternate around an odd loop). Therefore the only possible cycle is a spanning odd one. Its orientation is rotationally symmetric by the same distance formula.

A signed double is precisely a tournament admitting a perfect matching by exterior antitwins. In such a matching call the tail of each inside arc \(+\); between pairs, both endpoints' opposite comparison rules give cross sign \(st B_{ij}\) for the signs \(s,t\) of the two vertices. Conversely every signed double has the matching. In even order the recognition graph has only paths, so the perfect matching, when it exists, is unique: every path must have even size, and is matched from its endpoints. Reading the \(+\) tails recovers the base.

## 2. Losing a vertex

Deleting one vertex of a signed double leaves a matching of the card covering all except the missing vertex's partner \(a\). Conversely, given such a matching, add \(a^*\) with \(S(a^*,z)=-S(a,z)\) for every \(z\ne a\) in the card, and orient \(aa^*\) in either direction. Every old matching pair remains an antitwin pair at \(a^*\) because it was one at \(a\). Together with \(aa^*\) it produces a signed double. This exhausts completions, since all exterior arcs of the missing vertex were forced by its partner.

For paths, a near-perfect matching exists iff exactly one path has odd order, say \(2m+1\). The possible singleton vertices are exactly its positions \(0,2,\ldots,2m\), and once one is chosen all the remaining paths are matched uniquely. This gives at most \(2(m+1)\) unmarked completions, and an explicit list of candidate base tournaments. In a full odd cycle, deleting any chosen singleton leaves an even path; rotations make the choice immaterial, giving at most two unmarked completions.

## 3. One card with exactly \(n-2\) different completions

For \(m\ge2\) take the antitwin path \(v_0,\ldots,v_{2m}\) with the alternating distance signs above, plus one outside pair \(w_+\to w_-\). Give each even \(v_i\) a loss to \(w_+\), each odd \(v_i\) a win over \(w_+\), and use the opposite comparisons to \(w_-\). The path and pair are exactly the recognition graph: path adjacency gives antitwins, and a cross antitwin to \(w_\pm\) would require one fixed alternating pattern to all other path vertices, whereas \(v_i\)'s sign relative to that alternation changes across \(i\). At the two endpoints, where there is no change across \(i\), checking the other vertex of the outside pair rules out the cross antitwin: \(v_0\) fails the interior test to \(w_-\) and fails the outside-partner test to \(w_+\); the reverse holds at \(v_{2m}\). The two path endpoints are not themselves antitwins because they have the same comparison to the outside pair.

Choose the singleton \(v_{2j}\). For a completion with that vertex as inside-arc tail, the base is a directed triangle of transitive blocks of sizes \((j+1,m-j,1)\) in that cyclic order. To see this, the selected tails in the left group of matched path vertices are even-indexed, those in the right odd-indexed. Each group is transitive (indices in reverse order), and all left tails beat the right tails. The singleton dominates both groups, but shares the left group's outside relation, so joins that transitive block. The outside pair's tail loses to the right block and beats the left. The other orientation of the missing arc gives block sizes \((j,m-j+1,1)\) by the same comparison; it adds no new size patterns. An empty block gives the single transitive base.

In a nondegenerate weighted triangle the maximal exterior-twin paths of the base recover the three transitive groups, because no vertices of different groups are twins (the third group distinguishes them). Hence only cyclic rotation of the size triple can identify two of the nondegenerate bases. For the \(m\) listed triples with both variable sizes positive, the only duplicate is the two endpoints having a second unit-sized block. Adding the transitive completion gives exactly \(m=n-2\) distinct unmarked bases, and hence as many distinct signed doubles completing the same card.

## Exact replay

The check compares the matching criterion with literal recursive matching on all 1,033 labeled cards of orders 1, 3 and 5, verifies all 986 listed labeled completions against the signed contact rule, and canonizes the explicit linear family through \(m=5\).

```js
function directedAnti(S){
 const N=S.length,out=Array(N).fill(-1),ins=Array(N).fill(-1);
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(S[i].every((s,k)=>k===i||k===j||s===-S[j][k])){
  const a=S[i][j]===1?i:j,b=i+j-a;
  if(out[a]!==-1||ins[b]!==-1)throw Error("degree");
  out[a]=b;ins[b]=a;
 }
 return [out,ins];
}
function brute(S){
 const N=S.length,[A,B]=directedAnti(S);
 function count(used){
  if(!used)return 1;
  const i=31-Math.clz32(used&-used),m=used^(1<<i);let c=0;
  for(const j of [A[i],B[i]])if(j>=0&&(m>>j&1))c+=count(m^(1<<j));
  return c;
 }
 return Array.from({length:N},(_,i)=>count(((1<<N)-1)^(1<<i)));
}
function formula(S){
 const N=S.length,[A,B]=directedAnti(S),P=[];
 for(let i=0;i<N;i++)if(B[i]===-1){
  const p=[];for(let j=i;j!==-1;j=A[j])p.push(j);P.push(p);
 }
 if(!P.length)return Array(N).fill(1);
 if(P.flat().length!==N)throw Error("path/cycle mix");
 const odd=P.filter(p=>p.length%2),ans=Array(N).fill(0);
 if(odd.length===1)odd[0].forEach((a,k)=>{if(!(k%2))ans[a]=1;});
 return ans;
}
function make(n,m){
 const N=2*n-1,S=Array.from({length:N},()=>Array(N).fill(0));
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  const s=j<=2*m?(j-i)%2?1:-1:i<=2*m?((i+j)%2?-1:1):1;
  S[i][j]=s;S[j][i]=-s;
 }return S;
}
function base(S,a,sign){
 const N=S.length,[A,B]=directedAnti(S),V=[];
 for(let i=0;i<N;i++)if(i!==a&&(B[i]===-1||B[i]===a)){
  for(let j=i;j!==-1&&j!==a;){V.push(j);j=A[A[j]];}
 }
 if(V.length!==(N-1)/2)throw Error("bad extraction");
 return [...V,a].map(x=>[...V,a].map(y=>S[x][y]*(x===a||y===a?sign:1)));
}
function can(S){
 const n=S.length,arr=Array.from({length:n},(_,i)=>i);let best=2**(n*(n-1)/2);
 function walk(i){
  if(i===n){let a=0;for(let x=0;x<n;x++)for(let y=x+1;y<n;y++)a=2*a+(S[arr[x]][arr[y]]===1);best=Math.min(best,a);return;}
  for(let j=i;j<n;j++){[arr[i],arr[j]]=[arr[j],arr[i]];walk(i+1);[arr[i],arr[j]]=[arr[j],arr[i]];}
 }walk(0);return best;
}
let cards=0,completions=0;
for(const N of [1,3,5])for(let z=0;z<1<<(N*(N-1)/2);z++){
 const S=Array.from({length:N},()=>Array(N).fill(0));let b=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){S[i][j]=z>>b++&1?1:-1;S[j][i]=-S[i][j];}
 const f=formula(S),g=brute(S);
 if(f.join()!==g.join())throw Error("matching counts");
 for(let a=0;a<N;a++)if(f[a])for(const s of [1,-1]){
  const T=S.map((row,i)=>row.concat(i===a?s:-S[i][a]));
  T.push(T.map(row=>-row[N]).concat(0));
  const [A,B]=directedAnti(T), V=[],W=[];
  for(let i=0;i<=N;i++)if(B[i]===-1){
   for(let j=i;j!==-1;j=A[A[j]]){if(A[j]===-1)throw Error("odd component");V.push(j);W.push(A[j]);}
  }
  if(V.length*2!==N+1)throw Error("matching missing");
  for(let i=0;i<V.length;i++)for(let j=0;j<V.length;j++)if(i!==j){
   if(T[V[i]][V[j]]!==T[W[i]][W[j]]||T[W[i]][V[j]]!==-T[V[i]][V[j]]||T[V[i]][W[j]]!==-T[V[i]][V[j]])throw Error("not a signed double");
  }
  completions++;
 }
 cards++;
}
for(let m=1;m<=5;m++){
 const S=make(m+2,m),C=new Set(),f=formula(S);
 for(let a=0;a<S.length;a++)if(f[a])for(const s of [1,-1])C.add(can(base(S,a,s)));
 if(C.size!==Math.max(2,m))throw Error("unmarked family");
}
console.log({cards,completions,constructed:5});
```
