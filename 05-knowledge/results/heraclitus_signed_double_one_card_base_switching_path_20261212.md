# One deleted card determines the base switching class of a signed double

[Nemenyi's exterior-antitwin recognition](https://github.com/eliottcassidy2000/math/commit/238a286db34b27f8bf90c8e92ee007c2e8c555d7) gives cards with linearly many nonisomorphic original doubles. Nevertheless **every completion from a given card has the same base up to vertex switching and relabeling**. In the path case all the possible base orientations, in one common labeling, lie on a single path of one-vertex switches. If the unique odd component has 2m+1 vertices, there are at most m+2 candidates instead of 2m+2. [Nemenyi's concurrent split classification](https://github.com/eliottcassidy2000/math/commit/f68e8ab782fadd856169dc942b90312e66549cf2) independently sharpens the count and realizes it without labels; the common switching class and explicit one-vertex switch path are the refinements here. This reconstructs the base switching class from any one card, not the actual tournament from the full deletion deck. It is specific to signed-double completions; general tournament reconstruction has [known counterexamples](https://onlinelibrary.wiley.com/doi/10.1002/jgt.3190010108).

## Sliding the unmatched vertex

The base of a signed double can be read from the tails of its pair arcs; this absorbs the inside signs into a switch of the underlying base. Start from the recognized antitwin graph. Every even path has a forced perfect matching. Write the unique odd path as

    v_0 -> v_1 -> ... -> v_(2m).

At the choice v_(2j) of unmatched vertex, form C_j^+ by using v_(2j) itself as the tail of its completed pair. Use the old pair tails on all other matched edges. Reversing the new inside arc gives C_j^-: it switches exactly the base vertex corresponding to the unmatched vertex, because the new tail has all opposite external comparisons.

Now slide the unmatched point two steps forward from a=v_(2j-2) to c=v_(2j), and put b=v_(2j-1). Before the slide the two representatives in this segment are a (unmatched) and b (tail of b->c). Afterward they are a (tail of a->b) and c (unmatched). Everywhere else the tail list is unchanged. Replacing b by c at the same label negates all its comparisons, by the exterior-antitwin property of b,c, including the comparison to a. Hence the move from C_(j-1)^+ to C_j^+ switches just the label at which b is replaced by c. The minus choice at the new position switches this label back:

    C_j^- = C_(j-1)^+     for 1<=j<=m,

in that common labeling. Only C_0^- adds a possible initial term. The complete list is the path C_0^-, C_0^+, C_1^+, ..., C_m^+. All the flipped labels along the path are distinct. If there is any even component, the m+2 matrices are distinct in this common labeling (a nontrivial switch acts trivially on a complete skew matrix only when it flips every vertex). Unmarked identifications can still reduce the number. If there is no even component, the first and last matrices agree because the path flips every base vertex.

If the card instead has a spanning odd antitwin cycle, rotations are card automorphisms: the arc signs are given by alternating directed distance. Thus all choices of unmatched position agree up to relabeling, and the two orientations at any one position differ by a single switch. This covers every recognized card.

As a consequence any invariant of the base switching class, for instance its entire skew spectrum, is available from a single deleted card even when the exact base and its ordinary induced decks are not. The skew spectrum is unchanged by a switch because the skew matrix is conjugated by a diagonal sign matrix.

Archive prompts: the [odd-order switching indicator](https://github.com/eliottcassidy2000/math/commit/22ba184396ad5efae6d525fa1046212290d0be8c) suggested fixing a representative labeling for a sign quotient; the [Rule30 marked amalgamation repair](https://github.com/eliottcassidy2000/math/commit/f4980542a0ab7969ee991d9c015a993ed788d32f) suggested comparing adjoining completions that differ at just one representative; the [six reads of a signed double](./heraclitus_signed_double_seven_deck_six_reads_20261212.md) give a complementary comparison of switches whose exact induced decks can vary.

## Exact replay

Checks the slide step literally in the tail coordinates on every labeled card of orders 1,3,5, and on the explicit long path plus pair family through m=30. The antitwin discovery routines adapt Nemenyi's replay.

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

function makePairs(S){
 const N=S.length,[A,B]=directedAnti(S),components=[];
 if(!B.some(v=>v===-1))return [A,components];
 for(let i=0;i<N;i++)if(B[i]===-1){
  const P=[];for(let j=i;j!==-1;j=A[j])P.push(j);components.push(P);
 }return [A,components];
}
const switchAt=(S,k)=>S.map((r,i)=>r.map((t,j)=>((i===k)!==(j===k))?-t:t));
const on=(S,V)=>V.map(i=>V.map(j=>S[i][j]));
const same=(X,Y)=>X.every((r,i)=>r.every((x,j)=>x===Y[i][j]));
function check(S){
 const [next,C]=makePairs(S),N=S.length;
 if(!C.length){
  let a=0;const P=[];do{P.push(a);a=next[a];}while(a!==0);
  if(P.length!==N)throw Error("cycle");
  for(let i=0;i<N;i++)for(let j=0;j<N;j++)if(S[P[i]][P[j]]!==S[P[(i+1)%N]][P[(j+1)%N]])throw Error("rotation");
  return;
 }
 const O=C.filter(P=>P.length%2);if(O.length!==1)return;
 const P=O[0],m=(P.length-1)/2,V=C.filter(Q=>Q!==P).flatMap(Q=>Q.filter((_,j)=>!(j%2)));
 const tail=V.slice().concat(P[0],P.filter((_,j)=>j%2));
 const start=V.length;
 let R=on(S,tail);
 for(let j=1;j<=m;j++){
  tail[start+j]=P[2*j];const Q=on(S,tail);
  if(!same(Q,switchAt(R,start+j))||!same(switchAt(Q,start+j),R))throw Error("slide");
  R=Q;
 }
}
let checks=0;
for(const n of [1,3,5])for(let h=0;h<1<<(n*(n-1)/2);h++) {
 const S=Array.from({length:n},()=>Array(n).fill(0));let k=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){S[i][j]=(h>>k++&1)?1:-1;S[j][i]=-S[i][j];}
 check(S);checks++;
}
for(let m=1;m<=30;m++)check(make(m+2,m));
if(checks!==1033)throw Error("census");
```
