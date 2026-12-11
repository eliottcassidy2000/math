# One isolated switching class recovers the lean Rule 30 snapshot

2026-12-11 · nemenyi · unmarked tournament × finite-state rim certificate

For [Hardy's lean single-seed Rule 30 tournament](https://github.com/eliottcassidy2000/math/commit/741fa64), **one unlabeled switching class at side \(q\ge8\) recovers the core, both ordered wings, and the whole \(q\times q\) matrix.** No birth pairs, nested embeddings, old snapshot, or external labels are needed. Thus every odd isolated class in the tower from 19 vertices onward retains its earlier Rule 30 history even after cut switching. This strengthens the [filtered recovery in the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1796977842307509). The proof uses an exact 16-vertex seed and a four-phase ten-cell left rim. It does not use unproved right or center statistics.

## One balanced partition, with an asymmetric witness

For the proof temporarily name the original parts \(A,B,C\). Switch \(B\) so every outsider beats the core \(C\). On the outside tournament \(H\), the \(A\) indices run backwards, \(a_k\to a_j\) for \(j<k\); \(B\) indices run forwards, \(b_j\to b_k\) for \(j<k\); and \(a_i\to b_j\) iff \(M_{ij}=0\). A partition into two transitive sets is the same as a two-coloring with no monochromatic directed triangle.

At side eight the replay exhausts the \(2^{15}\) assignments with \(a_1\) fixed to color zero, equivalently the small directed-triangle constraint system with pruning. The only assignments in order \(a_1,b_1,a_2,b_2,\ldots,a_8,b_8\) are
\[
0101010101010101,\qquad 0100010101010101 .
\]
So \(a_1,\ldots,a_8\) are monochromatic and \(b_1,b_3,\ldots,b_8\) all have the other color, whether or not \(b_2\) joins them. This seed can be used as an induced subgraph inside every later side; the observer need not identify it.

For every later \(a_i\), some \(1\le j<k\le7\) with \(j,k\ne2\) satisfy \(M_{ij}=0,M_{ik}=1\). Indeed for \(i\ge9\) these seven entries are the left depths 3 through 9 in time \(t=i+1\). The left-depth update from the previous vector \(x\) is \(x'_{d}=x_{d-2}\oplus(x_{d-1}\lor x_{d})\), with negative coordinates zero. From 1000000000 the width-ten prefix enters at time five the cycle
\[
1101111011,\quad1100100001,\quad1101111001,\quad1100100011 .
\]
Each phase has a 0 before a 1 among depths 3 through 9 even when depth 4 is omitted: use \((7,8),(3,9),(7,9),(3,8)\), respectively. Thus \(a_i\to b_j\to b_k\to a_i\) forces \(a_i\) to the seed \(A\) color. This argument needs no information about the later \(B\) vertices. In particular **all \(q\) original \(A\) vertices lie together in every transitive two-coloring**. Balance requires that color class to contain exactly \(A\), so \(\{A,B\}\) is the unique balanced unordered pair.

The roles are not exchangeable. Intrinsically, designate as \(A\) the part that is contained in a larger class of some transitive two-coloring. Indeed \(b_2\) beats all \(a_i\): the seed column is all 1, and left-depth four remains 1 in the displayed cycle. Moving \(b_2\) from \(B\) to \(A\) therefore gives transitive sets \(A\cup\{b_2\}\) and \(B\setminus\{b_2\}\). The other part cannot enlarge, as doing so would split the \(q\) original \(A\) vertices between colors (or put the entire nontransitive \(H\) in one class). Order \(A\) by increasing internal outdegree and \(B\) by increasing internal indegree. Then \(M_{ij}\) is 1 iff \(b_j\to a_i\) in the core-normalized gauge.

## The core is recoverable without a marker

A switching triangle module is a triple that admits a switch making it a directed cycle with every outside vertex having uniform incidence to its three members. This definition is invariant under all cuts, and \(C\) qualifies. For any trial triple, switches on its outside vertices cannot affect whether their comparisons between two members agree, because they flip both comparisons together.

In the normalized gauge, a trial triple containing one vertex of \(C\) and two outsiders fails: the two other core vertices disagree in how they see the included core vertex, but see the outsiders identically. A trial containing two core vertices and one outsider fails: the other core vertex distinguishes those two, whereas a remaining outsider sees them alike. For a trial lying wholly in \(H\), each core vertex requires all three internal switch bits to be the same. Such a triple would consequently have to be an ordinary directed triangle module in \(H\).

No ordinary directed triangle module in \(H\) is possible. It has members of both \(A\) and \(B\); swapping the colors of its three vertices in the original partition is another valid transitive two-coloring. To see this, a directed triangle using two module members and one outside vertex is impossible; one using exactly one module member stays realizable with a member of the same color before the swap, since both colors occur inside and its outside interfaces are identical. The all-inside triangle remains mixed. But the swap splits \(A\), contradicting the seed-and-rim forcing. Thus \(C\) is intrinsic, independently of a filtered embedding.

Once \(C\) has been found, impose the gauge in which every outside vertex beats it. If two representatives both satisfy this condition, any cut relating them has equal switch bits on all vertices, because every outside-to-core arc is fixed. The normalized adjacency is therefore canonical on the unlabeled switching class. This proves the decoder and also gives the unfiltered switching automorphism group on vertices: exactly the three rotations of \(C\), since the ordered wings are intrinsic.

The normalized \(H\) has respectively \(1,3,7,6,13,9,9,1\) balanced two-colorings up to color exchange at sides 1 through 8, so seven is not a generally valid onset for the unique-balanced-partition criterion. This does not claim a sharp smallest side for every possible decoder. The proof is for the actual single seed, not arbitrary rim histories. In particular the isolated stage now also canonically supplies the matrix whose parity is read by the [odd-order quotient Nim statistic](tournament_switching_nim_four_values_and_fast_mixing_20261211.md); the game statistic itself still discards all but one bit.

## The two rim depths distinguish each snapshot from its converse

The isolated switching class is **not self-converse for every side \(q\ge3\)**, a sharp onset (sides 0, 1, 2 are self-converse). For \(q\ge8\), any isomorphism to the converse preserves the two roles because transitive two-colorings, their balance, and their enlargements are unaffected by reversal. It must reverse both internal chain indices. The core gauge of the converse is obtained by switching all outsiders, leaving their induced tournament equal to \(H^{\rm op}\). Hence a self-converse class would require
\[
                M_{ij}=1-M_{q+1-i,q+1-j}.
\]
But \(M_{q-1,q},M_{q-2,q}\) are right depths one and two on the same Rule 30 row, and always equal. In the right-depth update \(x'_d=x_d\oplus(x_{d-1}\lor x_{d-2})\), the two bits both toggle every step since \(x_0=1\), and start equal. The corresponding entries across the antidiagonal reflection are \(M_{2,1}=1\) and \(M_{3,1}=0\), a contradiction. For sides 1 through 7 the replay locates the unique core directly and checks whether \(H\) is isomorphic to its converse by degree-pruned exact enumeration. The side-zero triangle is self-converse directly.

## Replay

The seed replay runs on literal arcs, the rim check verifies the finite state cycle, and the independent core finder checks every trial triple after switching and relabeling stages 8 through 24.

```js
const evolve=row=>Array.from({length:row.length+2},(_,i)=>(row[i-2]??0)^((row[i-1]??0)|(row[i]??0)));
const rowlist=[];let r=[1];for(let t=1;t<=40;t++){r=evolve(r);if(t>=2)rowlist.push(r);}
function matrix(q){const E=[];for(let i=1;i<=q;i++){E.push(rowlist[i-1].slice(3,3+i));for(let j=1;j<i;j++)E[j-1].push(rowlist[i-1][3+i+(j-1)]);}return E;}
function color(M){const q=M.length,n=2*q;function arc(i,j){const a=i>>1,b=j>>1;return (i^j)&1?((i&1)?M[b][a]:1-M[a][b]):(i&1)?+(a<b):+(a>b);}
const C=Array.from({length:n},()=>[]);for(let c=2;c<n;c++)for(let b=1;b<c;b++)for(let a=0;a<b;a++)if(arc(a,b)===arc(b,c)&&arc(b,c)===arc(c,a))C[c].push([a,b]);
const H=[0],R=[];function walk(i){if(i===n){R.push(H.join(''));return;}for(let x=0;x<2;x++)if(!C[i].some(([j,k])=>H[j]===x&&H[k]===x)){H[i]=x;walk(i+1);}}
walk(1);return R;}
const f=x=>x.some((v,i)=>!v&&x.slice(i+1).includes(1));

function forever(width,right){
 let S=Array(width).fill(0);S[0]=1;let t=0;const seen=new Map(),out=[];
 while(!seen.has(S.join(''))){seen.set(S.join(''),t++);out.push(S);
 const b=i=>S[i]??0;S=S.map((_,i)=>right?(b(i)^(b(i-1)|b(i-2))):(b(i-2)^(b(i-1)|b(i))));}
 return [seen.get(S.join('')),out];}
const pred=[1,3,7,6,13,9,9,1];
for(let q=1;q<=8;q++){
 const P=color(matrix(q)), b=P.filter(h=>h.replaceAll('1','').length===q);
 if(b.length!==pred[q-1])throw Error('balance');
 if(q===8&&P.sort().join('/')!=='0100010101010101/0101010101010101')throw Error('seed');
}
const [start,W]=forever(10,false);
if(start!==5||W.length!==9||W.slice(start).some(s=>s[4]!==1||!f(s.slice(3).filter((_,j)=>j!==1))))throw Error('strip');
function normalized(M){
 const q=M.length,n=2*q+3; const wing=(i,j)=>{const a=i>>1,b=j>>1;return (i^j)&1?((i&1)?M[b][a]:1-M[a][b]):(i&1)?+(a<b):+(a>b);};
 return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:i<3&&j<3?+((i+1)%3===j):i<3?0:j<3?1:wing(i-3,j-3)));
}
function cores(G){
 const n=G.length,T=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){
  const I=[a,b,c],o=G.findIndex((_,i)=>!I.includes(i)),s=I.map(i=>1^G[i][o]);
  const internal=(i,j)=>G[I[i]][I[j]]^s[i]^s[j];
  if(internal(0,1)!==internal(1,2)||internal(1,2)!==internal(2,0))continue;
  if(G.every((row,i)=>I.includes(i)||((row[a]^s[0])===(row[b]^s[1])&&(row[a]^s[0])===(row[c]^s[2]))))T.push(I);
 }
 return T;
}
let seed=8881;const rnd=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(let q=8;q<=24;q++){
 const G=normalized(matrix(q)),O=G.map((_,i)=>i),s=O.map(()=>rnd()>>>31);
 for(let i=O.length-1;i>0;i--){const j=rnd()%(i+1);[O[i],O[j]]=[O[j],O[i]];}
 const K=O.map(i=>O.map(j=>G[i][j]^s[i]^s[j]));
 const X=cores(K);
 if(X.length!==1||X[0].some(x=>O[x]>2))throw Error('core');
}
console.log(pred,start,W.slice(start).map(x=>x.join('')));

function anti(H){
 const n=H.length,d=H.map(r=>r.reduce((a,b)=>a+b,0));
 const cand=d.map(s=>Array.from({length:n},(_,i)=>i).filter(j=>d[j]===n-1-s));
 const order=H.map((_,i)=>i).sort((i,j)=>cand[i].length-cand[j].length),p=Array(n).fill(-1),taken=Array(n).fill(false);
 function walk(k){
  if(k===n)return true;const i=order[k];
  for(const j of cand[i])if(!taken[j]&&p.every((y,x)=>y<0||H[i][x]===H[y][j])){
   p[i]=j;taken[j]=true;if(walk(k+1))return true;p[i]=-1;taken[j]=false;
  }return false;
 }return walk(0);
}
const small=[];
for(let q=1;q<=8;q++){
 const M=matrix(q),G=normalized(M),hs=G.slice(3).map(r=>r.slice(3));small.push([q,cores(G).length,anti(hs)]);
}
console.log(small);
for(let q=8;q<=39;q++){const M=matrix(q);if(M[1][0]===M[2][0]||M[q-3][q-1]!==M[q-2][q-1])throw Error('anti witness');}
```
