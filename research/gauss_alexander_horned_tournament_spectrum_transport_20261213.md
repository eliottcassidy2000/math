# Alexander's horned sphere: what tournament spectra forget and what five labels recover

**Two statements.** First, any finite simplicial complex can be read from the cyclic triangles through one marked vertex of a tournament whose full cut tower, and entire distribution of cyclic-triangle counts over same-shore orientations, are independent of that complex. Second, for Alexander's horned exterior, every solvable transport quotient misses the linking loop, but a recursively compatible transport on five labels sees it. Five is also the minimum number of nonidentity transport *states* in a closed recursive A5 labeling. These are different minimums, proved separately below.

## 1. A marked star with a freely chosen topology

Let M be any binary r-by-s matrix. If it is vertex-by-facet incidence of a simplicial complex K, then a set of rows is a face of K exactly when they have a common 1-column. This is the row complex of the relation (the [Dowker construction](https://doi.org/10.1007/s00009-022-02213-0)). Rows or columns can be padded by zeros to compare different complexes, with zero rows contributing no vertices.

Create a marked apex a and row and column shores. Orient a→row, column→a, and row→column exactly when its matrix entry is 1. Thus a triangle containing a is cyclic exactly at a 1-entry. Fill the two shores internally in any manner.

To keep the entire cut record fixed, use the doubled matrix
```
        M     1−M
       1−M     M
```
and retain the original block as the marked read. Every doubled row has s ones and every doubled column has r ones. The outdegrees are therefore:

* apex: 2r;
* row: internal outdegree + s;
* column: internal outdegree + r + 1.

In particular, for a fixed completion of the shores all outdegrees agree label by label for every payload M. A cut on S has size sum of the outdegrees on S minus binom(|S|,2). This makes all labeled cuts and hence all robust reachability thresholds agree exactly, in the sense of [the archived blue/black robust topology spectrum](https://github.com/eliottcassidy2000/math/commit/c1eb9f175b7dd3ad74368eef60ea5074c58e9883). The statement concerns the topology tower of the entire board, not the towers of arbitrary induced subboards. The marked complex is not claimed to be the unmarked tournament's path homology.

## 2. Exact transitive-to-intransitive allocation

For an arbitrary row-column matrix before doubling, write S_i for the set of 1-columns in row i. If the row arc is i→j, its mixed triangle count is |S_j \\ S_i|. The preferred direction is from larger row degree to smaller row degree. For a column arc k→l, with column 1-sets B_k,B_l, the cost is |B_k \\ B_l|, so the preference runs from smaller column degree to larger column degree. Both preferences can be attained simultaneously by transitive orders inside the shores. Thus the minimum cyclic budget is the number of ones plus the sum of the two-direction minima on all same-shore pairs. Ties cost neither extra nor less. For any completion the excess over that budget is the two internal triangle counts plus degree penalties on the arcs that go against the respective orders.

After doubling, all degree penalties on same-shore arcs vanish. The exact full count is therefore
```
C3(T) = rs(r+s+2) + C3(row shore) + C3(column shore).
```
Proof: 2rs triangles pass through a. Row-row-column triangles contribute s·binom(2r,2)−2s·binom(r,2)=sr², by summing intersections through columns; the opposite type contributes rs². This formula shows that the *entire multiset* of counts over labeled completions is independent of M, not just the minimum or maximum. Transitive internal shores achieve the baseline; nearly regular shores give the maximum internal contributions. The marked data can therefore change topology without shifting the global spectrum even by one.

## 3. Alexander's actual complement and the missing transition word

In [Alexander's 1924 construction](https://doi.org/10.1073/pnas.10.1.8), the limiting boundary is intrinsically a sphere, yet the exterior is not simply connected. The relevant direct system uses the exteriors of nested **handled neighborhoods** of the horned ball, not simply the exteriors of separate tame finite boundary approximations. [Hatcher, Example 2B.2](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf#page=179) computes its groups as free groups with 2^n generators and transition
```
x_w -> [x_(w0),x_(w1)],        [u,v]=uvu^(-1)v^(-1).
```
The transitions are injective (the child pairs use disjoint free factors), and the root has reduced word length exactly 4^n at depth n, since each split uses four blocks and neighboring child alphabets do not cancel. Yet every induced H1 transition is zero. Compare the very same bouquets with constant bonding maps: their degree-one homology diagrams, including the transition maps, are identical, but the root dies at the first step. The two telescopes have different fundamental groups. The constant system is a control, not a claim that its bouquets are the actual tame-sphere neighborhood exteriors.

The incidence construction can use identical finite tournament boards for those two models, since the stage bouquets are identical. What must then be added is the actual transition word, not another scalar at each stage. This is the precise analogy with marked charts and the failure of replacing an overlap by its abelian data, not a claim that a finite tournament is itself a wild embedded sphere.

## 4. A sharp five-label transport

The direct-limit group from Section 3 is perfect: each generator is itself a commutator at the next stage. Therefore every homomorphism into a solvable group is trivial. In particular transport on at most four permutation labels cannot detect the root, since the corresponding symmetric groups are solvable.

By contrast the following explicit five permutations in A5 form a closed set of nonidentity commutator states (zero-based one-line notation):
```
A = [0,1,3,4,2]   B = [0,1,4,2,3]   C = [0,2,3,1,4]
D = [2,0,4,1,3]   E = [2,4,3,1,0]
A=[C,E], B=[E,C], C=[A,D], D=[B,D], E=[C,D].
```
Start the root at A and replace every state by its two listed states. This assigns permutations to arbitrarily deep horns and respects every transport relation; the root stays nonidentity. The transport is external, not an action of A5 by automorphisms of the tournament. A finite tournament has no nonidentity involutive automorphism, because any swapped pair would have its arc reversed. Thus no finite tournament's automorphism group can contain A5.

There are also no recursive nontrivial A5 labelings using fewer than these **five state values**, regardless of whether children are chosen deterministically or separately at each node. Indeed if a label is nontrivial then neither child can be identity, so its subtree uses only a nonempty set of nonidentity labels closed under supplying a commutator for each of its members. The second exact replay checks every set of sizes 1–4 (59, 1711, 32509 and 455126 sets) and finds none. The displayed table attains size five. Separately, the first replay verifies all 60 A5 elements are commutators by a 60-by-60 enumeration, so any prescribed root value can be extended to all levels, even if not all roots share the displayed five-state set.

## Replays

The first script checks 65,536 doubled boards and all 60 permutation values. The second enumerates small state palettes and returns a five-state witness.

```js
"use strict";
function A(z){if(!z)throw Error("assert")}
const pair=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat();
function make(M,s1,s2){
 const r=M.length,s=M[0].length,U=2*r,V=2*s,n=U+V+1;
 const T=Array.from({length:n},()=>new Uint8Array(n));const put=(x,y,f)=>{T[x][y]=f;T[y][x]=1-f};
 for(let i=0;i<U;i++)put(0,1+i,1);for(let j=0;j<V;j++)put(0,1+U+j,0);
 for(let i=0;i<U;i++)for(let j=0;j<V;j++)put(1+i,1+U+j,M[i%r][j%s]^Number((i<r)!==(j<s)));
 pair(U).forEach(([a,b],k)=>put(1+a,1+b,(s1>>k)&1));
 pair(V).forEach(([a,b],k)=>put(1+U+a,1+U+b,(s2>>k)&1));
 return T;
}
function stats(T){const d=T.map(row=>row.reduce((s,a)=>s+a,0));let c=0;for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++)for(let k=j+1;k<T.length;k++)c+=Number(T[i][j]===T[j][k]&&T[j][k]===T[k][i]);return {d,c}}
function sub(n,b){const T=Array.from({length:n},()=>new Uint8Array(n));pair(n).forEach(([i,j],k)=>{T[i][j]=(b>>k)&1;T[j][i]=1-T[i][j]});return stats(T).c}
let cases=0;const B=pair(4).length;
for(let m=0;m<16;m++){
 const M=[[m&1,m>>1&1],[m>>2&1,m>>3&1]];
 for(let i=0;i<1<<B;i++)for(let j=0;j<1<<B;j++){
  const T=make(M,i,j),S=stats(T),O=stats(make([[0,0],[0,0]],i,j));
  A(S.c===24+sub(4,i)+sub(4,j)&&S.c===O.c&&String(S.d)===String(O.d));
  for(let x=0;x<2;x++)for(let y=0;y<2;y++)A(T[0][1+x]&&T[5+y][0]&&T[1+x][5+y]===M[x][y]);
  cases++;
 }}
function perms(L){return L.length===0?[[]]:L.flatMap((a,i)=>perms(L.filter((_,j)=>i!==j)).map(b=>[a,...b]))}
const G=perms([0,1,2,3,4]).filter(P=>pair(5).reduce((s,[i,j])=>s+(P[i]>P[j]),0)%2===0);
const m=(a,b)=>b.map(x=>a[x]),inv=a=>a.map((_,i)=>a.indexOf(i)),comm=(a,b)=>m(m(a,b),m(inv(a),inv(b)));
const R=new Map();for(const a of G)for(const b of G){const x=comm(a,b);R.set(String(x),[a,b])}
A(G.length===60&&R.size===60);
const root=[1,2,0,3,4],W=R.get(String(root));A(String(comm(...W))===String(root));console.log({cases,A5:G.length,commutators:R.size,root,oneSplit:W});
```

```js
function perms(L){return L.length===0?[[]]:L.flatMap((a,i)=>perms(L.filter((_,j)=>i!==j)).map(b=>[a,...b]))}
const G=perms([0,1,2,3,4]).filter(P=>P.reduce((s,a,i)=>s+P.slice(i+1).filter(b=>b<a).length,0)%2===0);
const key=x=>x.join(""),I=new Map(G.map((x,i)=>[key(x),i])),id=I.get("01234");const m=(a,b)=>b.map(x=>a[x]),inv=a=>a.map((_,i)=>a.indexOf(i));
const C=G.map(a=>G.map(b=>I.get(key(m(m(a,b),m(inv(a),inv(b)))))));
const S=[];let visits=0;
function check(){visits++;return S.some(a=>a!==id)&&S.every(a=>S.some(x=>S.some(y=>C[x][y]===a)))}
function go(k,i){if(!k)return check();for(let j=i;j<=60-k;j++){if(j===id)continue;S.push(j);if(go(k-1,j+1))return true;S.pop()}return false}
for(let n=1;n<=6;n++){visits=0;if(go(n,0)){console.log({n,visits,set:S.map(i=>G[i]),closures:S.map(a=>S.flatMap(x=>S.filter(y=>C[x][y]===a).map(y=>[x,y])).slice(0,1).map(([x,y])=>[G[x],G[y]]))});break}console.log({n,visits})}
```

## Optional exact orbit census

Among the five-state nonidentity palettes in A5 there are 924 labeled choices, in nine orbits under simultaneous conjugation by S5. The orbit sizes are 24, 60, and seven of size 120. Counting ordered child pairs independently at each state, 480 palettes admit one exact transition table, 300 admit two, 120 admit eight, and 24 admit 32. These are counts of finite recursive transport rules, not embeddings of spheres up to isotopy.

```js
function perms(L){return L.length===0?[[]]:L.flatMap((a,i)=>perms(L.filter((_,j)=>i!==j)).map(b=>[a,...b]))}
const G=perms([0,1,2,3,4]).filter(P=>P.reduce((s,a,i)=>s+P.slice(i+1).filter(b=>b<a).length,0)%2===0);
const key=x=>x.join(""),I=new Map(G.map((x,i)=>[key(x),i])),id=I.get("01234");const m=(a,b)=>b.map(x=>a[x]),inv=a=>a.map((_,i)=>a.indexOf(i));
const C=G.map(a=>G.map(b=>I.get(key(m(m(a,b),m(inv(a),inv(b)))))));

const S=[],which=new Set(), hist={};let nValid=0,sets=[];
function good(S){let score=0;const D=Array(5).fill(0);for(let i=0;i<5;i++)for(let j=0;j<5;j++)if(i!==j){const t=S.indexOf(C[S[i]][S[j]]);if(t>=0)D[t]++}
 return D.every(x=>x>0)?D.reduce((x,y)=>x*y,1):0;
}
function test(k,i){if(!k){const ways=good(S);if(ways){nValid++;hist[ways]=(hist[ways]||0)+1;sets.push([...S]);}return;}
for(let j=i;j<=60-k;j++){if(j===id)continue;S.push(j);test(k-1,j+1);S.pop();}
}test(5,0);
const gs=perms([0,1,2,3,4]),keys=new Set(sets.map(S=>S.join(",")));let orb={};
for(const S of sets){if(!keys.has(S.join(",")))continue;const O=new Set(gs.map(g=>S.map(i=>I.get(key(m(m(g,G[i]),inv(g))))).sort((a,b)=>a-b).join(",")));orb[O.size]=(orb[O.size]||0)+1;for(const x of O)keys.delete(x)}
console.log({nValid,hist,orb});
```
