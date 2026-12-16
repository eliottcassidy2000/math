# Crown budgets through 132 and the hidden K12 in the Witt bank

Continue the [36-row physical crown compiler](https://github.com/eliottcassidy2000/math/blob/4bec76278348ca1f8a25542367cf8a7baa40e766/research/gilbreath-crown-two-witnesses-through-thirty-six.md). A bank of \(m\) cuts with \(d\) witnesses per ordered pair is exactly a \(d\)-diffbounded family of subsets of \([m]\): each mask must differ from each other mask in at least \(d\) coordinates in each direction. This is the fault-tolerant contact-decoder invariant studied by [Chee and Ling, Table 3 and §8.2](https://arxiv.org/abs/0901.4694). In particular the **mixed-weight** capacities for \(d=2\) at \(m=10,11,12\) are \(36,66,132\), respectively. This supplies the previously missing upper bound on the ten-prime mixed-weight capacity and proves the exact next intervals: **11 primes for 37–66 pairs, 12 for 67–132**. These capacities are published; the contribution below is a single nested physical bank and an additional incidence dictionary.

## One bank, three budgets, and an exact K12 dictionary

Take the symmetric conference matrix on \(\{\infty\}\cup\mathbf F_5\); its first-row and first-column off-diagonal entries are 1, and the other off-diagonal entries are \(\chi(i-j)\). Over \(\mathbf F_3\) take words \((u,Cu)\) and keep the distinct supports of weight six. This is the usual extended ternary Golay model. The replay below checks 132 supports, minimum directed distance 2, and 66 supports through the first coordinate. Deleting that common coordinate keeps the directed distance and gives the 11-prime 66-pair bank.

Inside the same 132 supports, the maximum subbanks with **three** directed witnesses have 22 rows. There are exactly **12** such subbanks. They are complement-closed, any two share one complementary support pair, and each pair belongs to exactly two of the twelve subbanks. Shorten any one subbank at a fixed coordinate: one support per complementary pair contains that coordinate, giving 11 rows on 11 primes, again with three witnesses. These counts also attain the corresponding mixed-weight optima in Chee–Ling.

The complete orthogonality dictionary is finer. Identify the 66 complementary support pairs with the **edges of a K12**, assigning a pair to the two 22-row subbanks containing it. Two nonopposite pairs have support-intersection size three (equivalently zero signed dot product) exactly when their K12 edges share an endpoint. Thus the phase graph is \(L(K_{12})\), and its complement is the disjoint-edge graph \(KG(12,2)\). The twelve third-witness budgets are literally its twelve stars, not twelve arbitrary choices of orthogonal rows. Fixing opposite signs before counting makes that assertion independent of the chosen representative of each support pair.

## Why the search covers all 22-row subbanks

Map every weight-six row to its balanced sign vector in dimension eleven and normalize to unit length. At distance at least three in each direction, distinct Gram entries are nonpositive. For a bank of \(s\) such vectors the sum of all off-diagonal entries is at least \(-s\), by positive semidefiniteness applied to the all-ones vector. Because \(x^2\le -x\) on \([-1,0]\), the squared Frobenius norm of the Gram matrix is at most \(2s\), so its rank is at least \(s/2\) by Cauchy–Schwarz. Hence \(s\le22\). Equality forces all off-diagonal entries to be 0 or \(-1\), and each row has precisely one opposite row (there must be exactly \(s\) ordered \(-1\) entries). Thus enumerate only 11-cliques on the 66 pairs; no maximal bank can be missed by this reduction.

Archive bridges: [Petersen deletion seams](https://github.com/eliottcassidy2000/math/blob/ef1b627513fbd9228a67a4105f2ef86400e165f2/research/erdos600-order62-size31-closed-reference-shape-and-matching-cap.md) retain actual shared pairs rather than cardinality, [Golay pair shells](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/clebsch-gewirtz-pair-shell-golay-flag-bridge.md) keep their marked endpoints, and [six-fiber crown monodromy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/six-fiber-crown-twin-hole-pairs.md) separates named coordinates from joint witness multiplicity.

## Standalone replay

```js

const wt=x=>x.toString(2).replace(/0/g,"").length, md=(x,p)=>(x%p+p)%p;
const chi=x=>x===0?0:x===1||x===4?1:-1;
const C=Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>
 i===j?0:!i||!j?1:chi(md(i-j,5))));
const A=new Set(),hist=Array(13).fill(0);
for(let n=0;n<729;n++){
 const u=Array.from({length:6},(_,j)=>Math.floor(n/3**j)%3),
 v=C.map(r=>md(r.reduce((s,a,j)=>s+a*u[j],0),3)),
 h=u.concat(v).reduce((s,x,j)=>s+(x?1<<j:0),0);
 hist[wt(h)]++;if(wt(h)===6)A.add(h);
}
if(A.size!==132||hist[6]!==264||[...A].some(x=>!A.has(4095^x)||
 [...A].some(y=>x!==y&&wt(x&~y)<2)))throw Error("Witt bank");
const B=[...A].filter(x=>x&1), banks=[];
if(B.length!==66)throw Error("shortening");
function go(V,S){
 if(S.length===11){banks.push(S);return;}
 for(let i=0;i<V.length&&V.length-i+S.length>=11;i++){
  const x=V[i];go(V.slice(i+1).filter(y=>wt(x&y)===3),S.concat(x));
 }
}
go(B,[]);
if(banks.length!==12)throw Error("not twelve");
const endpoints=B.map(x=>banks.flatMap((s,i)=>s.includes(x)?[i]:[]));
if(endpoints.some(e=>e.length!==2)||new Set(endpoints.map(String)).size!==66)throw Error("K12");
for(let i=0;i<B.length;i++)for(let j=0;j<i;j++){
 if((wt(B[i]&B[j])===3)!==endpoints[i].some(x=>endpoints[j].includes(x)))throw Error("line graph");
}
console.log({twoWitness: A.size, shortened: B.length, threeWitnessBanks:banks.length, sample:banks[0]});
```

This is an exact result for the disjoint-tile wheel compiler, not for arbitrary prime-gap realizations.

## The twelve stars are not the twelve physical coordinates relabeled

There is no permutation-equivariant identification of physical cut coordinates with the twelve maximum three-witness banks under the support automorphism group. This needs no assumption about the full Mathieu group. Two explicitly verified support automorphisms already suffice. With coordinates numbered \(0,\ldots,11\), their image lists are
\[
(0,2,3,4,5,1,6,8,9,10,11,7),\qquad
(0,1,2,3,5,11,9,6,7,8,4,10).
\]
Both fix physical coordinate 0. In the order of the replay, the induced bank permutations are respectively
\[
(0,1,7,6,8,4,9,3,10,2,11,5),\quad
(11,10,4,5,8,1,7,6,9,2,3,0).
\]
The first fixes only banks 0 and 1, and the second moves both. Any equivariant image of coordinate 0 would have to be fixed by these two automorphisms, impossible.

To check the final two arrays, append this to the replay (a support and its complement are treated as the same pair):

```js

const Ps=[[0,2,3,4,5,1,6,8,9,10,11,7],[0,1,2,3,5,11,9,6,7,8,4,10]];
const sig=S=>S.map(x=>Math.min(x,4095^x)).sort((a,b)=>a-b).join(",");
const K=banks.map(sig);
const L=Ps.map(P=>{
 const image=x=>P.reduce((r,j,i)=>r+(((x>>i)&1)<<j),0);
 if(P[0]!==0||[...A].some(x=>!A.has(image(x))))throw Error("support symmetry");
 return banks.map(S=>K.indexOf(sig(S.map(image))));
});
if(L.some(p=>new Set(p).size!==12||p.includes(-1))||
 L[0].some((x,i)=>x===i&&L[1][i]===i))throw Error("equivariant coordinate");

```

## Classical geometric identification

The dictionary recovers the complementary dodecad of the **binary** Golay code from ternary supports. In [Brouwer, The Witt designs, Golay codes and Mathieu groups, Theorems 5.4–5.5](https://aeb.win.tue.nl/2WF02/Witt.pdf#page=9), take a marked dodecad D. Each complementary pair of hexads of D comes from two octads whose common outside part is one particular duad of the complementary dodecad. For intersecting outside duads, the octads share exactly one outside point, and the corresponding hexads intersect in three by the Hadamard design statement. Conversely, disjoint outside duads force the hexad intersection to be even, by binary Golay self-orthogonality. This proves the line-graph dictionary directly and explains why the two twelve-point sets are natural. The concrete computation above transfers that classical geometry into the actual crown budget and verifies the inequivalent actions in the finite chart without requiring a choice of binary-Golay embedding.

## Reverse compilation: reconstruct the binary Golay space from the witness masks

The dictionary is bidirectional. For each pair of physical coordinates \(i,j\), mark a witness-side edge when its hexad separates \(i,j\). The 36 marked edges form a \(K_{6,6}\) on the twelve witness stars; their bipartition is the reverse complementary hexad. The 66 physical pairs give all 66 distinct reverse partitions; their 132 sides cover each five-set of the witness coordinates exactly once.

Attach to each ternary hexad its two witness stars, producing a binary octad of profile \((6,2)\). Attach to each reverse hexad its physical duad, giving profile \((2,6)\). The 264 resulting octads span a binary space of dimension **12** with weight enumerator
\[
1+759z^8+2576z^{12}+759z^{16}+z^{24}.
\]
Thus the witness incidence really reconstructs an extended binary Golay code, including the octads of profile \((4,4)\) not directly read by the cut tests. This realizes Brouwer's binary dodecad geometry in reverse from the crown bank. The finite certification is the following additional replay:

```js

const Oct=[];
for(let k=0;k<B.length;k++){
 const x=B[k],e=endpoints[k].reduce((m,j)=>m|(1<<j),0);
 Oct.push(x|(e<<12),(x^4095)|(e<<12));
}
const Rev=new Set();
for(let i=0;i<12;i++)for(let j=i+1;j<12;j++){
 const N=Array(12).fill(0);
 for(let k=0;k<B.length;k++)if(((B[k]>>i)^(B[k]>>j))&1){
  const [u,v]=endpoints[k];N[u]|=1<<v;N[v]|=1<<u;
 }
 const x=N[0],y=x^4095,e=(1<<i)|(1<<j);
 if(wt(x)!==6||N.some((m,k)=>m!==((x>>k&1)?y:x)))throw Error("reverse cut");
 Rev.add(x);Rev.add(y);Oct.push(e|(x<<12),e|(y<<12));
}
if(Rev.size!==132||new Set(Oct).size!==264)throw Error("reverse size");
for(let x=0;x<4096;x++)if(wt(x)===5&&[...Rev].filter(y=>(x&y)===x).length!==1)
 throw Error("reverse Witt board");
const P=Array(24).fill(0);
for(let x of Oct)for(let i=23;i>=0;i--)if(x>>i&1){
 if(P[i])x^=P[i];else{P[i]=x;break;}
}
let W=[0];for(const x of P)if(x)W=W.concat(W.map(y=>y^x));
const wh=Array(25).fill(0);for(const x of W)wh[wt(x)]++;
if(W.length!==4096||wh[0]!==1||wh[8]!==759||wh[12]!==2576||
 wh[16]!==759||wh[24]!==1)throw Error("binary Golay");

```
