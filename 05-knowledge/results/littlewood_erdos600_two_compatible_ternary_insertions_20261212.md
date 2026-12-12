# Two compatible insertion matchings in every connected ternary 81-point cover

**Theorem in the affine-polar cover family.** Every connected triangle-preserving ternary cover of the 81-point affine-polar base admits at least \(2N/81\) added edges at book cap two, with no deletions. The same holds for a connected cover with a cyclic three-block quotient. Here \(N\) is the lifted order. This doubles the \(N/81\) consequence of [the just-completed arbitrary ternary escape theorem](https://github.com/eliottcassidy2000/each-problem/blob/0ea70234861872919c19135210ebcc7216df6467/erdos-600/arbitrary-ternary-cover-cap-two-escape.md). It does not settle Erdős #600 or imply that unrestricted extremizers are covers. An [independent replay](https://github.com/eliottcassidy2000/math/blob/36a0464d3de2d32f1ec3c5dcb4efae7a29a80849/research/replays/erdos600-ternary-quadratic-projective-lift.mjs) checks the qualitative input using the corrected 13 projective quadratic candidates rather than the initial intermediate tally of ten; the present packing calculation does not depend on that tally.

## 1. Extract a commuting nonzero eligibility defect

Use \(V=\mathbb F_3^4\), \(Q(a,b,c,d)=ab+c^2+d^2\), \(A\) the adjacency matrix for nonzero singular differences. Let \(T=A+I\); the base strongly regular parameters give \(T^2=0\) over \(\mathbb F_3\). This follows as well from a square calculation at the three types of base pair: the diagonal, edges and nonedges contribute respectively 21, 3 and 6 closed-neighborhood intersections. Let \(S\) be the antisymmetric scalar-voltage matrix on the old edges, zero elsewhere, and \(W=S^{\circ 2}\) its entrywise square.

Put \(D=ST+TS\). On a nonedge \((x,y)\) this is the sum of the six length-two route returns. Flatness on the unique triangle over an old edge makes its route sum equal to \(S_{xy}\), which cancels the added \(2S_{xy}\). The diagonal is zero by antisymmetry. Thus \(D\) is an antisymmetric matrix supported on the base nonedges and \(DT=TD\) because \(T^2=0\). If \(D\ne0\), take this as the defect.

Otherwise let \(M=WT+TW-S^2\). On a nonedge it is the sum of the squares of its route returns, since the factor 2 in the square expansion is \(-1\) in this field. Flatness gives zero on edges after adding \(2W_{xy}\), and its diagonal is \(3\sum_z W_{xz}=0\). It is symmetric and commutes with \(T\): the \(W\)-part commutes using \(T^2=0\), and \(S^2T=TS^2\) because \(ST+TS=0\). If also \(M=0\), every nonedge has return counts all divisible by three, by the three-value moment test. The cited ternary escape theorem excludes this in a connected cover.

We now have a nonzero symmetric or antisymmetric matrix \(B\) supported on nonedges, commuting with \(T\), and with every supported unordered pair eligible: its nonzero moment precludes all return counts being multiples of three. An eligible pair supports one full deck matching with one or two old witnesses at each new edge.

## 2. Two insertable base pairs are compatible when there is no double charge

For unordered base nonedges \(e=(e_0,e_1)\), \(f=(f_0,f_1)\), call them compatible if their endpoints are disjoint and there are no indices \(i,j\in\{0,1\}\) for which all three base adjacencies
\[
e_i\sim f_j,\qquad e_{1-i}\sim f_j,\qquad e_i\sim f_{1-j}
\]
hold. This excludes the only way an old edge could receive an additional page from **both** inserted deck matchings. An old edge by itself receives at most one page from a given matching (its participating endpoint has a unique new partner, and the two fibers of one chosen base pair are nonadjacent). The combined inserted edges are still a matching, so no triangle contains two such edges. Hence any compatible pair of eligible base pairs contributes \(2N/81\) edges at cap two.

## 3. A small exact exclusion of isolated eligible pairs

Fix a pair \(e\) in the defect support. If no other supported pair is compatible with it, the support of \(B\) is restricted to the 290 base nonedges incompatible with \(e\), including \(e\) itself. Impose the linear equations \(BT=TB\) on this restricted support, either symmetric or antisymmetric. The rank is **290 in both cases**, for each of the two possible values of \(Q(e_1-e_0)\). Thus even one supported pair must have a compatible partner in the same defect support.

Only two anchors need be tested. Translate the first vertex to zero. Isometries of \(Q\) are transitive on vectors of a fixed nonzero norm: for equal-norm \(v,w\), if \(v-w\) has nonzero norm, reflection in \(v-w\) sends \(v\) to \(w\); otherwise \(v+w\) has nonzero norm and reflection in \(v+w\), followed by global negation, does the job. This preserves adjacency and the compatibility relation. If the cover has a cyclic three-block quotient, find the two compatible pairs in the quotient. For each eligible quotient offset choose one of its one or two old base routes; composing the two fiber bijections along that route lifts the selected quotient matching to a full matching on the original fibers. Every lifted new edge then has at least one witness, and has at most two because its witnesses project to the one or two old routes of that quotient offset. Compatibility uses only the base graph, so the same simultaneous insertion is valid upstairs. This uses the [cyclic quotient lifting argument](https://github.com/eliottcassidy2000/math/blob/1b942011d58742d6f87d16c0fc96583f4f8b5d34/research/erdos600_permutation_quotients_and_S3_20261212.md), and needs neither abelian deck nor regularity upstairs.

## Exact rank replay

The replay uses row elimination in \(\mathbb F_3\), with one variable per allowed unordered nonedge. The matrix equation is checked at every ordered base pair. It checks the four rows \((Q,\text{symmetry})=(1,+),(1,-),(2,+),(2,-)\), each with rank 290.

```js
function checkPair(type,sym){
const mod=x=>(x%3+3)%3, V=Array.from({length:81},(_,i)=>[0,1,2,3].map(j=>Math.floor(i/3**j)%3)), Q=([a,b,c,d])=>mod(a*b+c*c+d*d), D=(i,j)=>Q(V[i].map((x,k)=>x-V[j][k])), G=V.map((_,i)=>V.map((_,j)=>i!==j&&D(i,j)===0)), pairs=V.flatMap((_,i)=>V.map((_,j)=>[i,j]).filter(([i,j])=>i<j&&!G[i][j]));const anchor=pairs.find(([x,y])=>x===0&&D(x,y)===type);
function compat(e,f){if(new Set([...e,...f]).size<4)return false;for(let a=0;a<2;a++)for(let b=0;b<2;b++)if(G[e[a]][f[b]]&&G[e[1-a]][f[b]]&&G[e[a]][f[1-b]])return false;return true}
const cand=pairs.filter(p=>!compat(anchor,p));const H=V.map(()=>new Map());for(let i=0;i<cand.length;i++){let [a,b]=cand[i];H[a].set(b,[i,1]);H[b].set(a,[i,sym?1:2]);}
const nn=V.map((_,i)=>V.map((_,j)=>j).filter(j=>j===i||G[i][j])), bits=cand.map((_,i)=>1n<<BigInt(i)),piv=new Map();
const plus=([a,b],[c,d])=>[((~(a|b))&c)|(a&(~(c|d)))|(b&d),((~(a|b))&d)|(b&(~(c|d)))|(a&c)];
function push(z){while(z[0]||z[1]){const a=z[0]|z[1],v=a&-a,w=piv.get(v);if(z[1]&v)z=[z[1],z[0]];if(w)z=plus(z,[w[1],w[0]]);else{piv.set(v,z);break}}}
for(let x=0;x<81;x++)for(let y=0;y<81;y++){let row=[0n,0n];const add=(l,r,neg)=>{const p=H[l].get(r);if(!p)return;let [i,s]=p;if(neg)s=3-s;row=plus(row,s===1?[bits[i],0n]:[0n,bits[i]]);};for(const n of nn[x])add(n,y,false);for(const n of nn[y])add(x,n,true);push(row)}
let row=[bits[cand.findIndex(p=>p.toString()===anchor.toString())],0n];while(row[0]||row[1]){const b=(row[0]|row[1])&-(row[0]|row[1]),p=piv.get(b);if(!p)break;if(row[1]&b)row=[row[1],row[0]];row=plus(row,[p[1],p[0]])}
return {type,sym,anchor,variables:cand.length,rank:piv.size,anchorForced:!row[0]&&!row[1]};
}
for(let q=1;q<=2;q++)for(const sign of [true,false]){
  const r=checkPair(q,sign);
  if(r.variables!==290||r.rank!==290)throw Error(JSON.stringify(r));
  console.log(r);
}
```

## Addendum: the same two-match guarantee for large arbitrary abelian decks

The [integral cycle-lattice argument for large abelian decks](https://github.com/eliottcassidy2000/math/blob/e99e8fd7e295a02bf8681f585e1480db31533bf9/research/erdos600_large_abelian_voltage_covers_escape_20261212.md) extends with **the same numerical threshold**. Every connected triangle-preserving abelian cover with deck order greater than \(2^{660}/3^{183}\) admits two simultaneous full matchings, hence at least \(2N/81\) insertions, regardless of whether its deck has an order-three quotient.

Suppose no two eligible base pairs are compatible. If there is an eligible pair, choose it as \(e\); otherwise choose any base nonedge for \(e\). Every pair compatible with \(e\) is ineligible. On each of those compatible gaps the six full-deck returns can be partitioned into two triples such that each triple shares its return value, because all nonempty return classes have size at least three. In the integral cycle lattice \(C\), impose the 270 triangle relations and the differences of routes within those triples, **only on the gaps compatible with \(e\)**. They map to zero in the actual abelian deck.

If these relations did not span \(C\bmod 3\), they would yield a nontrivial scalar ternary voltage class annihilating the imposed relations. The induced connected ternary cover would have no eligible gap compatible with \(e\), since there the returns still occur in groups of three. But either its first-moment defect is a nonzero commuting antisymmetric matrix supported in the conflict neighborhood of \(e\), or its second-moment defect is a nonzero commuting symmetric matrix supported there. Both possibilities were excluded by the rank-290 calculation. If both vanish, the corrected full ternary theorem forces the voltage to be gauge-trivial. Thus the original integral relations span mod 3 even though they omit every conflicting gap.

Choose a mod-three basis including all 270 edge-disjoint triangle rows, supplemented by 460 available gap rows. Exactly as in the integral proof above, each projected gap row has norm \(\sqrt{8/3}\), and the cycle lattice has covolume \(2^{30}3^{88}\). The resulting integral quotient has index at most \(2^{660}/3^{183}\); the actual deck is a quotient of it. This contradicts the assumed deck size. This is a finite trap bound on the fixed base and not a structure theorem for arbitrary extremizers.
