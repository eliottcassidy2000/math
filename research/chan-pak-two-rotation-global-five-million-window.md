# The first distinguished two-rotation Chan–Pak core, at every ambient order

For prime 11 ≤ p ≤ 9,906,467, suppose a tournament of height H=7p has an order-seven rotation moving **at least two** seven-orbits. Then, after deleting its singleton strong components, the remaining tournament is either a bare mixed pair of seven-orbits or a pair with one fixed vertex seeing the blocks oppositely. The entire list is:

| p | Strong core order | Number of isomorphism classes | Relation under converse |
| ---: | ---: | ---: | --- |
| 2,158,693 | 14 | 2 | exchanged |
| 2,163,467 | 14 | 1 | self-converse |
| 3,513,421 | 14 | 2 | exchanged |
| 3,520,009 | 14 | 2 | exchanged |
| 3,550,843 | 14 | 1 | self-converse |
| 9,777,541 | 15 | 1 | self-converse |

Outside those five heights in the stated range, a board with H=7p is rigid or moves just one seven-orbit. This upgrades the [2,916,837 boundary](https://github.com/eliottcassidy2000/math/blob/830250f00e3892a80460035d9b081d32417e6e05/research/littlewood_two_moved_sevens_first_prime_cofactors_20261213.md) from excluding a first differently seeing fixed vertex by its size to analyzing all such vertices that fit the new height budget. [Kaczynski's five prime endpoints](https://github.com/eliottcassidy2000/math/commit/d72bbf49b2292bc2b9bd80a458663aed708840de) supply the other lane at all five cofactors. The [first distinguished 15-vertex prime](https://github.com/eliottcassidy2000/math/blob/f839694d32f3eaca0422ec0fc06a8f0cdc2aecef/research/chanpak_two_seven_orbit_classes_first_distinguishing_prime_20261213.md) is thus the first at **any ambient order**, not just at order 15. Our bare class counts agree with that independent replay. A lower endpoint at 9,777,541 is not claimed here. It does not resolve other rigid or one-rotation height fibers.

## Reduction to one or two fixed-vertex tests

Put M=69,345,269=7·9,906,467. Mixed edges between moved orbits mean a nonconstant mask of cross directions. A disconnected mixed-orbit graph would allow independent rotations, one per connected component: uniform intercomponent comparisons and incidences to fixed vertices cannot detect them. Because automorphisms act freely on ordered Hamilton paths, this would force 49 | H, impossible. Thus there is a mixed pair. Its induced height is at least 4,698,337 by the [two-block census](https://github.com/eliottcassidy2000/math/blob/ee1bee7f251c31b3a71fa7a061aed876c4866524/research/chan-pak-mixed-seven-orbit-prime-gap.md). If there is a third moving orbit, it has at least 175 paths on its own. The [disjoint-path merge lemma](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf) preserves the vertex order of both paths while merging; then insert any remaining vertices. Restricting back recovers both orders, so the product bound 4,698,337 · 175 > M excludes a third orbit.

A mixed pair U is strong (both blocks are strong and there are arcs both ways between them). The rotation preserves all strong components in their linear order. The component containing U therefore has height divisible by 7 and larger than 7, hence height 7p. Heights multiply over the ordered strong components, so all others are singletons. Strip them.

If all fixed vertices see U uniformly, U is a module. If the remaining strong tournament has anything outside U, the strong quotient after contraction has a directed triangle containing the contracted slot. The induced lift of that triangle has at least 3H(U) uninterrupted paths and at least another 13H(U) paths with two visits to U: cut each Hamilton path of U at any internal gap and put both triangle singleton vertices in between, in the unique forward order. Restriction and the placed gap make these injections. Thus such an enlargement exceeds M. In this case the strong core must be U.

Otherwise choose a fixed vertex v seeing the two orbits oppositely, and put V=U∪{v}. Every fixed vertex sees each rotation orbit uniformly. The following exhaustive replay finds 64 normalized entries for V with H(V)≤M. Only two entries have prime H(V)/7, both at 9,777,541. A second fixed vertex seeing V nonuniformly can choose any of six nonconstant triples of directions to the two orbits and v. Over these 384 tests the minimum induced height is exactly M, attained by the replay. This is also the global minimum for the local 16-vertex pattern: an induced 15-vertex chart already above M cannot yield a lower extension. At equality the cofactor is 9,906,467=19·521,393, not prime. Thus for any prime in the range, no such second attachment occurs. Thus any further fixed vertices see V uniformly, so V is a module. It is strong; if its quotient is larger than one vertex the same triangle lift gives at least 17H(V)>M. Hence the strong core must be V. In the two prime entries both blocks are carousels in the same direction; the seam is one forward matching or the complement of one forward matching, and the marked directions are opposite between the cases. Block exchange and relative translation identify the two. Full converse followed by reversal of both cyclic coordinate systems also takes one case to the other, giving a single self-converse class. Thus adding fixed vertices cannot rescue a distinguished board at a lower prime.

## Canonical core class calculation

In a bare pair at any listed height, the simultaneous rotation is present and the automorphism group has order exactly seven (it divides 7p, and p>14). Every isomorphism normalizes this cyclic action after identifying the two descriptions. In coordinates mod 7 it consists of independent origin shifts, a common nonzero multiplier, and optionally an exchange of the two orbits. On the cross-mask S the exchange replaces S with −(F₇∖S). A full converse negates all arcs, so it negates both internal step sets and complements S without exchanging the labels. Canonicalization under precisely those operations gives the table. Distinct normalized raw entries from the path-count replay need not be distinct isomorphism classes.

## Exact replay

The first block is normalized up to scaling to carousel or Paley, and independent origins reduce the cross-mask to a binary necklace. These reductions cover all possibilities but need not be disjoint. The subset recurrence counts directed paths by exact visited set and last vertex; every intermediate count is at most 16!, safely below 2^53. The marked tests retain all 15-vertex charts at or below the candidate minimum; induced monotonicity handles every discarded chart. The minimum is for the specific pattern of a mixed pair, a distinguishing fixed vertex, and one further fixed vertex with nonuniform incidence to their union.

```js

const rotor=(step)=>step.reduce((r,d)=>r|1<<d,0);
const W=Array.from({length:8},(_,i)=>[1,2,3].map((x,k)=>i>>k&1?x:7-x));
const isneck=s=>Array.from({length:7},(_,j)=>((s<<j)|(s>>(7-j)))&127).every(x=>x>=s);
const data=[];
function board(a,b,s){
 const rows=Array(14).fill(0);
 for(let i=0;i<7;i++)for(let j=0;j<7;j++){
  const d=(j-i+7)%7;
  if(a.includes(d))rows[i]|=1<<j;
  if(b.includes(d))rows[i+7]|=1<<(j+7);
  if(s>>d&1)rows[i]|=1<<(j+7);else rows[j+7]|=1<<i;
 }
 return rows;
}
function ext(rows,w){
 const n=rows.length, U=rows.slice(); for(let j=0;j<n;j++)if(!(w>>j&1))U[j]|=1<<n;
 return U.concat([w]);
}
function count(A){
 const n=A.length,S=1<<n,d=new Float64Array(S*n);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<S;m++)for(let l=m;l;l&=l-1){
  const u=l&-l, x=31-Math.clz32(u), c=d[m*n+x];
  if(c)for(let a=A[x]&~m;a;a&=a-1){let b=a&-a;d[(m|b)*n+31-Math.clz32(b)]+=c;}
 }
 return d.slice((S-1)*n).reduce((a,b)=>a+b,0);
}
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};

const powers=W;
function normal({a,b,s}) {
 const mod=x=>(x%7+7)%7;
 const word=z=>Array.from({length:7},(_,i)=>i).filter(i=>z>>i&1);const S=word(s);
 const other=word(127^s).map(x=>mod(-x));
 let ans=null;
 for(const [A,B,C] of [[powers[a],powers[b],S],[powers[b],powers[a],other]])for(let k=1;k<7;k++)for(let t=0;t<7;t++){
  let seq=[A.map(x=>mod(k*x)),B.map(x=>mod(k*x)),C.map(x=>mod(k*x+t))].map(a=>a.reduce((s,x)=>s|1<<x,0));
  let n=((seq[0]*128)+seq[1])*128+seq[2];if(ans===null||n<ans)ans=n;
 }
 return ans;
}
const cap=69345269, inventory=new Map(), converse=new Map();
let bare=0, marked=0, extra=0, minBare=Infinity,minMarked=Infinity,minExtra=Infinity;
const markedPrime=[];
for(const a of [0,3])for(let b=0;b<8;b++)for(let m=1;m<127;m++)if(isneck(m)){
 const A=board(W[a],W[b],m),h=count(A);
 bare++;minBare=Math.min(minBare,h);
 if(h<=cap&&h%7===0&&prime(h/7)){
  const k=normal({a,b,s:m});
  if(!inventory.has(h/7))inventory.set(h/7,new Set());
  inventory.get(h/7).add(k);
  converse.set(k,normal({a:a^7,b:b^7,s:m^127}));
 }
 for(const w of [127,127<<7]){
  const U=ext(A,w),v=count(U);
  minMarked=Math.min(minMarked,v);
  if(v>cap)continue;marked++;
  if(v%7!==0)throw Error('bad rotation');
  if(prime(v/7))markedPrime.push([a,b,m,w,v/7]);
  for(let bits=1;bits<7;bits++){
   const w2=(bits&1?127:0)+(bits&2?127<<7:0)+(bits&4?1<<14:0);
   const z=count(ext(U,w2));extra++;minExtra=Math.min(minExtra,z);
  }
 }
}
const R=[...inventory].sort((x,y)=>x[0]-y[0]).map(([p,S])=>[p,S.size,[...S].filter(k=>converse.get(k)===k).length]);
if(JSON.stringify(markedPrime)!=='[[0,0,1,16256,9777541],[0,0,63,127,9777541]]')throw Error('marked prime census');
if(bare!==288||marked!==64||extra!==384||minBare!==4698337||minMarked!==20417859||minExtra!==69345269||
 JSON.stringify(R)!=='[[2158693,2,0],[2163467,1,1],[3513421,2,0],[3520009,2,0],[3550843,1,1]]')throw Error('census');
console.log({R,bare,marked,extra,minBare,minMarked,minExtra,markedPrime});

```
