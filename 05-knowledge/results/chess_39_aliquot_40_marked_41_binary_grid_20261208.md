# The 39-point chess flag inside the marked 27→41 tournament

December 8, 2026. An exact path-count refinement, an \(8\times8\) binary chart, and its aliquot interpretation. This builds on the [39-point chess flag](https://github.com/eliottcassidy2000/math/commit/50ec7725a1b2ddfad3de12d6c58f8e398ab9c521) and [the three-contact 27→41 move](https://github.com/eliottcassidy2000/math/blob/5b9f2ca915c8f40d7c3ce131b59c67e14a4b496f/05-knowledge/results/prime_quartet_27_41_marked_1009_repunit_20261208.md).

## 1. The queen's extra two become a literal two-contact path test

Start with the ordered join \(012\,|\,345\,|\,678\) of three directed triangles, the digits giving each triangle's cyclic order. Reverse 01, 03 and 06. The resulting board has outgoing masks
\[
 (432,509,505,465,480,456,129,256,64).
\]
Label each of its 41 paths by \(x=[2\to4\text{ used}]\) and \(y=[3\to0\text{ used}]\). Then
\[
 \begin{array}{c|c|l}
 (x,y)&\text{paths}&\text{meaning}\\\hline
 (0,0)&27&\text{avoid both}\\
 (1,0)&6&\text{use 24 alone}\\
 (0,1)&6&\text{use 30 alone}\\
 (1,1)&2&124530786,\ 124530867
 \end{array}
\]
Thus deleting either arc leaves 33 paths, deleting both leaves 27, and rejecting **only their simultaneous use** leaves 39. This is the same type of joint readout as the extra coefficient \(2bc\) on the chess queen in the old value polynomial \(1+2b+4c+2bc\): neither contact by itself identifies the two paths. More sharply, among arcs common to those two paths, the pair 24/30 is the unique two-arc probe that isolates them; no single arc does. The 39 is a count with a compatibility filter, not a claim that rejecting a joint event is an ordinary arc edit.

Direct proof of the contact table: all paths start in the remaining first triangle in order 1,2, and the predecessor of 0 is 2, 3 or 6. Predecessor 2 gives six paths, using neither contact. Predecessor 3 gives eight: the two middle-complete paths above use 24, and the remaining six do not. With predecessor 6, using 24 forces the middle prefix before 6 to start at 4. Its only compatible middle patterns are the whole cycle 4,5,3 or the singleton 4 followed after 0 by 5,3; each has three last-triangle prefixes ending at 6, giving six. Thus of the 27 predecessor-6 paths, 21 already avoid both. There is even a named handoff between the old and new 27-slot readings: keep those 21. Match the two middle-prefix types of the other six to the two possible first middle sites 4 and 5 of the predecessor-2 paths, and match last-prefix length 1,2,3 to last-triangle start 6,7,8. This fills the new neither-contact address cube and retains its three ternary choices.

The unmarked **reversal** square misses the effect. Reverse neither, 24, 30 or both: the totals are \(41,91,45,95\), whose mixed difference is zero. Even on paths traversing both unordered contacts, the four counts \(2,11,3,12\) have zero signed mixed difference. So “reverse both and subtract” can see zero even when exactly two physical paths must be kept separately in another reading. This differs from the preceding 63/103/109/163 reversal square, where the mixed difference was 14.

An additional finite check: rewire any *one* apex of the displayed 41-board, keeping all comparisons among the other eight vertices. Among the 9×256 rewires, only four yield 39 paths; the largest overlap with the 41 paths is **eight**, not 39. This rules out a single-apex rewire realizing the puncture by leaving all the selected paths physically in place on that board; it does not forbid other architectures. Exactly 40 cannot be an unfiltered Hamiltonian-path total of any tournament, by [Rédei's theorem](https://arxiv.org/abs/2307.05569).

## 2. Regroup chess before counting; the grid then reads the same addresses

With one color's starting inventory, split the files into two halves of four:

* The queen alone gives one \(3\times3\) block of nine tokens.
* Each rook plus its four same-half pawns gives another nine. On each \(3\times3\) block of nine, place the rook's five tokens on its cross and the pawns on its four corners.
* The four bishops and knights give a triple each. The zero-valued king adds a marked center but no token.

This is a grouping of the *original* values, not a different valuation: \(39=9+9+9+3+3+3+3\). Read the three nine-blocks as the three slices of \(\mathbb F_3^3\); the four minor-piece triples match the two marked 6-families above. One may match queen, left rook, right rook to the three ternary choices of middle-suffix type, then read the other two ternary coordinates within each patch. This respects named fibers, not necessarily actual chess move symmetries.

For the binary board label a cell by two three-bit addresses \(r,c\). Pair their corresponding bits. Encode a ternary letter by \((1,1),(1,0),(0,1)\) for \(0,1,-1\). The affine 27 cells are exactly \(r\mathbin{\mathrm{OR}}c=7\); the entire zero row and column have 15 cells, and meet that set at \((0,7),(7,0)\). This leaves thirteen new cells: two arms of six, plus \((0,0)\).
\[
 39=27+6+6,\quad 40=27+6+6+1,\quad 41=27+6+6+2.
\]
Use the 27 neither-contact paths on the full-support cells, the two 6-families on the two arms, and the two joint paths as two labelled copies of the origin. Each arm uses labels \(1,\ldots,6\), interpreted as a pair of triples. The 41-path version requires a side bit at that cell if we insist on this projection; it is not an ordinary 41-entry subset with the two paths still both at the origin. The standard knight coloring cannot give a tour of the 39 occupied cells: the 27-part has 18 cells of one square color and 9 of the other, and the arms add six of each, leaving 24 versus 15.

## 3. What the projective and aliquot readings keep, and what they lose

The thirteen added cells can be labelled by the infinity plane of \(\mathrm{PG}(3,3)\). At a marked point of \(\mathrm{PG}(2,3)\), four lines contain that point, with three other points apiece. Match the four triples to those lines and the origin to the marked point. This is a chosen labeling. If the affine chart is the displayed ternary encoding, binary transpose swaps the two bits in every pair and acts as negation on \(\mathbb F_3^3\). Its projective extension fixes the entire infinity plane pointwise. But grid transpose swaps all six pairs on the arms. So the projective labeling **cannot** intertwine both motions; the extra mark carries information.

The agreement between the number of cross cells and projective infinity is rare in this construction. With \(d\) pairs of bits, the full-support set is \(3^d\) and the zero-row/column union adds \(2^{d+1}-3\) cells. Ternary projective infinity would add \((3^d-1)/2\). These counts coincide only at \(d=1,3\): test \(1,2,3,4\), and from 4 on the difference \(3^d-2^{d+2}+5>0\) strictly increases.

Write \(\sigma\) for the full divisor sum and \(s(n)=\sigma(n)-n\) for the aliquot sum. The three integers \(39,40,41\) are three stops around the *same* ternary center:
\[
 \sigma(27)=1+3+9+27=40,\qquad s(27)=13,\qquad (3\cdot27+1)/2=\sigma(27)+1=41.
\]
In fact \((3\cdot3^j+1)/2=\sigma(3^j)+1\) for all \(j\ge0\), with no additional halvings needed when \(j\) is odd. Here 40 is the projective count, 13 the infinity count, and its treatment is precisely what distinguishes 39 and 41. Note that 40 is **not** the aliquot sum of 27. For the older aliquot comparison, \(\sigma(20)=\sigma(41)=42\), whereas \(\sigma(40)=90\), \(s(40)=50\) and \(40\to50\to43\to1\). The 90 also measures the translation from the first macro prime quartet (11,13,17,19) to (101,103,107,109); the 50 is a number match with Hoffman–Singleton order, not a graph construction.

**Off-diagonal lift with transpose.** We have \(\sigma(39)=\sigma(3)\sigma(13)=4\cdot14=56\). The 14 boundary paths form two copies of seven directions: give each arm its six labels and give it one of the two origin copies as seventh. Read \(d\) as a nonzero vector of \(\mathbb F_2^3\), and \(s=0,1\) as the arm. The extra factor four is two free binary coordinates \(u\): for each direction \(d\), choose its first nonzero bit, and use \(u\) as the two other bits of a vector \(w\) with zero at that pivot. Then
\[
 (u,d,s)\longmapsto(w+sd,\ w+(s+1)d)
\]
(using binary addition in both coordinates) is a bijection to the 56 off-diagonal cells. It can be read backwards by taking the XOR of row and column to recover \(d\); transpose toggles just \(s\). This is a structural, reversible use of the 56, rather than a claim of Moore adjacency. The two origin paths exchange with each other in this off-diagonal lift.

## JavaScript replay

```js
function H(r){
 const n=r.length,F=(1<<n)-1,t=new Int32Array((F+1)*n);
 for(let i=0;i<n;i++)t[(1<<i)*n+i]=1;
 for(let s=1;s<=F;s++)for(let b=s;b;b&=b-1){
  const i=31-Math.clz32(b&-b),v=t[s*n+i];if(!v)continue;
  for(let z=r[i]&~s;z;z&=z-1){const a=z&-z;t[(s|a)*n+31-Math.clz32(a)]+=v;}
 }
 let h=0;for(let i=0;i<n;i++)h+=t[F*n+i];return h;
}
const add=(x,o)=>[...x.map((b,j)=>b|((o>>j&1?0:1)<<x.length)),o];

function clone(r,k){
 const out=[...r];
 const C=((1<<k)-1)<<8;for(let i=0;i<8;i++)if(!(30>>i&1))out[i]|=C;
 for(let j=0;j<k;j++)out.push(30|(C&~((1<<(9+j))-1)));
 return out;
}
const flip=(r,i,j)=>{r[i]^=1<<j;r[j]^=1<<i;};


const F=[432,509,505,465,480,456,129,256,64], E=[[2,4],[3,0]];
function* paths(r,s="",m=0) {
 if(s.length===r.length){yield s;return;}
 const u=s.length?r[+s.at(-1)]:511;
 for(let i=0;i<9;i++)if((u&~m)>>i&1)yield*paths(r,s+i,m|1<<i);
}
const ok=(b)=>{if(!b)throw Error("certificate failed");};
const P=[...paths(F)], groups=Array.from({length:4},()=>[]);
for(const w of P)groups[(w.includes("24")?1:0)+2*(w.includes("30")?1:0)].push(w);
ok(groups.map(g=>g.length).join()==="27,6,6,2");
ok(groups[3].join()==="124530786,124530867");
const keys=["12","24","45","53","30","86"], check=[];
for(let i=0;i<keys.length;i++)for(let j=i+1;j<keys.length;j++)
 if(P.filter(q=>q.includes(keys[i])&&q.includes(keys[j])).length===2)check.push(keys[i]+keys[j]);
ok(check.join()==="2430"&&keys.every(e=>P.filter(q=>q.includes(e)).length>2));
const total=[],joint=[];
for(let v=0;v<4;v++){
 const r=[...F];for(let i=0;i<2;i++)if(v>>i&1)flip(r,...E[i]);
 const a=[...paths(r)];total.push(a.length);
 joint.push(a.filter(s=>(s.includes("24")||s.includes("42"))&&(s.includes("30")||s.includes("03"))).length);
}
ok(total.join()==="41,91,45,95"&&joint.join()==="2,11,3,12");
let n=0,max=0;
for(let apex=0;apex<9;apex++){
 const old=Array.from({length:9},(_,i)=>i).filter(i=>i!==apex),t=[...F];
 for(let v=0;v<256;v++){
  if(v>0)flip(t,apex,old[31-Math.clz32(v&-v)]);
  if(H(t)!==39)continue;
  n++;max=Math.max(max,[...paths(t)].filter(x=>P.includes(x)).length);
 }
}
ok(n===4&&max===8);
const seen=new Set();
for(let d=1;d<=7;d++){
 const p=d&-d, free=[1,2,4].filter(x=>x!==p);
 for(let u=0;u<4;u++){
  const w=(u&1?free[0]:0)^(u&2?free[1]:0);
  for(let s=0;s<2;s++){
   const i=w^(s?d:0),j=i^d;
   ok(i!==j&&!seen.has(8*i+j));seen.add(8*i+j);
  }
 }
}
ok(seen.size===56);
console.log({repairs:n,maximumOverlap:max,groups:groups.map(g=>g.length),total,joint});
```
