# Sharp affine collision bounds on conflict graphs: the odd-parity blocks

An affine family of independent sets forces repeated additive sums, for *any* weights on the vertices. The independence-number bound \(2^{2k-\alpha(G)}\) from the conflict-graph guard is sharp at high rates, but only for one rigid family of binary codes. The obstructions are disjoint **odd parity checks**. The first three rates just below that sharp range force a further factor of two, and that factor is attained.

The [one-relation guard calculation](https://github.com/eliottcassidy2000/math/commit/c0c05d88f4e21ef0d550870c621d2a10c672925b) is the single-block case; the proof below determines exactly when several checks can coexist at equality. The [weighted-cut bound](https://github.com/eliottcassidy2000/math/commit/2b0b0f02791210c83e61082df5d340e7de5fd4f0) addresses lower rates where this exact high-rate result does not apply.

This complements the [digit-cut work on Erdős #40](https://github.com/eliottcassidy2000/math/commit/4af71c66f9b0832e502c1e9a823a027232e064a6). It is a finite theorem on affine families, not a result for arbitrary large integer sets. The graph may in particular be a unit-distance conflict graph, but this does not improve a chromatic-number bound.

## 1. From a conflict graph to an exact collision exponent

Let \(S\subset\mathbb F_2^{V(G)}\) be an affine \(k\)-flat all of whose words indicate independent sets, with \(k\ge1\). A variable bit is a nonconstant affine function of the \(k\) message bits. If two variable bits are adjacent in \(G\), either their linear forms differ, so they realize all four pairs, or their linear forms agree. The only legal case is that they are complements. Thus every component of the graph on variable vertices has a single binary choice, propagated by complementing across its edges. The number \(r\) of components is at most \(a=\alpha(G)\), since one vertex from each is an independent set.

Keeping one representative from each component gives an affine translate of an active binary \([r,k]\) code \(C\); active means that no coordinate vanishes identically in \(C\). Each discarded vertex bit is fixed or is a retained bit or its complement. Therefore two ordered pairs of original words have the same **coordinatewise integer sum** exactly when the pairs of shortened words do. For an additive numerical weight on the vertices, equal coordinate sums imply equal numerical sums. If all possible coordinate sums are encoded injectively, as with distinct base-3 place values, there are no other collisions.

For \(w\in C\), put \(C[w]=\{v\in C:\operatorname{supp}v\subseteq\operatorname{supp}w\}\) and
\[
 B(C)=\max_{w\in C}\dim C[w].
\]
The largest ordered multiplicity of a coordinate sum is **exactly** \(2^{B(C)}\). The sum reveals the XOR \(w\), because its digit equals 1 exactly where the two bits differ. Outside \(\operatorname{supp}w\) it fixes the first word's bits. For any feasible sum the choices for that word form a coset of \(C[w]\), and the second word is determined. Conversely each \(w\) occurs as an XOR and gives such a coset. In particular \(B(C)\ge1\), and \(\dim C[w]\ge k+\operatorname{wt}(w)-r\) by shortening on the \(r-\operatorname{wt}(w)\) fixed coordinates.

## 2. Equality forces disjoint odd-parity blocks

Pick a systematic generator \([I_k\mid P]\) and put \(t=r-k\). The all-ones message has weight at least \(k\). Hence \(B(C)\ge k-t=2k-r\). We claim
\[
 B(C)=2k-r
 \quad\Longleftrightarrow\quad
 C\text{ is a direct sum of free coordinates and even-parity codes on odd blocks of length }\ge3.
\]

Indeed equality forces every word's weight to be at most \(k\). The all-ones message already has all \(k\) systematic bits set, so every column of \(P\) has even weight. Its columns are nonzero by activity. Flipping a single bit of that message loses one systematic 1 and gains one 1 for each parity column meeting that bit. Thus every row of \(P\) meets at most one column. The nonempty even column supports are disjoint, and adjoining the corresponding parity coordinate to each gives the stated disjoint odd blocks.

Conversely a free bit contributes one to \(B\). On an even-parity code of length \(\ell\) odd, the largest support has size \(\ell-1\), and the shortened even-parity code on that support has dimension \(\ell-2\). The exponent adds under direct sums, so it is exactly \(2k-r\). In particular equality is impossible when \(k<2(r-k)\), since each of the \(t\) parity columns needs at least two distinct systematic positions. More constructively, if the structure fails, either the all-ones message already gains a parity bit or a single flip gains at least two, giving a word of weight at least \(k+1\).

For a graph, equality in the \(2^{2k-a}\) bound when that exponent is positive therefore requires \(r=a\) and the block structure just described; if the numerical weights collapse distinct coordinate sums they might add still more collisions. For any graph with independence number \(a\), place the construction's code on a maximum independent set and fix all other vertices to zero. Thus for \(2a/3\le k\le a\), the smallest possible largest multiplicity over affine charts and injective additive encodings is exactly \(2^{2k-a}\). Use \(a-k\) odd blocks of length three and \(3k-2a\) free coordinates. The separation is between the guard graph (which supplies \(a\)) and the literal parity supports (which decide equality).

## 3. The next three offsets are also sharp

Write now \(t=a-k\), and let \(d=2t-k\in\{1,2,3\}\), with \(t\ge d\). The smallest possible largest multiplicity is exactly
\[
 2^{\,2k-a+1}.
\]
For the lower bound, if \(r<a\) the simple shortening bound already gains one. If \(r=a\), the previous classification gives a gain because \(k<2t\).

For the construction, use \(t-d\) blocks of the even-parity \([3,2]\) code, each contributing 1 to \(B\), and one exceptional block of length \(2d\), dimension \(d\), and exponent 1:
 
| \(d\) | Exceptional code |
|---:|---|
| 1 | the length-two repetition code |
| 2 | generator columns \(e_1,e_2,e_1+e_2,e_1+e_2\) |
| 3 | the length-seven binary simplex code punctured once |

For \(d=2\), each of the three nonzero messages has a different zero column type, and all three types occur, so their supports are incomparable. For \(d=3\), the unpunctured code's nonzero supports all have size 4 and pair intersections of size 2 (two independent forms take 1 jointly on two inputs of \(\mathbb F_2^3\)). Puncturing leaves supports of size at least 3 with pair intersections at most 2, again incomparable. In both cases the only nonzero codeword supported in \(\operatorname{supp}w\) is \(w\) itself. This proves exponent 1 in every exceptional block. Their direct sum has length \(a\), dimension \(k\), and total exponent \(1+t-d=2k-a+1\).

The support viewpoint is related to the [triple reader's support hierarchy](https://github.com/eliottcassidy2000/math/commit/92e3d573ae24e7e1ddbbb4875e5b1bdb3f5318c0): one counts a whole shortened subspace, not just the largest word. The [sparse catalog](https://github.com/eliottcassidy2000/math/commit/793ed7a4969e9bc98baebabfb9f376ec91b2529a) supplied a separate cue to keep track of incidence of individual supports. Here one shared systematic position is already enough to force a stricter sum collision.

## Replay

The check enumerates systematic matrices with no inactive column for \(1\le k\le4,\ 0\le t\le3\), and separately verifies the three exceptional blocks.

```js
const pop=x=>{let k=0;while(x){x&=x-1;k++;}return k;};
function exponent(cols,k){
 const C=Array.from({length:1<<k},(_,a)=>cols.reduce((w,c,i)=>w+(pop(a&c)%2)*(1<<i),0));
 let best=0;
 for(const w of C){let total=0;for(const v of C)if((v&~w)===0)total++;best=Math.max(best,Math.log2(total));}
 return best;
}
let checked=0,eq=0;
for(let k=1;k<=4;k++)for(let t=0;t<=3;t++){
 const basis=Array.from({length:k},(_,i)=>1<<i);
 function run(P){
  if(P.length<t){for(let c=1;c<(1<<k);c++)run([...P,c]);return;}
  let ok=P.every(c=>pop(c)%2===0);for(const b of basis)if(P.filter(c=>c&b).length>1)ok=false;
  const e=exponent([...basis,...P],k);
  if(e<Math.max(1,k-t)||(e===k-t)!==ok)throw [k,t,P,e,ok];
  checked++;if(ok)eq++;
 }run([]);
}
const blocks=[[[1,1],1],[[1,2,3,3],2],[[1,2,4,3,5,6],3]];
for(const [c,k] of blocks)if(exponent(c,k)!==1)throw c;
console.log({checked,eq});
```
