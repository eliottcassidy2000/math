# The 39 split on chessboards: line rank, eight-cell ghosts, and knight-route probes

This connects [the marked 39 flag](../fifteen_flag_39_and_joint_marks_20261204/README.md) to [the prior chessboard weave](../chessboard_weave_20261006.md) and [the 45-bit XOR-diagonal matched-square readout](../nine_tilings_knight_62_clifford_20261204/README.md). Here the data are ordinary rank, file, diagonal, and antidiagonal sums, **not** matched rectangles or XOR diagonals. Knight motion is used to measure the same board by successive endpoint differences, not to redefine the line directions. The algebraic method is the four-direction case of [Hajdu–Tijdeman discrete tomography](https://pub.math.leidenuniv.nl/~tijdemanr/DiscTom.pdf).

## 1. 39 actual degrees of line information

Let \(P(x,y)=\sum a_{ij}x^iy^j\) with \(0\le i,j<8\), over any field. Null rank and file scans are equivalent to \((x-1)(y-1)\mid P\). The two ordinary diagonal scans vanish when \(P(t,t)=0,\ P(t,t^{-1})=0\); these mean \(x-y\mid P\) and \(xy-1\mid P\). These four distinct irreducible factors yield
\[
P=(x-1)(y-1)(x-y)(xy-1)Q,\qquad
\deg_xQ,\deg_yQ\le 4.
\]
The factors remain distinct in characteristic two. The line-data null space has dimension 25, giving rank 39, over both the reals and binary parities. There are 46 raw lines; seven linear dependencies among their readouts. On an \(n\times n\) board for \(n\ge3\), the general formula is \(n^2-(n-3)^2=6n-9\).

There is a natural **15+24** split, and the 15 has the exact dyadic hierarchy \(8+4+2+1\) from the earlier flag. Use one global total. For each of the rank and file binary trees, give the total of one chosen child at each internal node. The other child is recovered by subtracting from the known parent total. Across the two trees, there are 8 readings from size-two parents, 4 from size-four, 2 from size-eight, and 1 common total. This works even in characteristic two, where real Haar contrast formulas are not invertible. The corresponding four row/file plus diagonal ranks, adding each whole direction in order, are 8,15,28,39. After ranks/files, write \(P=(x-1)(y-1)Q'\) with bidegree bounds 6,6. The two diagonal readouts of \(Q'\) each have 13 possible coefficients, with the two common-data conditions \(t^2=1\) (after shifting Laurent powers by an even exponent). Over characteristic two this means agreement of value and derivative at 1, not two distinct test sites. Thus their net gain is \(13+13-2=24\). This is exactly the budget added by the 39 weighted flag, though it does not canonically match each individual diagonal constraint to one flag token.

The 25 invisible translations are shifts by \(0\le a,b\le4\) of the single mask with zero-based 8r+c labels \(26,19,25,16,11,2,8,1\). Its eight cells form **two** disjoint knight 4-cycles, (26,16,1,11) and (19,25,8,2), not a tour segment. All four line directions see no net parity change. Plane translations \(r\mapsto r\mathbin{\mathrm{xor}}a,c\mapsto c\mathbin{\mathrm{xor}}b\) do not all preserve the ordinary chess geometry: a knight-graph automorphism must send (0,0) to a degree-two corner, forcing \(a,b\in\{0,7\}\). Conversely those four reflections do preserve ranks/files and the union of the two diagonal families, and preserve knight moves.

## 2. A single knight tape loses different information

Use binary line parities. A retained knight edge reports XOR of its endpoints. Every component of the retained edges has one unknown constant. Give one absolute cell bit in an anchored component. The parity projections are recoverable iff every other component is a ghost, i.e. its indicator lies in the 25-dimensional null space. This criterion is exact. With no absolute bit, no set of edge probes can suffice since flipping the whole board changes the singleton corner diagonals. With unrestricted linear probes, 39 is optimal by rank, and line probes can be synthesized from the knight tape using \(a_j=a_0+\sum_{i\le j}\delta_i\).

For the old 62-matched-square-probe tour (literal labels below), the 64 cyclic prefixes over every start produce **no nonempty proper invisible interval**, checked by comparing cumulative line masks. Thus for these ordinary line parities that specific tour needs 63 retained move probes plus an anchor. This does not contradict the old 62 result, which decodes a different readout.

For arbitrary closed tours, with **exactly one absolute probe**, the universal numerical range proved here is 62 to 63 total probes (optimum over tours). Two anchors, if allowed, give a 62-probe witness with 60 retained moves and two absolute readings. We do not claim a global lower bound for varying numbers of anchors.

### Lower bound with one anchor: no three invisible components

All four corners belong to the anchored component, by the singleton diagonals. Any knight path containing them needs at least 16 cells: each successive pair of distinct corners is at knight distance ≥5 (coordinate separation 7 and odd parity for neighboring corners; Manhattan distance 14 and even parity for opposite corners). At most 48 cells can be shared by unanchored components.

Exhaustive Gray enumeration of the 25-generator ghost space gives 70 weight-eight masks, none connected. The smallest balanced connected supports have weight 12, with 48 supports, all traceable by a knight path. No balanced connected masks have weight 14,18 or 22. The support weight must be even and a knight path through it must be balanced (the ordinary diagonals of each colour give even block weights). For weight 16 there are 1,232 balanced connected masks, only 230 traceable. For 20 and 24 we kept all balanced connected masks (12,756 and 131,084), overcounting safely. Among the 48 size-12 supports there are 76 disjoint pairs and no disjoint triples, immediately excluding four ghosts of total size ≤48 (four would have to be 12 each).

For the possible three-ghost partitions the exact counts of disjoint triples, before insisting the complement has a knight path, are:
\[
\begin{array}{c|rrrrrrr}
&12,12,12&12,12,16&12,12,20&12,12,24&12,16,16&12,16,20&16,16,16\\
\text{count}&0&0&4&12&0&0&0
\end{array}
\]
The complement of all 16 possibilities fails a spanning-knight-path test (degree-zero or more than two leaves, followed by exhaustive vertex DFS for any survivors). Thus only two ghost components are possible with a single anchored path. A tour with three components needs 61 retained moves and one absolute probe, giving the lower bound 62. For 63, take the literal witness below using one of its ghost intervals and the remainder, yielding 62 retained moves. In that same tour both ghosts can be used simultaneously with two anchors: four total blocks, two invisible and two anchored, for 60+2 measurements. The two ghost intervals are separated; one cannot use this same two-ghost witness with only one anchor.

## 3. Replays

Board labels are 8r+c. Cyclic prefix signatures of a tour are generated by XORing a bit for each of the vertex's rank \(r\), file \(8+c\), sum diagonal \(16+r+c\), and difference diagonal \(38+r-c\). A proper cyclic interval is invisible iff its two cumulative prefix signatures agree (use the doubled tape to include wraparound intervals).

Old tour:

```
18 8 2 17 0 10 16 1 11 21 15 5 20 14 4 19 9 3 13 7 22 12 6 23 38 55 61 51 57 40 25 35 29 39 54 60 50 56 41 24 34 44 59 49 32 26 36 30 45 28 43 53 63 46 31 37 47 62 52 58 48 42 27 33
```

New tour and two ghost intervals:

```
0 10 16 1 18 35 20 5 11 26 36 30 15 21 6 23 29 12 2 8 25 40 57 42 27 33 48 58 52 37 43 28 45 62 47 53 63 46 31 14 4 19 9 3 13 7 22 39 54 60 50 56 41 24 34 51 61 55 38 44 59 49 32 17
18 35 20 5 11 26 36 30 15 21 6 23
40 57 42 27 33 48 58 52 37 43 28 45
```

Gray-code census (all masks through size 20; for size 24 extend the cutoff). For packing, retain the full supports at sizes 12,16,20,24, requiring actual paths at 16 as described; enumerate disjoint bitmask triples of the displayed types, and test the complement by usual degree pruning and exact path DFS. Across the four- and three-component tests this excludes every allowed weight partition since the anchored block takes at least 16 cells.

```js
console.log((()=>{
const off=[26,19,25,16,11,2,8,1],K=[];
for(let a=0;a<=4;a++)for(let b=0;b<=4;b++){let l=0,h=0;for(const o of off){let i=o+8*a+b;if(i<32)l|=1<<i;else h|=1<<(i-32);}K.push([l,h]);}
const N=Array.from({length:64},(_,u)=>Array.from({length:64},(_,v)=>v).filter(v=>Math.abs((u>>3)-(v>>3))*Math.abs((u&7)-(v&7))===2));
const pop=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24};
let l=0,h=0;const hist={},connected={},paths={},wit={};
for(let p=1;p<1<<25;p++){const [a,b]=K[31-Math.clz32(p&-p)];l^=a;h^=b;
 const w=pop(l)+pop(h);if(w>20)continue;hist[w]=(hist[w]||0)+1;
 const B=pop(l&0x55aa55aa)+pop(h&0x55aa55aa);if(2*B!==w)continue;
 const inS=i=>i<32?l>>>i&1:h>>>(i-32)&1;
 const s=l?31-Math.clz32(l&-l):63-Math.clz32(h&-h),Q=[s];let v1=0,v2=0;
 const add=i=>i<32?v1|=1<<i:v2|=1<<(i-32);
 add(s);for(let i=0;i<Q.length;i++)for(const d of N[Q[i]])if(inS(d)&&!(d<32?v1>>>d&1:v2>>>(d-32)&1)){add(d);Q.push(d);}
 if(Q.length!==w)continue;connected[w]=(connected[w]||0)+1;
 if(w>16)continue;
 const J=Q.map(x=>N[x].filter(inS).map(y=>Q.indexOf(y)));let res=[];
 function dfs(x,S,d){res[d]=Q[x];if(d+1===w)return true;for(let y of J[x])if(!(S>>y&1)&&dfs(y,S|1<<y,d+1))return true;return false}
 for(let x=0;x<w;x++)if(dfs(x,1<<x,0)){paths[w]=(paths[w]||0)+1;wit[w]??=res.slice();break;}
}
return {hist,connected,paths,wit};})());
```
