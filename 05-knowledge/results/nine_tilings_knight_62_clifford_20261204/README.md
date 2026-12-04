# Nine-vertex tilings, 62 knight probes, and the seven-generator algebra

This compares the [45-bit matched-square readout](../fano_board_45bit_bott_moore_slots_20261204/README.md) with [ranks and rings, diagonal scaffolds, and knight tours](../chessboard_weave_20261006.md). The three movements see different versions of the same board. A [closed knight tour](https://www.tandfonline.com/doi/abs/10.1080/0025570X.1991.11977627) is used only as a way to transfer bits between cells, not as a proof of a Hamiltonian height conjecture.

## 1. The nine-vertex reading: 8 fixed arcs and 28+28 free chords

Use positions 0 through 8 of a marked Hamiltonian path. Read upper cell (i,j), i<j, as the chord {i,j+1} in one presentation, and read the transposed lower cell as that chord in a second presentation. Each half has 28 bits; the eight diagonal addresses correspond to the eight consecutive path arcs. If the directed path is fixed, its orientations are already prescribed; the board diagonal is free only if it is treated as metadata or if the oriented path convention is relaxed. This distinction does not affect the obstruction below.

Path reversal with converse acts on either triangular tiling by (i,j)↦(7−j,7−i). The tiling has four fixed chords and twelve reflected chord pairs, giving 2^16 symmetric tilings among 2^28. In the repo's blue convention both endpoint tilings of a blue line are symmetric.

**A perfect octonion-sign board cannot have even one symmetric half.** Focus on the upper-right 4×4 corner, rows 0,...,3 and columns 4,...,7. Reverse its column order to identify it with a symmetric matrix B if the upper tiling is symmetric. Its matched rectangles split into two sets of six. For the first, each row pair occurs also as the column pair in these new coordinates; the parity reduces to B_ii+B_jj. At most four of the six are odd, by the cut bound on K4. For the other six, each of the three matchings of four indices gives two copies of the parity of the four crossing entries. Their three parities sum to zero, because each undirected off-diagonal entry appears twice. Thus at most four of those six are odd too. At least four of the 12 are even. The bound is sharp in this corner: choose a 2+2 split on the diagonal and one off-diagonal edge bit. Transpose proves the same for the other half. This is independent of every path-diagonal bit and holds with no assumptions on the opposite half. If both tilings are symmetric, the two disjoint corners force at least eight defects.

There are 14 matched rectangles wholly in a strict half. A separate exhaust over its 2^16 symmetric boards gave maximum 10 odd, attained 9,216 times (the two extra rectangles do not raise the four-defect lower bound). The first maximizer is 2122 in the orbit order of the replay. This is a half-board result, not a claim about optimizing both halves together.

A second half-to-half exact comparison uses the 28 matched squares with two cells on the main diagonal. For discrepancy e_ij=A_ij+A_ji and path register d_i, they are all odd iff e_ij=1+d_i+d_j. Thus the two chord words must disagree off a cut and agree on it. Choose the seven discrepancies at one vertex of K8. The 21 rooted triangles impose the independent remaining equations, namely XOR of their three discrepancies is 1. Exactly 2^7 half-discrepancy words pass, each with two complementary diagonal registers. This tests only these 28 squares, but it does not depend on any graph-isomorphism census.

## 2. Rook/bishop versus knight: 56 probes versus a sharp 62

A probe on a legal move returns the XOR of the two endpoint bits. A collection of probes determines the entire matched-square readout exactly when the indicator of each connected component of its probe graph (isolated cells included) belongs to the 19-dimensional invisible space
```
K = { f(row)+g(column)+h(row XOR column) }.
```
This follows since the kernel of the edge-difference map consists precisely of flips constant on each component. In particular seven rook probes along each of eight separate ranks determine the readout (56 probes). The same is possible using only bishop moves: each XOR diagonal a+b=z is a connected cube under simultaneous single-bit flips of row and column, each such flip a legal long bishop move. Choose a spanning tree per cube. These binary diagonals are different from the sloping ordinary diagonals of the earlier chessboard study. No knight move stays on a rank, file, or XOR diagonal: its coordinate changes have opposite parity, so its two XOR steps cannot be equal.

**Among subsets of moves of any closed eight-by-eight knight tour, at least 62 probes are required, and 62 is attainable.** The component test turns this into a finite theorem. Enumerate the 2^19 distinct elements of K by Gray code. Among connected knight-induced supports of size at most 24, the support sizes that can be balanced enough to form a path are just 20 and 24 (eight and 969 supports). A path needs its two chess colours to differ by at most one. The eight balanced connected supports of size 20 are pairwise intersecting. Therefore three or more tour-path components cannot qualify: four cost at least 80, while three of total size 64 must be 20+20+24, which needs two disjoint 20-sets. Cutting a tour in two places can therefore be the best possible, and a single opened tour supplies 63 naturally.

The sharp witness is the following closed tour, using cell label 8r+c, split into its two path components:
```
18 8 2 17 0 10 16 1 11 21 15 5 20 14 4 19 9 3 13 7 22 12 6 23
38 55 61 51 57 40 25 35 29 39 54 60 50 56 41 24 34 44 59 49 32 26 36 30 45 28 43 53 63 46 31 37 47 62 52 58 48 42 27 33
```
Remove the two joining moves. The components are three ranks versus five ranks, so their flip indicators are row-only elements of K. This is an exact result about **individual tour moves**, not a claim that there are no 45 linear measurements combining multiple tour moves. The October weave law remains an independent constraint about where a tour must go within the ring partition.

## 3. A literal algebra behind 7, 21 and 63, distinct from the Hamiltonian heights

Normalize the row operators of the perfect sign board as in the preceding note. The seven nonzero rows give anticommuting complex structures J_i on R^8. Their seven singles, 21 pair products and 35 triple products, together with I, are 64 mutually trace-orthogonal matrices. For distinct words of length at most three, their quotient, up to sign, is a nonempty word on at most six letters. It has zero trace: conjugate by an included generator if the word length is even, or by a generator outside the word if the length is odd. Thus these words form a basis of End(R^8), and **63 are traceless**. The 21 pair products are the bivector layer and close under commutator, the usual spin Lie algebra on seven generators. The length-seven volume word commutes with everything and is ±I, since the word basis spans End(R^8). It folds complementary subsets into the same word up to sign.

So seven is the number of independent anticommuting generators here, 21 counts pair interactions, and 63 counts *all* nonidentity directions of the eight-by-eight real matrix algebra, not 63 independent generators. An eighth new anticommuting generator would need dimension at least 16 ([Clifford modules](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/abs.pdf)). This explains a genuine micro-to-macro transition and why the passage from local directions to global words changes the meaning of the count. It does **not** explain the unrelated exact Hamiltonian gaps 7 and 21 or establish an obstruction at 63, which is realized in the tournament spectrum. The 63 probes of an opened knight tour are another exact count: it is a spanning-tree basis modulo the constant board, not the Clifford basis.

## Replay

Node.js-compatible census of the 14 upper rectangles and of the invisible supports. The final counters display all eight balanced 20-supports, their zero disjoint-pair count, and the relevant size histogram. The two tape paths can be checked directly by verifying each label appears once and successive coordinate differences have absolute values 1 and 2, including closure.
```js
console.log((() => {

const mir=(a,b)=>(7-b)*8+(7-a), rep=(a,b)=>Math.min(8*a+b,mir(a,b));
const id=new Map();for(let a=0;a<8;a++)for(let b=a+1;b<8;b++){let x=rep(a,b);if(!id.has(x))id.set(x,id.size);}
const E=[];for(let z=1;z<8;z++)for(let a=0;a<8;a++)if(a<(a^z))for(let b=0;b<8;b++)if(b<(b^z)&&(a^z)<b){let v=0;for(let x of [a,a^z])for(let y of [b,b^z])v^=1<<id.get(rep(x,y));E.push([z,a,b,v]);}
const p=x=>{let a=0;while(x)x&=x-1,a^=1;return a;};let mx=0,first=-1,h={};
for(let m=0;m<1<<16;m++){let s=E.reduce((k,[,,,v])=>k+p(m&v),0);h[s]=(h[s]||0)+1;if(s>mx){mx=s;first=m;}}
return ({v:id.size,total:E.length,mx,first,count:h[mx],h})

})());
console.log((() => {

const sq=(r,c)=>1n<<BigInt(8*r+c), N=[], src=[];
for(let r=0;r<8;r++)for(let c=0;c<8;c++){let v=0n;for(let i=0;i<8;i++)for(let j=0;j<8;j++)if(Math.abs(r-i)*Math.abs(c-j)===2&&Math.abs(r-i)+Math.abs(c-j)===3)v|=sq(i,j);N.push(v);}
for(let k=0;k<8;k++)for(let type=0;type<3;type++){let v=0n;for(let r=0;r<8;r++)for(let c=0;c<8;c++)if([r,c,r^c][type]===k)v|=sq(r,c);src.push(v);}
const D=[];for(let v of src)while(v){let j=v.toString(2).length-1;if(D[j])v^=D[j];else{D[j]=v;break;}}
const G=D.filter(Boolean), iof=new Map(N.map((_,i)=>[1n<<BigInt(i),i]));
function cnt(x){let k=0;for(;x;x&=x-1n)k++;return k;}
function connected(U){let f=U&-U,W=0n;while(f){const k=f&-f;f^=k;W|=k;f|=N[iof.get(k)]&U&~W;}return U===W;}
let C=0n,M=0,sum={},con={},wex=[],bal={},bicon={}, ex=null,twenty=[];const black=Array.from({length:64},(_,i)=>(((i>>3)^(i&7))&1)?1n<<BigInt(i):0n).reduce((s,b)=>s|b), all=(1n<<64n)-1n;
for(let j=1;j<1<<G.length;j++){C^=G[31-Math.clz32(j&-j)];const w=cnt(C);sum[w]=(sum[w]||0)+1;if(w>32)continue;if(connected(C)){con[w]=(con[w]||0)+1;if(Math.abs(2*cnt(C&black)-w)<=1){bal[w]=(bal[w]||0)+1;if(w===20)twenty.push(C);if(connected(C^all)){bicon[w]=(bicon[w]||0)+1;ex??=C.toString(16);}}if(!M){M=w;wex=[C.toString(16)];}if(w<M){M=w;wex=[C.toString(16)];}}}
const triples=[];let disj=0;for(let i=0;i<twenty.length;i++)for(let j=i+1;j<twenty.length;j++)if(!(twenty[i]&twenty[j])){disj++;let R=all^twenty[i]^twenty[j];if(connected(R))triples.push([twenty[i],twenty[j],R].map(x=>x.toString(16)));}return ({twenty:twenty.map(x=>x.toString(16)),disj,triples,dim:G.length,first:Object.entries(sum).slice(0,7),con,M,wex,bal,bicon,ex})

})());
```
