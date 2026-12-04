# The seven-plus-twenty-one Clifford codec and its Hamiltonian limits

This follows [the nine-vertex/chessboard result](../nine_tilings_knight_62_clifford_20261204/README.md). The seven and twenty-one layers *do* encode all 28 chord bits of a marked nine-vertex tournament. The spectrum of those tournaments is not an invariant of grade counts, conjugation, or the 45-bit board quotient. Here are exact statements and certificates.

## 1. Seven Hadamard packets give a lossless codec

On the eight address labels V=F2³, let J_a, a≠0, be the seven skew row operators of the perfect octonion sign board, normalized to fix the zero row operator as I. J_a has translation a as its underlying permutation. The 21 pair products J_b J_c for b<c are also skew and have translation b+c. These 28 trace-orthogonal operators are a basis of the real skew 8×8 matrices. Thus one marked tiling on nine vertices is exactly represented by a skew sign matrix K: for i<j, use K_ij=+1 for i→j+1 on the marked nine-path and -1 for its reverse; use K_ji=−K_ij. Recover the 28 choices by reconstructing K and insert the eight prescribed forward path arcs. This also represents an ordinary eight-vertex tournament if K is read on its original eight vertices. It does not identify choices of Hamiltonian marking for a nine-vertex class.

More precisely, a nonzero a gives four chords supported on the four pairs of the translation matching i↔i+a. Its operator basis consists of J_a and three products J_b J_c with b+c=a. Restricted to the four upper entries, the four signed rows are orthogonal ±1 vectors (their full trace products are twice those dot products). This is a Hadamard basis. An incoming four-sign word with the same sign-product as these basis rows equals one of the eight signed rows and gives a single coefficient ±1. An opposite-parity word has dot product ±2 with every row and gives four coefficients ±1/2. Indeed mutual length-four orthogonality makes the eight signed rows distinct with a common parity, and an opposite-parity word differs in one or three positions from each. There are seven independent packets, each with 16 choices. This proves a literal 7+21 organization of the 28-dimensional input, with no count lost.

All the signs and their placement matter. Conjugate K by the diagonal character D(i)=(-1)^i_0, where i_0 is the low bit of address i. On every translation packet this changes all four coefficients by one common sign, preserving their magnitudes, supports, the generator/bivector norms, and the ordinary skew spectrum. Nevertheless the transitive marked nine-vertex tiling (mask 0) becomes mask 190229205 and its Hamiltonian count changes from 1 to 3267. So even the full signed operator conjugacy class on the eight addresses does not determine the Hamiltonian height of its nine-vertex reading. It would be incorrect to attach missing heights to grade dimensions alone.

For an exact arithmetic readout, use commuting variables x_i with x_i²=0, let A be the reconstructed directed adjacency, X=diag(x_i), and let x be the vertex-variable column. Then H is the coefficient of the full square-free monomial in x^t(AX)^(n−1)1: each term is a directed walk weighted by its visited vertices, and repetition vanishes. The Clifford codec gives A; the square-free variables remember what the walk has already used. The attached [Report-and-Run preprint](https://arxiv.org/abs/2612.03886) reports a sparse shortest-path bound, an analogy for sharing endpoint work, not a justification for dropping visited sets. Even two prefixes ending at the same vertex may have different legal continuations if one already used a vertex on the suffix.

## 2. Sharp finite countertest: the perfect board family misses even 63

By the previous kernel theorem every perfect board is the octonion sign board plus f(i)+g(j)+h(i XOR j). Project the 24 elementary function toggles to the strict upper half. Binary elimination has rank 16, hence precisely 65,536 marked nine-vertex half-tilings admit an all-odd completion. The projection test is identical on the transpose. An exact Hamiltonian subset-DP gives **1,295 distinct counts**, from **123** to **3297**; there is not a single 63. The base and its first row-phase edit (masks 11687168 and 11687169) have counts 657 and 1495 despite exactly the same matched-square readout.

If the actual eight board diagonal bits are fixed to zero in the forward-arc convention, first add the base board's diagonal as a row gauge. Remaining invisibles with zero diagonal have the form f(i)+f(j)+h(i XOR j) with h(0)=0. Their projection has rank 11. This smaller family consists of 2,048 half-tilings with 572 distinct counts from 519 to 2847, also missing 63. Both diagonal conventions therefore disprove the claim that this particular perfect-board grammar is sufficient to construct all nongap odd counts.

## 3. The known global exclusions, and the first realized point on the 7→21→63 rail

[Busch's strong-tournament minimum theorem](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf/) gives H≥5^((n−1)/3) for a strong tournament of order n≥3. At n≥7 that is at least 25. Every tournament's strongly connected components form an ordered join, so H is the product of component counts. A nontrivial component has at least three paths. Thus attaining 7 or 21 would force a component with count 7 or 21. That component has order at most six. Enumerating all fixed-path boards up to six vertices suffices by Rédei's theorem. At six vertices the observed set, including nonstrong boards, is
```
1,3,5,9,11,13,15,17,19,23,25,27,29,31,33,37,41,43,45.
```
Any smaller tournament can be padded by transitive singletons without changing its count. This certifies both exclusions on *all* orders, independently of the Clifford model.

For 63 there is a short actual construction. Use a transitive spine on 1,...,7 and apex 0 with only {3,4,7} beating it. A Hamiltonian path is an increasing prefix, then 0, then an increasing suffix. If i is last before 0 and j first after it, when j<i there are 2^(i−j−1) ways to split the intermediate vertices. When i<j only consecutive i,j work, and then once. The empty prefix and the empty suffix each contribute one. Incoming i=3,4,7 contribute 3,6,51 respectively from j<i, and the unique consecutive pair (4,5) contributes one, giving 3+6+51+1+2=63. The word O^a I^b O^c I^d in the same construction has exact count
```
3+(2^a−1)(2^b−1)+2^(b+c)(2^a−1)(2^d−1)+(2^c−1)(2^d−1)
```
for positive a,b,c,d. This follows by summing the same split rule over the three incoming/outgoing block pairs. The 63 case is (2,2,2,1). It remains 63 on nine vertices by adjoining a terminal singleton.

The [Chan–Pak conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf) is the still-open assertion of *no further* gaps, not a consequence of dimension 63. By ordered-join multiplicativity, a sufficient absolute-target program is all odd primes except 7 and the septuples 7p for primes p different from 3 and 7, together with 49, 63, 343. Indeed powers of 7 of exponent ≥2 are products of 49 and 343; at exponent exactly one, either there is another prime p≠3,7 to absorb, or absorb two factors 3 using 63. This spells out what a recursive generator still has to do after the 63 rail breaks.

## Exact replay

Use Node.js. Codes for each count use chords (i,j) with increasing i then j and j≥i+2; a one reverses the corresponding forward arc.
```js

const base="00000000 01010101 01101001 00110011 01011010 00111100 01100110 00001111".split(" ");
function prep(n){let pairs=[],A=new Uint16Array(n);for(let j=0;j<n-1;j++)A[j]=1<<(j+1);for(let a=0;a<n;a++)for(let b=a+2;b<n;b++)pairs.push([a,b]);let L=1<<n,all=L-1,T=new Uint32Array(n*L);
function H(mask){let M=A.slice();T.fill(0);for(let k=0;k<pairs.length;k++){const [a,b]=pairs[k];if(mask>>k&1)M[b]|=1<<a;else M[a]|=1<<b;}
for(let j=0;j<n;j++)T[n*(1<<j)+j]=1;
for(let S=1;S<all;S++){for(let p=S;p;p&=p-1){const j=31-Math.clz32(p&-p),v=T[n*S+j];if(v)for(let k=M[j]&~S;k;k&=k-1){const b=k&-k,i=31-Math.clz32(b);T[n*(S|b)+i]+=v;}}}
let h=0;for(let i=0;i<n;i++)h+=T[n*all+i];return h;}
return {H,pairs};}
function masks(){const {pairs}=prep(9);let bs=0,G=[],D=[];pairs.forEach(([a,b],j)=>{if(base[a][b-1]==="1")bs^=1<<j;});
for(let k=0;k<8;k++)for(let t=0;t<3;t++){let x=0;pairs.forEach(([a,b],j)=>{if([a,b-1,a^(b-1)][t]===k)x^=1<<j;});while(x){const z=31-Math.clz32(x);if(D[z])x^=D[z];else{D[z]=x;break;}}}G=D.filter(Boolean);return {bs,G};}

console.log("small", Array.from({length:6},(_,j)=>{
  const {H,pairs}=prep(j+1), S=new Set();for(let m=0;m<1<<pairs.length;m++)S.add(H(m));
  return [...S].sort((a,b)=>a-b);
}));
console.log("prime clock",prep(8).H(38),"conjugate",prep(9).H(190229205));
console.log("free diagonal",(()=>{
const {H}=prep(9),{bs,G}=masks();let v=bs;const counts={},ex={};let samples=[];
for(let j=0;j<1<<G.length;j++){if(j)v^=G[31-Math.clz32(j&-j)];let h=H(v);counts[h]=(counts[h]||0)+1;ex[h]??=v;if(j<4)samples.push([j,v,h]);}
let K=Object.keys(counts).map(Number).sort((a,b)=>a-b);
return ({size:K.length,min:K[0],max:K.at(-1),s63:counts[63]||0,w63:ex[63], first:K.slice(0,18).map(x=>[x,counts[x],ex[x]]),samples})})());
console.log("fixed diagonal",(()=>{
const {H,pairs}=prep(9);let v=masks().bs,G=[],D=[];
pairs.forEach(([a,b],i)=>{if(base[a][a]==="1")v^=1<<i;});const start=v;
for(let k=0;k<8;k++)for(let t=0;t<2;t++){if(t===1&&!k)continue;let w=0;pairs.forEach(([a,b],i)=>{if((t?+((a^(b-1))===k):((a===k)^(b-1===k))))w^=1<<i;});while(w){let j=31-Math.clz32(w);if(D[j])w^=D[j];else{D[j]=w;break;}}}
G=D.filter(Boolean);let S={},ex=[];for(let k=0;k<1<<G.length;k++){if(k)v^=G[31-Math.clz32(k&-k)];const r=H(v);S[r]=(S[r]||0)+1;if(k<3)ex.push([v,r]);}
const K=Object.keys(S).map(Number).sort((a,b)=>a-b);return ({r:G.length,distinct:K.length,lo:K[0],hi:K.at(-1),ex,start,g:G, minCount:S[K[0]],maxCount:S[K.at(-1)]})})());
```
