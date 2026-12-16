# The 64 Sudoku columns on the size-five tiling: the 8×8 rank boundary

The [size-five staircase archive](https://github.com/eliottcassidy2000/math/commit/6d65d97821f7ddb5db7af8a7a290b295cbd0e5bd) keeps the Hamilton spine fixed and puts one bit on each chord. The [marked matrix-halves atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/a33c52f082d765fc2d26e6e15fdd886aa4fc6678/concepts/marked-binary-matrix-halves/README.md) distinguishes a transposed shore from a forgotten shore. Here is an exact point where these distinctions affect the Sudoku transfer. The matrix is a binary predicate on the 64 addresses, not a tournament adjacency matrix.

## The canonical local plane and the marked atlas

For each residue class r mod 3, the [mod-9 column fiber](https://github.com/eliottcassidy2000/math/blob/32c2eb476541351f55404b50e60e895b71703734/research/sudoku-mod9-polynomial-shadow-and-exact-separator.md) has multiplicities either (1,1,1) or a permutation of (3,0,0). Send each to its parity vector plus (1,1,1) over F2. This is a bijection with the even-parity plane in F2³: the clean report maps to zero and a triple maps to the vector with zero in its named repeated-symbol slot. The three symbol permutations give all of GL(2,2), not just swapping the two chosen coordinates. In three residue fibers the address space is the direct sum of the three planes. A choice of ordered basis in each plane sends the address to six bits and hence to the six size-five chord orientations relative to a fixed base tiling. Taking one bit of each pair as a row address and one as a column address yields the 8×8 chart. XOR transports on this marked cube, but XOR is not addition of column multiplicities or an unconstrained Sudoku move on a board.

## Exactly 12 of the 1,296 fiber relabelings preserve arbitrary matrix rank

Permute the three residue fibers, and act in each on its three nonzero labels independently. This gives 6·6³ = 1,296 address permutations. Exactly 12 preserve the rank of every binary mask, over any field: the six simultaneous coordinate permutations on both shores, with or without full matrix transpose. For matrix product the first six act by conjugation and the other six reverse the order of the factors. This classifies the specified address actions, not all symmetries of Sudoku or of unlabeled tournaments.

Proof. A mask with two ones has rank one exactly if the cells share a row or a column. Therefore a universal rank-preserver cannot take a pair of distinct cells sharing a row or column to two cells differing in both addresses. After undoing the fiber permutation, test the zero address against a single row-coordinate step and against a single column-coordinate step in each paired plane. Neither direction can map to (1,1), so each local GL(2,2) map must be identity or coordinate swap. If a swap and an identity coexist, a pair differing only in two row bits, one in each such fiber, goes to a pair differing on both shores. Thus all three choices must coincide. Conjugation and transpose establish sufficiency. In particular, two marked cells always suffice to witness failure of any other relabeling.

## Reversing the tournament spine can give a sharp fourfold rank jump

Use vertices 0,…,4. Reversal of the vertex order followed by converse preserves the directed spine. On its six chords it exchanges 02 with 24 and 03 with 14, fixing 04 and 13. On the three pairs (02,24), (03,14), (04,13) it swaps the two bits in exactly the first two planes. Hence it is a valid Sudoku fiber relabeling yet it is a *partial* transpose of the 8×8 chart, not a rank-preserver.

Write r=(u,a), c=(v,b) with u,v two-bit strings and a,b single bits. For a rank-one mask F(r,c)=f(u,a)g(v,b), the reflected mask is f(v,a)g(u,b). After indexing rows by (a,u) and columns by (v,b), this is a Kronecker product of a 2×4 and a 4×2 array, each rank at most two. Decomposition into rank-one matrices proves rank(reflect F)≤4 rank(F) for all matrices, and the involution gives the reciprocal bound. Both are sharp over every field: take f(u,a)=[u₁=a], g(v,b)=[v₁=b]. Initially rank one, afterwards rank four; choosing one representative of each pair of duplicate rows and columns leaves a 4×4 permutation matrix. The same argument with m crossed and n uncrossed bit pairs gives the sharp factor 2^(2 min(m,n)).

The obstruction depends on how the physical pairs were chosen. A reversal-stable matching of all six chords must pair the two fixed chords together. There are just three choices on the remaining four chords. The matching above pairs each reversal orbit internally and necessarily gives partial transpose. The other two matchings pair across the orbits; their first two chord pairs are exchanged as blocks, so they admit an ordering of their bits in which reversal acts by the same coordinate permutation on both shores. For example (02,03), (24,14), (04,13) works as written. Thus there is a matching that makes the named spine symmetry compatible with matrix multiplication, but none that makes all Sudoku symbol relabelings compatible. This identifies which extra chart data the numerical equality does not determine.

## Replay

Run as JavaScript in a function body (or wrap in a function and log its return value). It checks the rook condition for all 1,296 actions and the sharp example in four characteristics.

```javascript
const perms=a=>a.length===0?[[]]:a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[x,...p]));
const small=perms([1,2,3]).map(p=>[0,...p]), P=perms([0,1,2]);
const coords=(r,c)=>[0,1,2].map(i=>(((r>>i)&1)<<1)|((c>>i)&1));
const place=q=>[q.reduce((s,x,i)=>s+((x>>1)<<i),0),q.reduce((s,x,i)=>s+((x&1)<<i),0)];
const addresses=Array.from({length:64},(_,i)=>coords(i>>3,i&7));
const flat=([r,c])=>8*r+c;
const rook=(a,b)=>(a>>3)===(b>>3)||(a&7)===(b&7);
let good=0, tried=0;
for(const p of P)for(const a of small)for(const b of small)for(const c of small){
  const locals=[a,b,c];
  const map=addresses.map(q=>flat(place(p.map((j,i)=>locals[i][q[j]]))));
  const works=map.every((x,i)=>map.slice(i+1).every((y,j)=>rook(x,y)===rook(i,i+j+1)));
  const expected=locals.every(l=>l.join()==='0,1,2,3')||locals.every(l=>l.join()==='0,2,1,3');
  if(works!==expected)throw Error('rook');
  good+=works; tried++;
}
const rank=(a,p)=>{
  a=a.map(r=>r.slice());let s=0;
  for(let i=0;i<a[0].length;i++){
    const pivot=a.findIndex((r,j)=>j>=s&&r[i]%p);
    if(pivot<0)continue;
    [a[s],a[pivot]]=[a[pivot],a[s]];
    for(let j=s+1;j<a.length;j++){const t=a[j][i],u=a[s][i];for(let k=i;k<a[0].length;k++)a[j][k]=(u*a[j][k]-t*a[s][k])%p;}
    s++;
  }
  return s;
};
const matrix=f=>Array.from({length:8},(_,r)=>Array.from({length:8},(_,c)=>+f(r,c)));
const f=(r,c)=>((r&1)===((r>>2)&1))&&((c&1)===((c>>2)&1));
const partial=(r,c)=>f((r&4)|(c&3),(c&4)|(r&3));
const rankPairs=[2,3,5,7].map(p=>[rank(matrix(f),p),rank(matrix(partial),p)]);
if(tried!==1296||good!==12||rankPairs.some(x=>x.join()!=='1,4'))throw Error('totals');
return {tried,good,rankPairs};
```
