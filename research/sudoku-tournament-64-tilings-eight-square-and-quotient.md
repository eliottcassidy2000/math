# The two 64s: an 8×8 separator, and what the ten metagraph nodes forget

A [mod-9 Sudoku column report](https://github.com/eliottcassidy2000/math/blob/32c2eb476541351f55404b50e60e895b71703734/research/sudoku-mod9-polynomial-shadow-and-exact-separator.md) leaves three independent four-state fibers, one per residue mod 3. Each fiber is clean or repeats one of three high digits. A five-vertex tournament with a fixed reference Hamilton path has six free comparisons. We can identify these objects with symmetry, not just count their elements.

## From the two triangular reads to an 8×8 matrix

Label the path 0→1→2→3→4. In the chord order (02,03,04,13,14,24), bit 0 means forward. Pair positions (0,5),(1,4),(2,3). The first two pairs are exchanged within themselves by path reflection followed by global converse; the third consists of two individually fixed chords. For each pair (x_i,y_i), use 00 for the clean fiber, 01 and 10 for repeats of high digits 1 and 2 respectively, and 11 for the repeat of 0. Now the tournament reflection is exactly the exchange of high digits 1 and 2 in the first two named Sudoku fibers, leaving the third fiber alone. Both involutions fix 16 configurations. This action is on the column multiset, not a claimed symmetry of all Sudoku clues.

The 8×8 board consists of **addresses**, not 64 free comparisons of one tournament: the first chord of each pair gives its three-bit row x, the second gives its three-bit column y. Path reflection partially transposes their first two bit axes, keeping the third. In ordinary tensor coordinates the matrix counting fibers with a defect is
    K(z)[x,y] = z^(popcount(x OR y)) = [[1,z],[z,z]]^(⊗3)[x,y].
It is invariant under partial transpose on *each* bit axis because the local factor is symmetric. In particular this is an algebraic bridge to the [archived 8×8 Nim affine tensor](https://github.com/eliottcassidy2000/math/blob/ed52d09dda0173cf8eaaaac55fa9af4b2746c6dd/05-knowledge/results/nim_8x8_tartan_tournament_and_fractran_20261211.md), which also contracts named row and column factors. The contractions are different: this separator is an ordinary polynomial tensor, not Nim multiplication. Its determinant is [z(1−z)]^12 by the Kronecker determinant law. Its four coefficient planes contain 1,9,27,27 addresses respectively and sum to the all-ones matrix. An arbitrary binary selection of addresses can be multiplied or contracted as a binary 8×8 matrix, still without identifying that matrix with an eight-vertex tournament. In particular parity of the defect count is an evaluation at −1 over the integers, not the orientation parity: 11 is a single defective fiber even though it flips two chords.

## The unrooted quotient is genuinely different

Merge by tournament isomorphism and global converse, ignoring the chosen Hamilton path. Here is the cross-tabulation by number 0,1,2,3 of defective Sudoku fibers for this reflection-compatible chart. The first number in each line is a reproducible orbit name (minimum 10-bit upper-triangle adjacency code under all relabelings and reversal).
    
    class   defect counts 0,1,2,3
      0     1 0 0 0
      2     0 2 0 0
      8     0 2 6 2
      9     0 1 0 0
     64     0 1 0 8
     66     0 1 5 3
     72     0 0 6 5
     80     0 1 0 4
     81     0 1 7 5
    200     0 0 3 0

The ten rows sum to 64. The yes/no clean test descends, because only the all-forward, transitive tiling is clean. The number and named locations of defects do **not** descend. A census of all 15 ways to pair the same six chords, preserving the all-forward clean basepoint, shows that the best possible guessing accuracy for defect number from the unrooted class is 43/64 for a uniform tiling. The reflection-compatible chart above attains it; at least 21 addresses necessarily differ from any chosen class-only guess. The other maximizing pairing is (0,1),(2,3),(4,5), which has only three defect-homogeneous classes rather than four. The proof is the following small exhaustive certificate; no step assumes that relabeling must preserve the Hamilton path.

~~~js
function perms(a) {
  return a.length ? a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(t=>[x,...t])) : [[]];
}
function pairs(a) {
  return a.length ? a.slice(1).flatMap((x,i)=>pairs(a.filter((_,j)=>j!==0&&j!==i+1)).map(t=>[[a[0],x],...t])) : [[]];
}
const E=[[0,2],[0,3],[0,4],[1,3],[1,4],[2,4]], P=perms([0,1,2,3,4]), C=new Map();
for(let m=0;m<64;m++){
  const A=Array.from({length:5},()=>Array(5).fill(0));
  for(let i=0;i<4;i++) A[i][i+1]=1;
  E.forEach(([i,j],k)=>{if((m>>k)&1) A[j][i]=1; else A[i][j]=1;});
  let q=1024;
  for(const p of P){
    let h=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++) h=2*h+A[p[i]][p[j]];
    q=Math.min(q,h,1023-h);
  }
  if(!C.has(q))C.set(q,[]); C.get(q).push(m);
}
for(const B of pairs([0,1,2,3,4,5])){
  const rows=[...C].sort(([i],[j])=>i-j).map(([id,S])=>{
    const c=[0,0,0,0];
    for(const m of S)c[B.filter(([i,j])=>(m&((1<<i)|(1<<j)))!==0).length]++;
    return [id,c];
  });
  console.log(B,rows.reduce((s,[,r])=>s+Math.max(...r),0),rows);
}
~~~

This shows exactly which read carries through the 64-to-10 collapse. The marked reference path supports all three paired axes; the unrooted class certifies only the fully clean state, not the defect count in general. The ordinary adjacency of the 64 Sudoku states under an arbitrary one-fiber substitution would be the Hamming graph on three K4 factors; the physical one-arc tiling moves only supply the square inside each K4, not its two diagonals. A diagonal one-fiber substitution requires two chord flips in this dictionary.
