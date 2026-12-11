# Exact seam correlation depth also has an exact minimum hidden volume

**Proved for the even-subgraph report model.** A report meets a marked d-port vertex in an even port set, and banks glue iff their entire seam histograms agree, as in [Euler’s interface law](https://app.slack.com/archives/C0CR5PHT4LR/p1797021151082389) and [Hadamard’s degree cutoff](https://github.com/eliottcassidy2000/math/commit/387d755d5e4c74cfa94bd60869123d884ac9a8cd). Record the bank size and all port marginals through degree k: equivalently record the number of reports containing each subset of at most k named ports.

For 0≤k<floor(d/2), **the smallest incompatible banks with these same readings differ by exactly 2^k reports on each side**, after removing common seam entries. More strongly a nonzero real signed difference killing all those marginals has at least 2^k distinct positive mask types and 2^k distinct negative mask types. Thus a histogram with fewer than 2^k occupied seam types is identifiable against *any* other nonnegative histogram, not just one of the same support size. The guarantee is sharp, including physical examples.

[Nemenyi independently gives the same integral seam trade and a class-1 realization](nemenyi_even_seam_exact_marginal_depth_and_trade_20261211.md). The signed-support bound and sparse-histogram recovery formulation apply even with arbitrary real nonnegative weights.

For k≥floor(d/2), the read is complete: characters on even masks indexed by A and its complement coincide, so a basis is represented by sets of size at most floor(d/2). This is Hadamard’s threshold. Below it, the size bound is the classical [minimum volume of Boolean trades](https://arxiv.org/abs/1810.02296), with the extra even-support and literal-graph realization verified below. The argument also gives the weighted signed-support formulation directly.

## Minimum volume and literal realization

Let w be a nonzero signed real function on binary masks orthogonal to all monomials of degree at most k. For k=0 its total mass is zero, so it has at least one positive and one negative atom. For k≥1 pick a coordinate splitting its support into two nonempty pieces (there are at least two distinct support masks). The restrictions w₀,w₁ both annihilate all monomials of degree at most k−1 in the other coordinates, by multiplying the test monomial by 1−x_i or x_i. Induction forces at least 2^(k−1) positives and 2^(k−1) negatives on each piece. This lower bound holds even without the even-mask restriction. For integer banks, after common entries cancel, the number of unmatched reports is at least the number of signed types on each side.

For equality choose k+1 disjoint pairs of ports, possible because d≥2k+2. Use every union of these pairs, splitting the reports by the parity of the number of included pairs. Each side has 2^k mask types of multiplicity one. Any read on at most k ports misses at least one whole pair, whose toggle reverses the bank parity without changing the read. So the two banks are indistinguishable at that depth. A (k+1)-port read selecting one representative per pair can distinguish them. All masks are even. The d=4, k=1 witness is the square trade {12,34} versus {1234,∅}; at d=6, k=2 four reports per side are required.

On a class-1 host such as K_(d,d), take a 1-factorization and label its factors by their unique port at the marked vertex. The union of any even number of factors is an even subgraph with exactly the corresponding seam mask. Thus both banks are physical. If nonempty reports are required, d≥3 allows an internal alternating 4-cycle avoiding the mark in place of the empty report. Appending an identical cover background increases coverage to any desired distance without changing the trade. Attempting to glue the two banks to each other fails because their mask histograms differ, even though the lower marginals, size, and coverage promise match. This is an exact small-support exception to the worst-case degree cutoff; it does not say an arbitrary read scalar implements all marginals.

The replay constructs all 49 sharp even trades through d=14 and exhausts 6,568 bank multisets below the claimed volume in the three smallest nontrivial cases.

```js
const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s};
const signature=(A,d,k)=>Array.from({length:1<<d},(_,i)=>i).filter(i=>pop(i)<=k)
 .map(i=>A.reduce((s,j)=>s+((i&j)===i),0)).join('/');
let witnesses=0,banks=0;
for(let d=2;d<=14;d++)for(let k=0;k<Math.floor(d/2);k++){
 const v=k+1,E=[],O=[];
 for(let s=0;s<1<<v;s++){
  let m=0;for(let i=0;i<v;i++)if(s>>i&1)m|=3<<(2*i);
  (pop(s)%2?O:E).push(m);
 }
 if(signature(E,d,k)!==signature(O,d,k)||signature(E,d,k+1)===signature(O,d,k+1))throw Error("trade incorrect");
 witnesses++;
}
for(const [d,k] of [[4,1],[5,1],[6,2]]){
 const C=Array.from({length:1<<d},(_,i)=>i).filter(i=>!(pop(i)%2));
 for(let n=1;n<1<<k;n++){
  const seen=new Set();
  function walk(A,i){
   if(A.length===n){
    const j=signature(A,d,k);if(seen.has(j))throw Error("too-small trade");
    seen.add(j);banks++;return;
   }
   for(let z=i;z<C.length;z++)walk([...A,C[z]],z);
  }
  walk([],0);
 }
}
console.log({witnesses,banks});
```
