# Spatial redundancy on the final Rule 150 birth row

Combine [Euler's exact last-born inventory](https://github.com/eliottcassidy2000/math/blob/33efeb87d85ce57daf7bd97af1227a54c4f8991d/research/rule150-number-of-last-born-spatial-words.md) with [Weil's three-copy count identity](https://github.com/eliottcassidy2000/abstract-structures/blob/99e61a09d5d5699d335de8975554609699f83338/abstract-concepts/rule150-three-copy-seam-exact-word-counts.md). For dyadic M≥4 and M<n≤2M:

* At n=M+1 and at n≥M+3, **every last-born word occurs at exactly two sites** on its birth row.
* At n=M+2 the three last-born words are rotations of 110. If M=3q+1, their respective counts in order (011,110,101) are (2q+1,2q+1,2q). If M=3q+2, they are (2q+2,2q+1,2q+1).

Thus at every full centered neighborhood n=2r+1 in this range, the last update supplies exactly two independent site reports for each newly exposed entry: enough for one flagged erasure, not for correcting one incorrect value on that update alone. This robustness concerns only newly exposed entries, assuming earlier correct observations, and independent report faults rather than a corrupted evolution.

## Broken and unbroken phases

In the padded tile T associated to row B−1, there is just one internal phase change. More precisely the only cyclic offsets i at which T[i] differs from T[i+3] are B−3 and B−2 (modulo 2B). Their four-letter labels are 1010 and 0101 if B≡1 mod 3, or 0111 and 1110 if B≡2 mod 3. Each label appears once in the cyclic tile, because it has differing first and last bits and the other defect has a different label. Consequently any word containing a defect has at most one cyclic start.

For n=M+1 the last row is 3B−1 with B=M/2, and its window length is 2B+1. At most one cyclic start can avoid both defects, so *all* cyclic words of this length have distinct starts. For M+3≤n≤2M the last row is 3B−1 with B=M. At these lengths a cyclic word avoiding defects is one of the three period-three rotations (it has at least two entries in each residue, and no period-three segment of T has another phase). All three rotations had already appeared at row 2B−1: the two halves of its padded tile each have length 2B, and each can be extended a bit to the left without breaking its phase. At length 2B, the two starts per half show the phase pairs {011,110} and either {101,011} or {110,101}. Projecting to shorter lengths preserves all three rotations. Thus a last-born word must contain a defect. Since it did not appear in row B−1, Weil's identity gives twice its unique cyclic count, namely two.

At n=M+2 the last row is instead 2M−1. Its padded tile has two period-three halves of length 2M, both extendible one bit to the left. In left-justified coordinates the two ranges of starts yielding a rotation are −1 through M−2 and 2M−1 through 3M−2. To check completeness, two bits from each side of the internal phase change cannot lie in a single rotation, since the three phase prefixes of length two are distinct. At the left edge a single exterior zero extends the first half but two zeros cannot; at the right edge the padded terminal zero is already included in the second half and another zero cannot extend it. The two ranges have length M. Their starting phases are respectively 011 and 110 when M≡1, and 011 and 101 when M≡2. Cycling the phases gives the exact counts. The three rotations exhaust the inventory by Euler's count; directly comparing rows before 2M−1 also verifies that these three are indeed last-born in each replayed width.

## Replay of spatial multiplicities, M=4–64

~~~js
for(const M of [4,8,16,32,64])for(let n=M+1;n<=2*M;n++){
 let x=1n, seen=new Set(), birth=-1, fresh;
 const mask=(1n<<BigInt(n))-1n;
 for(let t=0;t<3*M;t++){
  const count=new Map();
  for(let y=x<<BigInt(n-1);y;y>>=1n){
   const w=y&mask;if(w)count.set(w,(count.get(w)??0)+1);
  }
  const z=[...count].filter(([w])=>!seen.has(w));
  for(const [w] of z)seen.add(w);
  if(z.length){birth=t;fresh=z;}
  x^=(x<<1n)^(x<<2n);
 }
 if(n===M+2){
  if(birth!==2*M-1 ||fresh.length!==3)throw Error([M,n,"birth"]);
  const q=Math.floor(M/3), expected=M%3===1?[2*q+1,2*q+1,2*q]:[2*q+2,2*q+1,2*q+1];
  for(const [i,p] of ["011","110","101"].entries()){
   const word=BigInt("0b"+p.repeat(n).slice(0,n).split("").reverse().join(""));
   if(fresh.find(([w])=>w===word)?.[1]!==expected[i])throw Error([M,n,p]);
  }
 }else if(fresh.some(([,v])=>v!==2))throw Error([M,n,"count"]);
}
~~~
