# Two compiled banks save exactly four probes on the lane-plus-one burst

Consider [the compiled winding-read menu](https://app.slack.com/archives/C0CR5PHT4LR/p1797076269203459) in the four-hub phase code. There are m columns per side, L=4m positions per lane, and 4L physical sites. After an erasure burst of length L+1 is disclosed, choose one of **two** previously fixed probe banks. The chosen bank must recover the sector with one adversarial error, equivalently have inter-sector distance three on surviving reads.

**The exact minimum of the larger bank size is 16m−4. There are exactly 4m unordered optimal menus.** For the 128-site board this is **124 probes per bank and 32 possible two-bank menus**. For comparison the single-bank optimum is 128, while at the fully adaptive floor of 48 probes the range of burst starts needs 64 precompiled banks. These are phase-code read budgets, not prime-gap results.

## Reduction to partial sides

Collapse the periodic burst starts modulo 2L, since a complete read pair has physical sites L×2 apart. For each start residue j modulo L, the two starts j,j+L kill the same side (the residue of j mod four), in the one doubly-hit column. Every other side contributes at most one. A successful bank must therefore recover all three surviving sides; each requires a complete surviving pair in every column.

Ignore unpaired probes. A side is full, partial if at least one pair is read in every column but not both everywhere, and inactive otherwise. A partial side's weak columns have a single read pair, represented by one vulnerable mark per weak column in the start circle of length 2L. That side is usable on its own killed residue automatically, since it is not needed. Else an avoiding burst must miss every weak mark. For n≥1 weak columns the successful starts for this partial side, before allowing its killed residue, are a single interval of at most L+3−4n consecutive positions. To see this, the cyclic mark gaps are at least four; a burst of length L+1 fits in at most one gap since two such gaps cannot fit on the 2L-circle. The largest gap is at most 2L−4(n−1), so the stated interval bound follows. If no gap is long enough, the interval is empty. In particular only one of j,j+L can work on a surviving partial side.

## Two banks force adjacent weak columns

Consider menus with at most 16m−4 reads per bank; in particular no bank is all full. If one bank has an inactive side, it cannot cover any starts in the three other killed-side residues. The other bank would have to cover both lane phases on each of those residues, impossible unless it is all full: a surviving partial side blocks at least one phase. Hence both banks have all sides active.

If a partial side in one bank has n≥2 weak columns, the complement of its interval projected modulo L is a contiguous gap of length at least five (or the whole circle if empty). This gap meets all four killed residues. On any of these cuts other than that side's own killed residue, this bank covers neither lane phase. The other bank can cover both phases only when *all* of its partial sides are killed, at best on a single residue. There is a cut in the gap avoiding both exceptions, a contradiction. So every partial side has exactly one weak column and costs 4m−2. Each bank therefore has at least two partial sides to achieve the proposed budget.

With at least two partial sides each bank succeeds on at most one phase of every cut j mod L. Both must succeed on exactly one, with opposite phases. Consider any two partial sides whose weak columns have positions a,b mod L. At cuts other than a,b, their individual choices of surviving lane phase agree on one open arc between a and b and disagree on the other: each interval of L−1 starts changes its choice across its own excluded cut. On any disagreement cut at which both sides survive the erasure, this bank cannot work. Every nonempty open arc between a,b contains a residue different from both a and b mod four: for an arc with one interior cut this is its middle residue; for a longer arc it follows from the first two interior cuts. Hence the disagreement arc must be empty. The weak columns are adjacent on the L-cycle. This holds pairwise for the partial sides, so there are exactly two of them and each bank uses 16m−4 probes.

For a concrete pair, let weak columns have marked positions 0 and 1 on the collapsed circle and fill all other pairs. The success interval is exactly starts 1 through L: starts 2 through L−1 avoid both marks, and the two endpoint starts kill the corresponding missing side. Shift the two marks by L in the other bank to cover the complementary interval. Translating gives one bank for each of the 2L possible intervals of length L. Conversely every optimal bank has adjacent weak columns with the relative lane choices aligned along the empty disagreement arc, so is one of these translations. Each has exactly one complementary partner. This gives L unordered menus.

## Exact replay

Enumerates all single-weak-column choices in each partial side for m=1 through 10; directly checks the half-coverage profiles, the uniqueness of each interval, and complementary pairing. The preceding reductions exclude every bank with two or more weak columns, even though those banks are not enumerated.

```js
function check(m){
 const L=4*m,N=2*L, bit=i=>1n<<BigInt(i),full=(1n<<BigInt(N))-1n;
 const hm=Array.from({length:N},(_,j)=>{
  let out=0n;for(let t=0;t<N;t++)
   if(t%4===j%4||(t-j+N)%N>0&&(t-j+N)%N<L)out|=bit(t);
  return out;
 });
 // Its relevant half-coverage condition: exactly one representative
 // of every pair {t,t+L}.
 const half=(1n<<BigInt(L))-1n, good=M=>(M^(M>>BigInt(L)))&half;
 const V=new Map();
 function go(i,M,n){
  if(i===4){
   if(n<2||good(M)!==half)return;
   if(n!==2)throw Error("three partial sides");
   V.set(M,(V.get(M)??0)+1);return;
  }
  go(i+1,M,n);
  for(let j=i;j<N;j+=4)go(i+1,M&hm[j],n+1);
 }
 go(0,full,0);
 for(let k=0;k<N;k++){
  let T=0n;for(let t=0;t<L;t++)T|=bit((k+t)%N);
  if(V.get(T)!==1||V.get(full^T)!==1)throw Error("interval");
 }
 if(V.size!==N)throw Error("count");
}
for(let m=1;m<=10;m++)check(m);

```
