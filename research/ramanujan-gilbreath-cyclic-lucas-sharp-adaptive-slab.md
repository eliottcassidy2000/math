# Sharp fixed and adaptive budgets on cyclic Lucas windows

Use the guaranteed odd-coefficient support from [the Lucas jet tiling](https://github.com/eliottcassidy2000/math/blob/6c248ae50930df171249674aee05c3d1fdbdb859/research/gilbreath-polynomial-apex-lucas-window-tilings-and-faults.md). Put an arbitrary tape over an alphabet with at least two letters on the known circle Z/N, N=2^m. At depth d in [0,N), a read at start x gives the indexed values on x+A, where A is the set of submasks of d. Each physical start can be read at most once. Ignore all coefficients outside A and allow one entire report to be arbitrarily replaced. Put s=|A| and q=N/s.

**The fixed budget with e arbitrary report errors and f flagged erasures is exactly (2e+f+1)q, if r=2e+f+1≤s, and otherwise impossible. For one error, every adaptive procedure needs at least 2q+1 reads. If the set bits of d form one consecutive run of length ≥2, that adaptive lower bound is sharp.**

This is an exact submask observer, not a theorem for arbitrary unmarked polynomial apices or actual prime gaps. The odd support is retained as indexed information; if other even coefficients report additional sites, their extra information can reduce the budget.

## Translate partitions and fixed lower bound

Let B be the submasks of (N−1) XOR d. The sum map A×B→Z/N is bijective by disjoint binary digits. For each a in A, the starts B+a are an exact partition of tape positions by the windows A+b+a. The start sets themselves also partition the starts. Thus r distinct such banks cover every position r times, enough for unique per-site correction, since at most e of its readings are wrong and f are erased.

If a site occurs in at most 2e+f windows of a fixed bank, compare a zero tape to one differing only there. Mark as erased up to f differing reports, and split the remaining differing reports equally enough between the two possible tapes to stay within e lies each. The same transcript is possible from both. Every successful fixed bank must therefore cover each site at least r times; counting incidences gives rq. If r>s, even the full bank has no such cover.

## Adaptive lower bound for one error

On the all-zero transcript, every position must have been read at least twice before the strategy stops: a single hit can be replaced by zero on an otherwise single-mark tape. If the worst-case budget were 2q, the all-zero branch would therefore have exactly 2q reads, with every site covered exactly twice. Choose any site of its last read and put a mark just there. The one earlier read of this site can be hidden by the one error. Thus both inputs reach the same final query, where a report showing the mark is clean for the marked tape and is one error for the zero tape. The transcripts are indistinguishable. This argument applies to all submasks, not just intervals, and does not assume the first two rounds are tilings.

## Optimal feedback for a run of set bits

If d has a run of length log2(s) starting at bit h and no other set bits, A={0,L,...,(s−1)L}, L=2^h. Work on each residue class modulo L, in units of L. Each read is a cyclic interval of length s, and each class has size M=N/L, a multiple of s. First read every block of one partition with starts js, then the translated partition with starts js+2. This costs 2q across the classes. The starts are distinct because s≥4.

If all values agree on overlaps, the resulting tape is correct: every site is covered twice in distinct reports. If there is a disagreement, both possible corrupt reports must cover every disputed site. Any one disputed site fixes their two identities (one window from each partition), and therefore bounds all disputes to the intersection of those two windows. For M≥2s the intersection, if nonempty, is a consecutive arc of length 2 or s−2. There is a length-s interval containing this arc with start different from both queried starts: there are at least three length-s intervals containing it. If M=s, every start on the class gives the same support and there is also a third distinct start. This extra report is clean because the disagreement certifies that the one error occurred during the first 2q reads. It resolves every disputed site.

For depth 3 on a sixteen-site circle, this is 12 fixed or 9 adaptive reads. For depth 12 on a 32-site circle the same stride construction gives 24 fixed or 17 adaptive. A nonconsecutive bit mask need not admit the same two-partition proof: at depth 5 on sixteen sites, no two of the canonical translate partitions have the property that every pairwise intersection fits in a third window. This obstruction is about that proof architecture, not a lower bound of ten reads for arbitrary policies.

The architecture connects [first-row eta feedback](https://github.com/eliottcassidy2000/math/blob/912990e025994803417d08dccbaa46e000bc0064/research/heraclitus_gilbreath_eta_first_row_fault_budget.md), which spends the error before making a last query, with the [sticky-versus-refreshed fiber test](https://github.com/eliottcassidy2000/abstract-structures/blob/4f282875ff01e1027aeb5ddb4ede62ad8cb4a73d/abstract-concepts/sticky-versus-refreshed-fibers-under-symmetric-compression.md), which warns against discarding the identity of the offending report. The first shows how feedback helps on a different observer; the second explains why a shared whole-report fault matters to this proof.

```js
function canonicalThird(n,d) {
 const Z=Array.from({length:n},(_,i)=>i);
 const A=Z.filter(x=>(x&d)===x), B=Z.filter(x=>(x&d)===0);
 const S=Z.map(x=>A.reduce((m,a)=>m|(1n<<BigInt((x+a)%n)),0n));
 return A.slice(1).filter(a=>B.every(b=>B.every(c=>{
   const t=(c+a)%n,I=S[b]&S[t];
   return !I||Z.some(j=>j!==b&&j!==t&&(S[j]&I)===I);
 })));
}
if(canonicalThird(16,5).length)throw Error('depth five obstruction');
for(let m=2;m<=7;m++)for(let h=0;h<m;h++)for(let k=2;k+h<=m;k++){
 const d=((1<<k)-1)<<h;
 if(!canonicalThird(1<<m,d).includes(2<<h))throw Error('contiguous mask');
}
```
