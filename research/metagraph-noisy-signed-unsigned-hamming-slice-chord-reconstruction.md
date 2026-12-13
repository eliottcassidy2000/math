# Exact chord reconstruction with one or two wrong replies

This is the noisy extension of the [topology-history and interval-parity fusion](metagraph-topology-interval-parity-exact-flux-query-budget.md). The history and flux supplied to the decoder are exact; an adversary may answer up to t of the *extra raw chord queries* incorrectly. Repeating a chord is allowed. We restrict to charts where all k unresolved span toggles affect the whole jump (e.g. any blue chart), so learning them is equivalent to learning the full board. The arithmetic reduces exactly to coordinate queries on k bits, allowing orientation of each bit toward increasing flux.

**Result.** With 1≤b≤k−1, the minimax number of queries for a known weight b, for t=1 or 2, is
`k−1 + t(1+max(b,k−b)).`
With two adjacent allowed weights b,b+1, 0≤b<k, it is
`k + t(1+max(b+1,k−b)).`
These expressions are lower bounds for every t≥0, and sharp also at t=0. The one-hot slice and the zero-or-one family attain the respective expressions for every t. A degenerate single given weight 0 or k requires no queries.

For example, at the central odd blue chart k=n−4 and |J|=1, the magnitude-only reader must allow the two adjacent central layers. A signed reader knows which layer. For odd k≥3, taking magnitude instead costs exactly one extra worst-case read even with one or two lies. These are costs *after* the prior silent spectra are given, not costs of collecting their data.

## Adversary lower bounds for every t

For a fixed weight b, answer one on the first b−1 distinct labels queried. Before that phase ends two possible completions remain even without lies. Fix those bits at one and reply zero on all other labels. There are z+1 possible singleton positions among the remaining bits, z=k−b. Along this transcript, a singleton is still possible until its coordinate receives t+1 zero replies. Just before eliminating the penultimate candidate i, at least z−1 others have already received t+1 zero replies; i has t and the final candidate j has q≤t. Thus at least (b−1)+(z−1)(t+1)+t+q queries have been spent. The two remaining worlds give opposite answers only at i and j. Answering as i for the next t−q distinguishing questions leaves both worlds possible; one further question is needed. This gives k−1+t(z+1), and complementing the bits gives the same argument with b and z swapped.

For adjacent layers first fix b queried labels at one, then use the zero transcript on the z=k−b others. The all-zero remainder is always possible. Just before eliminating the last singleton candidate i, that coordinate has t replies and all others at least t+1. The singleton has exhausted its lies but the all-zero remainder has all t left. Their final distinction therefore needs t+1 more queries, giving k+t(z+1). Apply bit complement to obtain the maximum. This adversary still applies to interleavings and repetitions.

For a genuine singleton over g bits, test coordinates in order until either t+1 zeros rule one out or t+1 ones identify it; infer the last coordinate if necessary. The cost is at most (t+1)(g−1)+t, since each finished coordinate adds exactly t+1 truthful replies plus any lies spent there. For zero-or-one, treat the last coordinate explicitly too, giving (t+1)g+t. Both match the lower bounds.

## Fixed weight: matching protocols for one and two lies

Read all k bits once. Let h be the reported number of ones.

* **One lie.** If h=b the first pass is truthful. If h differs by one, exactly one bit of the appropriate reported color must be corrected; the lie has been spent, so search that group, leaving its final member to inference. Its size is at most max(b,k−b)+1, giving the bound.
* **Two lies, h differing by one.** Parity of the discrepancy shows precisely one error was made in the first pass. The singleton correction in the same group has at most one remaining lie. Its sharp g-coordinate budget is 2g−1, giving at most 2max(b,k−b)+1 extra reads.
* **Two lies, h differing by two.** There are exactly two corrections within one color group and no more lies. Query all but one there, at cost at most max(b,k−b)+1.
* **Two lies, h=b.** The report is either entirely correct or wrong at one bit of each color, with no lies left in the second case. Query the reported ones until the first discrepancy (if none, the board is as reported). Ask that bit twice more. Both discordant answers establish a genuine swap; any agreement with the original report rules out the swap. For the swap locate the other bit among the reported zeros, leaving its last candidate implicit. This uses at most b+2+(k−b−1)=k+1 extra reads, at most 2max(b,k−b)+1.

## Adjacent layers: matching protocols

Write M=max(b+1,k−b), and read all k bits once. If the reported weight lies outside the two layers, any one or two errors are corrections within a single color group. For one lie, the correction is a truthful singleton search. For two lies and distance two from the nearest layer, it is a truthful two-correction search. At distance one, there are either one or two corrections, with at most one remaining lie, in a group of size g≤M+1. The one-lie adjacent-layer procedure below costs at most 2g when g≥3; for g≤2 direct reconstruction costs at most five. All cases fit 2(M+1) extra reads (k≥2; for k=1 the ordinary majority bound is exact).

If h lies inside the allowed layers, bit-complement to take h=b. Let Z be the q=k−b reported zeros and A the b reported ones.

**One lie.** The report is either true or has one missed one in Z and the lie has been spent. Scan Z once. A discrepancy might be a newly spent lie or the actual correction; requery that coordinate once, when both remaining worlds have spent their lie. At most q+1 extra reads suffice.

**Two lies.** Scan Z once; let ell be the number of reported ones on this scan. The only possibilities for the true board are the original report, one correction in Z, or a swap involving one in Z and one in A.
- ell=0: a true missed one in Z must already have used both lies, and a swap is impossible. Scan Z again; at its first reported one, query that coordinate up to twice more to distinguish a true correction with no lies left from the original report with at most two lies. If the second scan is all zero, the original board is correct. At most 2q+2 extra reads altogether.
- ell=2: the original report or a correction at one of these two positions is possible; all lies are spent. Query the two coordinates once. A swap cannot yield ell=2.
- ell=1: call the marked zero j. Both the original board and the single correction at j have at most one lie left. A swap uses j and some bit of A, with no lie left. Query j twice: two zeros imply original; a split excludes a swap and a third query distinguishes the first two cases. Two ones exclude the original; scan A until the first discrepancy and repeat that bit once to distinguish a true swapped bit from a late lie. If no discrepancy there is no swap. This uses at most q+b+3 extra reads, at most 2M+2 since M≥ceil((k+1)/2).

Thus the upper bounds meet the adversary bounds. More than two lies in nonextreme layers is not classified here.

### Connections

- The old signed/unsigned topology proof uses a no-error Hamming slice. Here one wrong reply turns extremal layer ambiguity into a quantitative search adversary rather than merely a counting argument.
- [Hardy's fault-tolerant color decision](https://github.com/eliottcassidy2000/math/commit/e3de7a53a3283314bf7d53ded855f70561bb9400) only decides a parity-defined color, not the actual toggles; the lower-bound singleton subgame links the mechanisms without identifying the tasks.
- The [exact cut-history certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1797124931841369) reconstructs a topology using one witness per qualifying interval. This result instead charges repeated reads of particular span labels and does not make a lower-bound claim against general aggregate interval queries.

### Exact replay

```js
function solve(n,weights,t=1){
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const words=Array.from({length:1<<n},(_,x)=>x).filter(x=>weights.includes(pc(x)));
const all=(1n<<BigInt(words.length))-1n,q=Array.from({length:n},(_,j)=>words.reduce((a,w,i)=>a|(BigInt(w>>j&1)<<BigInt(i)),0n)),cache=new Map();
function check(a,depth){
const all=a.reduce((x,s)=>x|s,0n);if(!(all&(all-1n)))return true;if(!depth)return false;
const key=a.join(',')+';'+depth;if(cache.has(key))return cache.get(key);
cache.set(key,false);
for(const z of q){const yes=a.map((s,i)=>s&z|(i?(a[i-1]&~z):0n)),no=a.map((s,i)=>s&~z|(i?(a[i-1]&z):0n));
  if(yes.every((r,i)=>r===a[i])||no.every((r,i)=>r===a[i]))continue;
  if(check(yes,depth-1)&&check(no,depth-1)){cache.set(key,true);return true;}
}
return false;
}
for(let d=0;d<(t+1)*n+t+1;d++)if(check([all,...Array(t).fill(0n)],d))return d;
}
const assert=b=>{if(!b)throw Error('failed')};
let cases=0;
for(let k=2;k<=6;k++)for(let t=1;t<=2;t++){
 for(let b=1;b<=Math.floor(k/2);b++){assert(solve(k,[b],t)===k-1+t*(1+Math.max(b,k-b)));cases++;}
 for(let b=0;b<Math.ceil(k/2);b++){assert(solve(k,[b,b+1],t)===k+t*(1+Math.max(b+1,k-b)));cases++;}
}
for(let k=2;k<=4;k++)for(let t=3;t<=4;t++){
 assert(solve(k,[1],t)===(t+1)*k-1);
 assert(solve(k,[0,1],t)===(t+1)*k+t);cases+=2;
}
console.log({minimaxCases:cases});
```
