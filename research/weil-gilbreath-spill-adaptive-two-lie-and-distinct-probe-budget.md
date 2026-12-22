# Free Gilbreath spill certificates: exact two-lie feedback and no-reread one-lie barrier

**PROVED**, in the same free parity-cone model as Parmenides's 59/67-one record bit-budget analysis. This certifies a particular genuine spill with exactly w ones against all windows of weight <w. It does not classify every possible high-weight window, and no primality promise is used. Queries are arbitrary binary linear forms on the raw parity window, pulled back through the unit-triangular Pascal map if necessary. A reread means a fresh independently corruptible reply to a previously selected linear form.

[Hardy's December 13 theorem](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/research/hardy_gilbreath_adaptive_one_lie_cooling_certificate_20261213.md) already proved the adaptive one-lie optimum w+2. The new results are the exact TWO-lie feedback value, the arbitrary-e honest-prefix lower bound, and the exact difference between repeated and distinct physical probes.

Let r(w) be the least r with 2^r >= w+r+1. With repeated linear probes permitted:

    no lie: w;
    one lie: w+2;
    TWO lies: w+r(w)+2.

For w>=3 and no repeated probe: if all w positions are the entire input, one lie costs exactly w+3; if at least one extra input position is available, it costs exactly w+2. The outside-position trick is valid against all below-weight alternatives, not just deletion-only ones.

Thus the genuine 59-one and 67-one spills have exact adaptive two-lie costs 68 and 76; the one-lie costs are 61 and 69, versus the earlier fixed one-lie banks 66 and 74. The actual spills have spare input positions, so the one-lie adaptive optimum does not require an identical physical probe. These are bit budgets, not counts of nonbinary block receipts.

## 1. General honest-prefix lower bound
Follow the target's truthful transcript of any algorithm whose worst-case target accepting cost is t with at most e lies. Restrict every query to the w named true-one coordinates, and normalize reports by their target values. Every nonzero deletion vector d in F2^w makes an invalid tape. After t-e truthful queries, EVERY such d must already disagree in >=e+1 positions. Otherwise an invalid tape can give this prefix using <=e lies; in the remaining <=e queries, give truthful answers of that invalid tape. This continuation is realizable by the genuine target by spending at most e lies, and the invalid tape spends no further lies. The two cases follow the same adaptive branch, so certification is impossible. If the truthful path stops earlier, the same argument applies at its earlier endpoint (or extend with harmless zero queries for the length comparison).

Consequently the first t-e query rows form a **binary linear code of dimension w and minimum distance >=e+1** on the deleted-support vector. In particular
    t >= e + n_linear(w,e+1),
where n_linear is the least length of a binary linear code of dimension w and the stated distance. For e=1 the minimum length is w+1 (even parity); for e=2 it is w+r(w), by the sphere bound and shortened Hamming construction. This lower bound charges the remaining target lie budget AFTER a truthful prefix, not a fixed-bank assumption. It applies to any adaptive strategy, with unrestricted XOR probes and no assumptions about how the query choices are computed.

## 2. Exact two-lie upper bound
Start with w singleton support reads plus the r(w) systematic check rows of a shortened Hamming code. Truthful normalized codewords have distance >=3. Write y for the reported codeword and k=wt(y). A true target can have k<=2.

- k=0: certify outright, as no nonzero codeword can be within two errors.
- k>2: reject rather than certify.
- k=1: any nonzero codeword c within distance two of y has weight 3 and contains the indicated error coordinate i. Such a tape has already spent both lies. Independently repeat the i-th linear form twice. It must return 1 both times on the invalid tape, whereas the target has at most one lie left. Certify iff the two new answers are not both 1.
- k=2: any nonzero codeword c within distance two of y has weight 3 or 4 and contains both indicated coordinates (otherwise the distance is >=3). Such a tape has at most one lie left. Repeat either indicated linear form twice. The invalid tape cannot return 0 twice; the target has spent both lies, and returns 0 twice. Certify iff both are zero.

All normalized comparisons involve the known expected target responses. This uses w+r(w)+2 queries at worst, equal to the lower bound. For invalid windows with outside ones, their support deletion pattern is still nonzero (otherwise they would have weight >=w); all upper-bound probes here involve only the target support. No assumption that those outside bits vanish is needed for the two-lie repeated protocol.

## 3. One lie with distinct physical probes: lower bound when the support fills the input
Suppose n=w and no repeated linear form is allowed. For a putative w+2 accepting budget, follow the truthful path to the first full rank w. It must be reached by query w: if first achieved at q>=w+1, take a nonzero deletion vector in the preceding kernel that changes query q. Give a lie at that query on the genuine target. The invalid tape matches every reported answer through q truthfully; with at most one remaining query it can use its one lie to imitate any genuine continuation. Contradiction. Hence the first w queries on the truthful path are independent.

After their truthful answers, each deletion d_j with first-w syndrome e_j is still a possible invalid tape, with its lie spent. At query w+1, the target still has its one lie available. The chosen linear form must differ on EVERY d_j, or after a truthful answer some invalid tape survives and the single remaining response cannot certify. In coordinates of the first w independent queries this uniquely forces their total parity. If its answer is corrupted, every d_j now matches truthfully and the last linear form must AGAIN differ on every d_j. This forces exactly the same linear form as query w+1, forbidden when n=w. Thus w+3 is necessary.

Upper bound for w>=3: query the w singleton bits. If exactly one discrepancy at i, ask two different pair parities {i,j1},{i,j2}, with j1,j2 distinct others. A one-deletion alternative at i must lie on both to pass; a two-deletion alternative containing i has already spent its lie and hits at least one pair. Target has spent its lie and must give both expected values. If no singleton discrepancy, query parity of ALL support. Expected answer certifies. Wrong answer means the target spent its lie and the only invalid survivors are the singleton deletions. Use two distinct proper subsets, each size>=2 and together covering the support (for w=3 use overlapping pairs). Target passes both, whereas each surviving invalid deletion fails at least one truthful query. All probes are distinct. Cost <=w+3.

If n>w, the wrong full-parity reply branch needs only one more distinct physical probe: XOR the entire support plus one chosen outside coordinate. A below-threshold alternative with all singleton reports truthful except one and its lie spent has exactly one missing hit, hence *no* outside ones. This new probe detects it even though the raw form is distinct. Target matches it exactly. The other branch already used distinct pairs, so w+2 suffices and the general lower bound is sharp. We do not claim the distinct-probe small-w formula for w=1,2.

## 4. Three fresh archive mechanisms
- [Row172 adaptive independent parity repair](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/research/euler-row172-adaptive-one-parity-repair.md): a supplemental answer is an actual new physical response, not the parity of its previous corrupted reports. This is essential to the repeat and outside-coordinate trick.
- [Six-tick Rule30 adaptive Nim advice](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/05-knowledge/results/rule30_initial_advice_adaptive_nim_parity_five_optimal_20261211.md): a fixed linear sketch and an adaptive XOR decision tree have different capacities; here the second lie is charged to the honest-prefix code and two actual followup queries.
- [Tate partial-support cactus repair](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/research/tate-dyadic-one-lie-partial-support-cactus.md): physical isolation of outside coordinates changes the optimum; here one extra coordinate permits a raw-distinct equivalent check, but only after the below-weight implication forces that coordinate zero.

## 5. Exact replay
47292 checks of every deletion vector for w=1..8 and every up-to-two-error set on the complete possible query timeline; 1000 systematic code column checks through w=1000. Also independent small adaptive minimax for one lie w=1..4 confirms repeated budgets w+2 and distinct w+3 for w>=3.
```js
function bank(w){let r=1;while(2**r<w+r+1)r++;let cols=[];for(let j=1;j<2**r&&cols.length<w;j++)if(j&(j-1))cols.push(j);let rows=Array.from({length:w},(_,i)=>1n<<BigInt(i));for(let j=0;j<r;j++)rows.push(cols.reduce((a,x,i)=>a|((x>>j&1)?1n<<BigInt(i):0n),0n));return{r,rows,cols}}
function parity(x){let p=0;for(;x;x&=x-1n)p^=1;return p}
let checks=0,codes=0;
for(let w=1;w<=1000;w++){let {r,cols}=bank(w);if(cols.length!==w||new Set(cols).size!==w||cols.some(x=>!(x&(x-1))))throw Error("code");codes++}
for(let w=1;w<=8;w++){let {r,rows}=bank(w),t=rows.length;let es=[[],...Array.from({length:t+2},(_,i)=>[i])];
 for(let i=0;i<t+2;i++)for(let j=i+1;j<t+2;j++)es.push([i,j]);
 for(let d=0n;d<1n<<BigInt(w);d++)for(let E of es){
  let y=rows.map((q,i)=>parity(d&q)^Number(E.includes(i))),k=y.reduce((a,b)=>a+b,0),ok;
  if(k===0)ok=true;else if(k>2)ok=false;else{let q=rows[y.indexOf(1)],s=parity(d&q)^Number(E.includes(t)),u=parity(d&q)^Number(E.includes(t+1));ok=k===1?!(s&&u):!(s||u)}
  if(ok!==(d===0n))throw Error("two-lie protocol");checks++
 }
}
console.log({codes,checks,records:[59,67].map(w=>({w,fixed1:bank(w).rows.length,adaptive1:w+2,adaptive2:bank(w).rows.length+2,distinctFullSupport1:w+3}))});
function minimax(w,noRepeat){let N=1<<w,full=(1<<N)-1,mask=[];for(let q=1;q<N;q++){let M=0;for(let x=0;x<N;x++)if(parity(BigInt(q&x)))M|=1<<x;mask[q]=M}
 let memo=new Map;function f(A,B,used,t){if(!((A|B)&1))return true;if(((A|B)&~1)===0)return true;if(!t)return false;let k=[A,B,noRepeat?used:0,t].join();if(memo.has(k))return memo.get(k);
 for(let q=1;q<N;q++){if(noRepeat&&(used>>q&1))continue;let M=mask[q],U=used|1<<q;
 if(f(A&~M,(B&~M)|(A&M),U,t-1)&&f(A&M,(B&M)|(A&~M),U,t-1)){memo.set(k,true);return true}}
 memo.set(k,false);return false}
 let ans={};for(let t=w+1;t<=w+3;t++){ans[t]=f(full,0,0,t);if(ans[t])break}return ans
}
for(let w=1;w<=4;w++)console.log(w,minimax(w,false),minimax(w,true));
```
