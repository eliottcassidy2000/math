# Signed Pascal chambers transfer the adaptive one-lie bound to exact apex

Continues [Shannon's exponential bridge ledger](https://github.com/eliottcassidy2000/math/blob/068c0012377535c6062feb6e72160ce6fcc1980e/research/shannon-interval-adaptive-one-lie-exponential-bridge-ledger.md) and [Neményi's common-anchor zero-test lower bound](https://github.com/eliottcassidy2000/math/blob/5d5d326fbe56076aeba27fd75c599c0948c8059f/research/nemenyi-gilbreath-adaptive-zero-test-common-anchor.md). The first proved an unrestricted full-height lower bound, the second treated clean adaptive zero-test feedback. Here the exact integer apex itself retains all the candidate distinctions in the one-lie adversary, in a single chamber.

**Theorem.** For unrestricted positive integral tapes of L gaps, with trusted span, for every 4≤L≤28, exact apex with one silent lie/no physical reread has the same worst-case adaptive count as full-height reconstruction: n−1+R, R=min{r:2^r≥n+r}, where n is the number of quotient sites after authenticating intervals. This applies when n≥4. Without free span (including arbitrary trusted blocks), the same holds for L=4,...,28 except L=15, for which this particular chamber test failed. More generally the result holds for any L with the signed Pascal certificate below, uncontracted or fused as appropriate. The same lower bound for actual consecutive-prime windows is **conditional on Dickson**. It is a result for the exact integer apex, not for the binary zero predicate, not a leading-wall proof.

## 1. One chamber separates all nested steps

Number physical prefix heights H_0,...,H_L, H_0=0. Let m=L−2. Choose w_i=epsilon_i binom(m,i), i=0,...,m, with epsilon_i in {−1,+1}. Define c by
c_i += w_i, c_(i+1) -= 2w_i, c_(i+2) += w_i
for every i. The sum of the c_j is zero. If span is trusted, merge c_L into c_0. A certificate is that no nonempty subset of the remaining nonground coefficients sums to zero. Equivalently no proper nonempty subset of all quotient coefficients has zero sum. For any subsequent trusted contraction this property is preserved because each new subset corresponds to a union of old sites.

Realize this as an exact integer chamber: choose q a positive common residue modulus (for prime lifting choose a multiple of 12 and the primorial through L+1). Pick A=q*2^(L+5). Start with gap G_0=A*2^L. Recursively set G_(i+1)−G_i = epsilon_i (−1)^(m−i) A 2^i. All G_j are positive. The first absolute difference row is A times successive powers of 2, whose every subsequent forward difference is positive. Thus throughout the closed box |delta H_j|≤q, the first absolute signs and all subsequent signs are unchanged: the first row perturbation is bounded by 4q and each higher difference at most doubles it. Every base comparison has margin at least A. The apex is affine in that box, with derivative exactly c.

In particular any distinct nested nontrivial q-step states, even after normalizing at the ground, have unequal exact apex. A proper component translation by q within the box also changes it. The baseline output is positive, and the box stays inside a strict chamber; it is not a binary zero-test reduction.

## 2. Transfer Shannon's lower bound

Use the finite packet of all shifts H_j+q*h_j with h_j in {−1,0,1}, h_0=0, and h constant on each trusted component. Consider the deterministic algorithm on the honest base. A disconnected honest query graph leaves an indistinguishable component translation; a bridge leaves such a translation with that single bridge report false. Both change the apex. Hence n−1 joins occur and all joining edges eventually stop being bridges.

At the i-th redundant read of the honest path let b_i be the number of bridges it kills. Supply the base answer plus q instead. Its b_i+1 compatible candidates (the unchanged base or a shore shift across each bridge) are nested q-step states, with possible common translation. The shifts normalize into the packet. Every later join can be answered at the baseline difference, extending the marked step from the attachment vertex; unmarked components may be kept constant relative to baseline until joined. Each subsequent redundant read has at most two possible answers, since the difference between any two nested threshold functions is a single interval indicator in the candidate index. The surviving candidates have distinct apex by the subset certificate.

If any component remains unjoined, translate it relative to the rest, preserving the packet and transcript; if the marked component itself is disconnected from the ground, its two levels can be shifted from 0,q to −q,0 (or vice versa). This also changes apex. So even on the falsified branch the final graph must be connected. At least ceil(log2(b_i+1)) additional redundant reports are necessary, just as for full reconstruction. If T=n−1+R total reads, then b_i≤2^(R−i)−1 for every i. Their sum is n−1, forcing 2^R≥n+R. The full-height cycle policy of Shannon is an upper bound for scalar exact apex and gives equality.

## 3. Prime realization is conditional, finite, and packet-wide

Every packet tape has positive integer gaps divisible by q. Its finite list of physical prime offsets P_j=2H_j is admissible: at primes ≤L+1 it occupies only residue 0, and at larger primes it cannot exhaust the residues. For *each tape separately*, assign a distinct prime larger than its span to each unused offset, and impose by CRT that that translated unused position be divisible by its assigned prime; all designated offsets remain nonzero modulo that guard. Impose the same starting residue 1 mod 12 on every tape and nonzero residues at primes ≤L+1. The resulting designated linear forms constitute an admissible tuple: at guard and small primes all forms are nonzero, elsewhere their count is smaller than the modulus prime. Dickson gives arbitrarily large translates with precisely the designated primes and every intervening integer composite. There is no requirement that their translates coincide, since the data consists only of interval differences and the same authenticated residues, not absolute start prime. The finite packet can therefore be lifted all at once as a set of possible inputs, preserving every adaptive response and side-information label. This is conditional on Dickson, not an actual prime search or an unconditional prime lower bound.

## 4. Exact sign certificates through 28 gaps

The mask bit i=1 sets epsilon_i=-1; its missing high bit i=m is +1. Each row is [uncontracted, fused endpoint] (null means no certificate supplied, not failure of all possible chambers).
```js
const masks={"3":[null,0],"4":[2,2],"5":[2,2],"6":[4,2],"7":[4,4],"8":[8,8],"9":[44,18],"10":[16,16],"11":[16,16],"12":[32,32],"13":[32,32],"14":[64,64],"15":[null,144],"16":[336,336],"17":[128,128],"18":[35754,802],"19":[96602,85696],"20":[193662,256698],"21":[465670,138496],"22":[686986,1024],"23":[187072,642212],"24":[1002864,1711400],"25":[1799896,2077880],"26":[4096,4096],"27":[12704812,24425656],"28":[41639888,20882422]};
function coeff(L,s,fuse){
 let m=L-2,b=[1];for(let i=1;i<=m;i++)b.push(b.at(-1)*(m-i+1)/i);
 let c=Array(L+1).fill(0);
 for(let i=0;i<=m;i++){let w=b[i]*((s>>i)&1?-1:1);c[i]+=w;c[i+1]-=2*w;c[i+2]+=w}
 if(fuse){c[0]+=c[L];c.pop()}return c;
}
function zeroFree(c){
 let v=c.slice(1),h=v.length>>1,A=new Set(),B=[0];
 for(let i=0;i<h;i++)B.push(...B.map(x=>x+v[i]));
 for(let i=1;i<B.length;i++){if(B[i]===0)return false;A.add(B[i])}
 B=[0];for(let i=h;i<v.length;i++)B.push(...B.map(x=>x+v[i]));
 for(let i=1;i<B.length;i++)if(B[i]===0||A.has(-B[i]))return false;
 return true
}
for(let [L,row] of Object.entries(masks))for(let f=0;f<2;f++){
 let s=row[f];if(s===null)continue;let c=coeff(+L,s,Boolean(f));
 if(!zeroFree(c)||c.reduce((a,b)=>a+b,0)!==0)throw Error("subset");
}
// Genuine obstruction for this first-sign/all-positive-tail chamber only:
for(let s=0;s<(1<<13);s++)if(zeroFree(coeff(15,s,false)))throw Error("unexpected mask");
```
All 50 supplied sign certificates verified, and 5,000 sample affine delta-apex comparisons checked exactly using BigInt against the actual nonlinear difference triangle. At L=15 uncontracted, all 8,192 normalized sign masks fail this specific zero-sum test. It is not an impossibility result for other signed chambers. At L=3 the fused case has a certificate, but the theorem's stated n≥4 excludes that case; Shannon's small-quotient exceptions require separate physical-read checks.

## Fresh archive transfers

- [March hypergraph subset-orbit Burnside enumerator](https://github.com/eliottcassidy2000/math/commit/c87d27c7159606677d8fe11a6549a70077802691) treats every marked subset before quotienting. Our certificate must likewise reject every actual zero-sum shore, rather than work only with an orbit count or a cardinality. The meet-in-the-middle test retains both subsets and exact integer sums.
- [June Lee–Yang quartic-cumulant sign audit](https://github.com/eliottcassidy2000/math/commit/9092fa1a41a750ac054f58d66530f64fdd16aa1e) distinguishes a measured sign from a uniform inequality; the empirical quartic heuristic is not invoked. Here the finite signed chamber has a proven uniform margin throughout a whole common packet, which is what makes adaptive rather than pairwise witness transfer legitimate.
- [December Pascal-popcount common-sign switch codimension](https://github.com/eliottcassidy2000/math/commit/4872cfc77333f8b8aa21b309edf86cad7105245a) expresses an absolute-difference array as a composition of signed difference matrices on a common strict chamber. Our signs are fixed in the first row and all later differences are positive; the exact integer coefficients (not just the Lucas parity support) certify that every nested alternative has a distinct apex.

The adaptive-pivot-charging atlas card motivated preserving the causal bridge count and not counting all reported bits as independent. Next: construct literal common packets on actual primes at small lengths, and search other sign chambers for L=15. Binary zero-vs-positive adaptive one-lie necessity remains a separate target.
