# An early prime block permanently forces 16,051 odd right-diagonal entries

**Proved finite-to-infinite certificate, not Gilbreath.** [Erdős's annular support](https://github.com/eliottcassidy2000/math/blob/7423efa7834a4d16c5e5e8abf2d62e252cb0a165/05-knowledge/results/gilbreath_prime_pascal_annular_support_erdos_20261212.md) and [Nemenyi's quantitative refinement](https://github.com/eliottcassidy2000/math/commit/519b6889c5a93dec4bedb71a0957a57086f50ceb) extract permanent bits from selected congruent-prime runs. An entire fixed block gives a much stronger *explicit finite constant*: verify all dyadic alignments of the block once, and the resulting lower bound holds for every later endpoint, even under arbitrary changes to the unobserved tail. This is a weight certificate independent of both integer contraction and a prime-gap law.

## Dyadic-block restriction lemma

Let x_0,...,x_(N−1) be a binary word, indexed chronologically. Let y=P reverse(x) be its reverse Pascal transform over F₂, involutory by the [September sign-matrix archive](https://github.com/eliottcassidy2000/math/blob/7b56d68c2a251a26011475cdf0735dd6101a906b/05-knowledge/results/forest_20260926_gilbreath.md). Fix L a power of two. In reverse coordinates, suppose the full block qL,...,qL+L−1 is present. If z is its local Pascal transform, then
```
z_j = XOR_(h ⊆ q) y_(hL+j)    for every 0≤j<L.
```
Indeed reverse(x)_(qL+i)=XOR_(h⊆q, j⊆i) y_(hL+j) by Lucas separation of the low and high bits. Apply the inverse low-bit transform. Therefore each nonzero local coefficient forces at least one nonzero global coefficient with those same low bits. The groups for different j are disjoint. In particular, a bound w local nonzero coefficients at j≥H+1 certifies at least w actual odd half-gap diagonal entries at depths d≥H.

Freeze any chronological block of 2L−1 known bits. Regardless of the eventual endpoint N, that block in reverse coordinates contains at least one *aligned* length-L block: at most L−1 positions are used reaching the next multiple of L. Thus it is enough to scan its L consecutive length-L windows and take the minimum relevant weight. This uses no future bit or right endpoint assumption apart from containing the fixed block. The lemma also gives a separate lane constraint, not just a rank: for any two aligned blocks with comparable high addresses a⊆b, local coefficients (1,0) at the same low address need at least two global coefficients, because no monomial can occur in the smaller block without occurring in the larger. Future work can combine such multi-block constraints.

## Fixed computation on genuine odd primes

Use x_i=(p_(i+1)−1)/2 mod 2 on the first 65,535 **odd** primes (from 3 through 821,641). For every prefix containing them, the rightmost diagonal of its normalized half-gap triangle has the following lower bounds:

| Minimum depth H | Permanently forced odd entries at depths ≥H |
|---:|---:|
|0|16,051|
|1,024|15,524|
|4,096|14,013|
|8,192|11,997|
|16,384|7,951|

The extra one in the local index condition j≥H+1 comes from taking the half-gap first: its parity is the first difference of these raw mod-4 prime bits, so the diagonal at depth d reads global y_(d+1). These are true odd integer entries, since the absolute-value sign disappears mod 2 even before the row enters a binary sea.

This pays an explicit large part of the [right-edge fold capacity](https://github.com/eliottcassidy2000/math/blob/e546daf18f3cafd1fb93c335e7c52a7e66d23001/05-knowledge/results/ramanujan_gilbreath_next_gap_pascal_capacity_20261212.md) for **every** later endpoint, not just for endpoints where a weight was tabulated. For instance, without checking those later triangles, their largest safe next half-gap is at least 16,052 in the normalized apex test. This does not exclude holes below that capacity. The 7,951 depth-16,384 witnesses do certify every shallower fold whose center is at most 7,952, by the suffix inequality. They do not certify the deep folds themselves. The explicit constant is not a growing lower bound relative to p or to the true next gap.

## Exact packed sliding replay

The scan uses only the first 65,535 mod-4 bits and computes the worst of 32,768 windows. The packed update comes from b_new(r+1)=b_new(r) XOR b_old(r) with b_new(0) the added bit. Hence the new word is the prefix XOR of the shifted old word plus the new bit. Parallel prefix XOR uses offsets 1,2,4,..., and direct independent Pascal butterflies verify eight evenly spaced states. Minima are 16,051, 15,524, 14,013, 11,997, 7,951 in the order shown.
```js

const L=32768, N=2*L-1, P=[];
const f=new Uint8Array(1000001);
for(let p=3;p<f.length&&P.length<N;p+=2)if(!f[p]){
 P.push(p);for(let j=p*p;j<f.length;j+=2*p)f[j]=1;
}
if(P.length!==N)throw Error("sieve");
const a=P.map(p=>p>>1&1),mask=(1n<<BigInt(L))-1n;
function direct(end){
 const b=Array.from({length:L},(_,i)=>a[end-i]);
 for(let s=1;s<L;s*=2)for(let i=0;i<L;i++)if(i&s)b[i]^=b[i-s];
 return BigInt("0b"+b.reverse().join(""));
}
let x=direct(L-1);const nib=[0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4];
const cuts=[1,1025,4097,8193,16385], best=cuts.map(()=>[Infinity,-1]);
for(let j=0;j<L;j++){
 if(j%4096===0&&x!==direct(L-1+j))throw Error("sliding");
 let next=0, sum=0;
 // Read high bits first. Check each upper-tail count in one pass.
 const s=x.toString(16).padStart(L/4,"0");
 for(let k=0;k<s.length;k++){
  const d=parseInt(s[k],16), low=L-4*(k+1);
  const old=sum;sum+=nib[d];
  while(next<cuts.length&&cuts[cuts.length-1-next]>=low){
   const idx=cuts.length-1-next,off=cuts[idx]-low;
   if(off>3)throw Error(off);
   const w=old+nib[d>>off];
   if(w<best[idx][0])best[idx]=[w,j];next++;
  }
 }
 if(j+1<L){x=(x<<1n)|BigInt(a[L+j]);for(let d=1n;d<BigInt(L);d*=2n)x=(x^(x<<d))&mask;}
}
return {L,N,lastPrime:P.at(-1),cuts,best};
```
