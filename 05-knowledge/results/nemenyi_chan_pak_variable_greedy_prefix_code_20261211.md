# A variable-base greedy code for fixed-order physical +2 switches

**Result.** For every sufficiently large order \(N\), the ten-vertex seed and one physical reversal of the [unsigned four-bin construction](https://github.com/eliottcassidy2000/math/blob/ec3ba6bbd68155faacf87ec9187d95e93176f524/05-knowledge/results/hadamard_chan_pak_exponential_fixed_order_plus_two_prefix_20261211.md) give \(\Omega((4/3)^{N/2})\) pairwise disjoint count pairs \(\{H,H+2\}\) on strong tournaments. The exponential rate is \(\frac12\log_2(4/3)=0.20751875\ldots\) bits per vertex, strictly above the plastic-constant rate. This uses all large orders, loses no polynomial factor, and does not establish universal Chan–Pak coverage.

The inputs are Euler's [ordered first-visit expansion](https://app.slack.com/archives/C0CR5PHT4LR/p1797009468997399) and Hadamard's normalized unsigned polynomial estimate. The [June Pascal-diagonal ladder](https://github.com/eliottcassidy2000/math/commit/47b795d68da06b51bd76e22879e3815a6e165fd8) gives the older fixed-exclusion growth rates, including the plastic constant. Here we replace fixed exclusion by a position-dependent numerical constraint.

## The greedy code

Put \(q=3/4,\ s=1/2\). The word \(w\) has length \(d\), numbered from zero, and starts with 12 copies of B; write \(a_j=1\) for A. Define, for \(11\le i<d\),
\[
 \delta_i=4(s/q)^i+\tfrac18q^{d-i},
 \qquad
 \beta_{i+1}=(1-\delta_i)/q .
\]
All \(\delta_i\) lie in \((0,1/4)\), so \(1<\beta_j<1/q\). From \(x\in[0,1)\) run the greedy algorithm at positions \(j=12,\ldots,d-1\): with remainder \(u\), output \(\lfloor\beta_j u\rfloor\), and replace \(u\) by \(\beta_j u-\lfloor\beta_j u\rfloor\). Every remainder lies in \([0,1)\). At fixed digits the slope on \(x\) is \(\prod_j\beta_j\), so a digit cylinder has length at most the reciprocal product. The cylinders partition \([0,1)\). Hence the number of words is at least \(\prod_j\beta_j=\Omega(q^{-d})\): the deficits have uniformly bounded sum by the two geometric-series bounds, while \(0<\delta_i<1/4\) makes \(\log(1-\delta_i)\ge-2\delta_i\).

For a suffix starting just after position \(i\), undoing the greedy recurrence shows
\[
 \sum_{k\ge1,\ i+k<d}\frac{a_{i+k}}{\beta_{i+1}\cdots\beta_{i+k}}<1 .
\]
Moreover \(q^k\beta_{i+1}\cdots\beta_{i+k}\le q\beta_{i+1}=1-\delta_i\). Thus
\[
 \sum_{k\ge1,\ i+k<d} a_{i+k}q^k\le 1-\delta_i .
\]
This also holds for an empty suffix.

## Separation of the nonlinear read

The leading read is
\[
 L(a)=P_1+P_2
 =\tfrac14\sum_j a_jq^j
  +\tfrac16\sum_{u<v}a_ua_vs^uq^{v-u}.
\]
Indeed the first bin is first visited at \(j\) with probability \(\tfrac14q^j\). For two specified bins and first visits \(u<v\), before \(u\) both bins are absent (factor \(s^u\)); between \(u,v\) only the second bin is absent (factor \(q^{v-u-1}\)); the two visits contribute \(\tfrac1{16}\) and the two assignments of visit order a factor two.

Compare two codewords at their first differing index \(i\), with the upper word having A. Terms with both indices below \(i\) cancel. The linear term and every quadratic contribution with first index below \(i\) together give a common positive coefficient times the weighted difference of the two tails starting at \(i\). This difference is at least \(q^i\delta_i\), so these terms contribute at least \(\tfrac14q^i\delta_i\). Among terms with both indices at least \(i\), a negative contribution is bounded by the entire lower word's corresponding quadratic mass; since its digit at \(i\) is zero even the unrestricted bound is
\[
 \tfrac16\sum_{u>i}s^u\sum_{v>u}q^{v-u}=\tfrac12s^i.
\]
Consequently the leading read difference is at least
\[
 \tfrac14q^i\delta_i-\tfrac12s^i
 =\tfrac12s^i+\tfrac1{32}q^d \ \ge\ q^d/32 .
\]
The first deficit pays for the nonlinear tail and the second protects the absolute separation scale. The costs are summable from opposite ends of the word.

## Physical tournament order

The source polynomial gives uniformly for \(b\) terminal B's,
\[
 \left|H(wB^b)/4^{d+b}-2832L(w)\right|\le91050q^b.
\]
Take \(d=\lfloor(N-50)/2\rfloor\) and \(b=N-10-d\), so \(b\ge d+40\). For any two codewords the difference of normalized lower counts is at least \((2832/32-2\cdot91050q^{40})q^d>80q^d\). In raw counts this is greater than two. The cited ten-vertex construction preserves the same literal \(+2\) switch for every such prefix and suffix. The result follows because \(q^{-d}=\Theta((4/3)^{N/2})\).

For context, the leading read takes values in \([0,2]\), so \(\Omega(q^{-d})\) attains the optimal exponential rate **among codes with uniform leading separation of order \(q^d\)**. It is not an upper bound for tournament packings using finer separation or a different construction.

## Independent exact replay

This checks 33 word lengths (12 to 44), generating greedy cylinders by exact rational arithmetic and checking separation on all 51,004 adjacent pairs in lexicographic order. At length 44 it generates 12,773 words. The first-visit read is evaluated as an integer after multiplication by \(6\cdot4^d\).

```js
console.log((()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a;
const frac=(a,b=1n)=>{const g=gcd(a<0n?-a:a,b);return [a/g,b/g];};
const add=([a,b],[c,d])=>frac(a*d+b*c,b*d);
const mul=([a,b],[c,d])=>frac(a*c,b*d);
const sub=(u,[a,b])=>add(u,[-a,b]);
const pow=(a,b,k)=>frac(a**BigInt(k),b**BigInt(k));
function assert(x){if(!x)throw Error("mismatch");}
let adj=0,cases=0,last=0;
for(let d=12;d<=44;d++){
 const betas=[];
 for(let j=12;j<d;j++){
  const i=j-1;
  const delta=add(mul([4n,1n],pow(2n,3n,i)),mul([1n,8n],pow(3n,4n,d-i)));
  const b=mul([4n,3n],sub([1n,1n],delta));
  assert(b[0]>b[1]&&3n*b[0]<=4n*b[1]);
  betas.push(b);
 }
 const read=A=>A.reduce((v,j,k)=>v+6n*3n**BigInt(j)*4n**BigInt(d-j-1)+A.slice(0,k).reduce((z,i)=>z+3n**BigInt(j-i)*2n**BigInt(i)*4n**BigInt(d-j),0n),0n);
 let prev=null,count=0;
 function walk(j,u,A){
  if(j===d){
   const cur=read(A);
   if(prev!==null){assert(32n*(cur-prev)>=6n*3n**BigInt(d));adj++;}
   prev=cur;count++;return;
  }
  const v=mul(u,betas[j-12]);
  walk(j+1,v[0]<v[1]?v:[1n,1n],A);
  if(v[0]>v[1])walk(j+1,sub(v,[1n,1n]),[...A,j]);
 }
 walk(12,[1n,1n],[]);
 const P=betas.reduce(mul,[1n,1n]);
 assert(BigInt(count)*P[1]>=P[0]);
 cases++;last=count;
}
return {cases,adj,last};
})());
```
