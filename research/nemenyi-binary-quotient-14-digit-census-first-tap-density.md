# Binary quotient census through fourteen digits and the exact first-tap exponent sieve

This extends the finite quotient theorem at [012f8c1](https://github.com/eliottcassidy2000/math/commit/012f8c1dfe0493efb7ac9a0a1359d75ae5c4ea6e). A necessary and sufficient condition for *existence* of an irrational compatible 6/7 tape with unbounded 6-runs is m=1 mod3 and positive decimal-binary integers A,B with mA=B. Actual prime half-gap tapes have the required unbounded zero runs by Shiu, not by assuming prime independence.

## Exact compressed census

After normalizing decade factors, A and B can be chosen with units digit 1; hence m=B/A modulo 10^D, and A is invertible modulo 10^D. For D=14 enumerate the 2^13 possible binary units per shore and form their quotient classes, using extended Euclid. Retain only m=1 mod3 and a permitted mantissa band: m/10^floor(log10 m) in [1,10/9] or [9,10). This produces **876,522 candidates**, not 10^14 integers. Every true finite witness projects into this set. Conversely the finite zero-return graph decides each candidate without a depth cutoff.

The complete positive counts by number of decimal digits are:

| d | Any long-zero tape | m=1 mod9 subset | Both unbounded colors |
|---:|---:|---:|---:|
|1|1|1|1|
|2|1|1|1|
|3|2|2|2|
|4|5|4|4|
|5|12|9|9|
|6|25|19|19|
|7|52|41|41|
|8|117|85|81|
|9|255|171|169|
|10|575|375|363|
|11|1232|828|810|
|12|2724|1698|1610|
|13|5423|3518|3312|
|14|11363|7351|6579|

There are **21,787** normalized multipliers up to 10^14, including 1. Exactly 1,395 have a digit 2 through 7. Among the m=1 mod9 subset, 1,102 pass the zero return but fail the all-one return. The maximum shortest input witness length is 62; an explicit example is

    90999081000091 * 11000111101111110011110001101000010110001111001111110111100011
      = 1001000001100010100011111001111000111101001011000111100101010011110001101001.

The both-color criterion follows independently from bounded carries: a sufficiently long run of 7 forces baseline m(7/9)=7/9 modulo 1 and carry C=(m-1)/9. To have arbitrarily long runs of both colors, the zero carry and C must be in the same strongly connected component. Complement sends c to C-c and input/output bits to their complements, preserving edges. Consequently reachability from zero to C implies its reverse. Conversely concatenate the two paths and their zero/all-one self-loops, choosing unbounded waits and an aperiodic sequence of waits. Thus the test has no statistical assumption.

Replay:
```js
function witness(m){let start=Math.floor(m/10);if(start===0)return "1";let queue=[start],prev=new Map([[start,[0,1]]]);for(let i=0;i<queue.length;i++){const c=queue[i];for(let b=0;b<=1;b++){let s=c+m*b;if(s%10>1)continue;let d=Math.floor(s/10);if(d===0){let w=String(b);let p=c;while(p!==0){let [parent,bit]=prev.get(p);w+=bit;p=parent;}return w;}if(!prev.has(d)){prev.set(d,[c,b]);queue.push(d);}}}return null;}
function inverse(a,N){
  let r=N,s=a,x=0n,y=1n;
  while(s){const q=r/s;[r,s]=[s,r%s];[x,y]=[y,x-q*y];}
  if(r!==1n)throw Error("not a unit");
  return (x%N+N)%N;
}
const D=14,N=10n**BigInt(D);
let U=[1n];
for(let i=1;i<D;i++){const p=10n**BigInt(i);U.push(...U.map(x=>x+p));}
let candidates=new Set();
for(const a of U){
  const ai=inverse(a,N);
  for(const b of U){
    const m=Number(ai*b%N);
    if(m%3!==1)continue;
    const t=10**(String(m).length-1);
    if(9*m>10*t && m<9*t)continue;
    candidates.add(m);
  }
}
if(candidates.size!==876522)throw Error("candidate count");
let count={},eligible={},both={},max=0,odd=0;
for(const m of candidates){
  let w=witness(m);
  if(w===null)continue;
  w=w.replace(/^0+/,"");
  if(!/^[01]+$/.test(String(BigInt(m)*BigInt(w))))throw Error("witness");
  const d=String(m).length;
  count[d]=(count[d]||0)+1;
  max=Math.max(max,w.length);
  odd+=/[234567]/.test(String(m));
  if(m%9!==1)continue;
  eligible[d]=(eligible[d]||0)+1;
  const C=(m-1)/9, queue=[0], seen=new Set([0]);
  let found=C===0;
  for(let i=0;i<queue.length&&!found;i++)for(let b=0;b<2;b++){
    const s=queue[i]+m*b;
    if(s%10>1)continue;
    const t=Math.floor(s/10);
    if(t===C){found=true;break;}
    if(!seen.has(t)){seen.add(t);queue.push(t);}
  }
  if(found)both[d]=(both[d]||0)+1;
}
if(Object.values(count).reduce((a,b)=>a+b,0)!==21787||max!==62||odd!==1395)throw Error("census");
console.log(count,eligible,both);
```
All arithmetic in the carry BFS is on exact safe integers; only quotient multiplication/inversion and returned witnesses require BigInt. No estimate of a large integer square root or plot is involved. In particular this is not a proof of the arbitrary square-quotient conjecture.

## All-exponent first-tap classification (any 0/1 multiplier)

Normalize a nontrivial positional 0/1 integer M to end in 1; write h for the gap to its second lowest mark, so v_2(M-1)=v_5(M-1)=h. For an exponent k>=1 write a=v_2(k), b=v_5(k). If M^k A=B is possible for finite binary units, its first nonzero tap above the units digit must be 1 or 9: if M^k=1+D*10^j mod 10^(j+1), then the digit of B at j is A_j+D modulo ten. This has an admissible bit A_j iff D in {1,9}.

**Case h>=2.** LTE gives v_2(M^k-1)=h+a and v_5(M^k-1)=h+b. Unequal valuations yield an even digit or 5 and hence fail. If a=b=s and k=10^s t, the first nonzero digit is t mod10: expand (1+(M-1))^k, use the binomial bound v_p(binomial(k,i))>=v_p(k)-v_p(i) for p=2,5. For i>=2 the resulting valuations are at least h+s+1 when h>=2. The exact necessary first-tap survivor set is

    k=10^s t, t congruent to 1 or 9 modulo ten.

Its natural density is 2/9. Restoring the actual 6/7 baseline gives density 2/9 if M=1 mod3, 1/45 if M=2 mod3 (only s>=1), zero otherwise.

**Case h=1.** Set c=v_2(M+1)>=2. Odd k must be 1 or9 mod10. Even k have v_2(M^k-1)=a+c, v_5(M^k-1)=b+1. Equality requires b=a+c-1. Put K=2^a 5^(a+c-1) and d_a=(M^K-1)/10^(a+c) modulo10; d_a is a unit. Writing k=Kt with t a unit mod10, the first tap is d_a*t mod10 by binomial expansion. Exactly two t congruence classes pass: t=+/- d_a^(-1) mod10. For each a>=1 these have density 1/(5^c*10^a), giving total even density 1/(9*5^c). Thus the complete first-tap-and-baseline density is 1/5+1/(9*5^c) if M=1 mod3, 1/(9*5^c) if M=2 mod3, and zero if M=0 mod3. For ordinary repunits R_r, c=2 if r=2, c=4 if r=3, and c=3 if r>=4. For R_2=11 the density is exactly 1/225 (only even exponents pass the baseline), R_3 has zero, and R_4 has density 226/1125.

The density sums over disjoint valuation classes, whose remaining tail has vanishing density by divisibility. These are densities of the **first physical tap veto survivors** only, not of actual finite binary quotients. The latter can be much smaller, as the first-tap condition does not test return to zero or the high-end mantissa. For comparison exact test of 10,000 exponents each for M=11,111,1111,1011,100111,101,1001,10101,100001 agrees with the valuation rule in every case. No claim is made about the missing pi-specific long-run hypothesis.

## Historical structural comparisons

[April A000568 divisor/valuation decomposition](https://github.com/eliottcassidy2000/math/commit/4689edd7806e5d718678bf1ebe1891396cb08114) isolates the first nonzero dyadic term; here a single first nonzero decimal tap requires simultaneous valuations, neither local prime alone suffices. [July flat-extension moment unit census](https://github.com/eliottcassidy2000/math/commit/f99e93604aff22a132e9c601e5f45189c1c65eae) organizes candidates by a specified unit group, as the 14-digit quotient census does rather than scanning integers. [March reversible G-R,G-B codec](https://github.com/eliottcassidy2000/math/commit/a7db9ee87d8442db5c3f3b08c2981c4597cc6071) uses exact modular inversion of a correlated register before decoding; the quotient projection here similarly requires an exact inverse and then a separate return test. These are structural analogies, not transfers of a counting theorem.
