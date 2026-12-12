# Higher carry digits on the Mersenne commutator face

On the [tied Thue–Morse Newton face](https://github.com/eliottcassidy2000/math/commit/8fe6ff9c32ce9f4db96e28e606d9c38c0ec9578f), the missing mod-2 levels are exact cancellations in an **initial** form. The underlying signed binomial row has a stronger integral structure: its weights are a digit-reversed isometry at 2, and it has an exact compressed read at every prime. This computes the vertical digits of the **frozen two-letter commutator packet**. It does not assert a new first-card formula for the original deck at a missing precision: other recurrence terms can contribute off the face.

## 1. Unfreezing the binomial coefficients, while keeping the face marked

In the free integral algebra on A,B (with a central formal marker τ), set X=τA+B and use ad_X(Y)=XY−YX. For q=p^s−1, N=p^s, consider ad_X^q(A). In a word W of length N with i copies of A, the coefficient is τ^(i−1) times

    C(W) = sum of w_j over positions j occupied by A,
    w_j = (−1)^j binom(N−1,j),          0≤j<N,

where positions are numbered from the right. Indeed ad_X^q(A)=∑_j (−1)^j binom(q,j) X^(q−j) A X^j. Choosing the distinguished A at an allowed position fixes the τ-signature of the other i−1 A appearances. If i=0 there is no coefficient, and if i=N the coefficient is zero (q≥1). This integral packet is the canonical lift of the same free two-letter form used to certify Euler's tied initial face, up to the overall marker common to the edge. It gives an arithmetic reading of each individual choice of marked A positions, not merely the set of possible cardinalities.

For 1≤e≤s+1 define B_e=p^(s−e+1), and j_e=floor(j/B_e), the top e−1 base-p digits of j. Then the following is an **exact signed digit read**:

    w_j ≡ (−1)^j_e binom(p^(e−1)−1,j_e)       mod p^e.

Use w_j=∏_(1≤t≤j)(1−p^s/t) in the p-adic integers. If p^(s−e+1) does not divide t, the factor equals 1 modulo p^e. For T=t/B_e the surviving factor is exactly 1−p^(e−1)/T, and the product is the smaller signed row. This proof is prime-uniform and does not require a divisibility assumption on the individual integer binomial coefficients.

For example, writing R=p^(e−1) and a_h=(−1)^h binom(R−1,h), the polynomial
     
    ∏_(0≤h<R) (1+u v^(a_h))^B_e      in Z[u,v]/(v^(p^e)−1)

counts the entire coefficient fiber: the coefficient at u^i v^r is the number of words of A-weight i whose frozen coefficient C(W) equals r modulo p^e. Negative superscripts are read in the cyclic group. No independent occupancy model for different word positions is used here.

## 2. At 2 the addresses are an isometry; at odd p they fold by harmonic sums

At p=2, take j<k, and let b be their greatest differing binary position counted from zero. Between j and k the product for w_k/w_j contains a unique index divisible by 2^b: the midpoint of the smallest dyadic block containing both addresses. All other intervening indices have smaller 2-valuation. Thus the first nontrivial term occurs at precision s−b and cannot cancel. For the s-digit bit reversal rev_s this says

    v₂(w_j−w_k)=s−b=1+v₂(rev_s(j)−rev_s(k)).

In particular the row gives **every odd residue modulo 2^(s+1) exactly once**. The compressed digit statement above is therefore an exact two-sided dictionary at 2: agreement of top address digits and agreement of higher carry digits amount to the same test after reversal. This is a different object from the [digit reversal in the carry Smith lattice](https://github.com/eliottcassidy2000/math/blob/d8c05152dfd50b26f4981b4619f506600b8e4b0d/05-knowledge/results/hardy_pascal_carry_odd_prime_smith_form_20261212.md), but has the same address geometry by an elementary ratio argument.

For odd p, keep b as the greatest differing base-p position, and let a<c be the corresponding digits of j,k. The indices of maximal p-valuation between them are the internal multiples of p^b, with unit residues a+1,…,c. At the first possibly different carry digit,

    (w_k−w_j)/p^(s−b) ≡ −w_j (H_c−H_a) mod p,
    H_h=∑_(1≤i≤h) 1/i in F_p.

Higher products of the corrections are zero at this digit, since s−b≥1. Thus an odd-prime read need not be injective at that first digit. In particular H_h=H_(p−1−h) for odd p, an exact reflection fold; further coincident harmonic values can also force the comparison to go deeper. The compressed signed row gives the subsequent digits exactly rather than assuming that a failed first digit means a full collision.

## 3. One extra digit exposes the missing free words, and its distribution is sharp

Every w_j=1 mod p. For any interior i divisible by p, every frozen coefficient is therefore divisible by p. However its **minimum valuation is exactly one**. Choose one address in each of the first two buckets of the e=2 compressed row, with weights 1 and 1−p. Fill i−1 remaining slots the same way in both words (possible for every 0<i<N), and exchange just those two addresses. The two coefficient sums differ by p times a unit modulo p²; at least one has valuation exactly one. This claims a vertical lift in the frozen packet even when the actual deck's first separating card must move off the original supporting line.

At p=2 there is a closed count for this first lift. Write n=N/2 and take i even. The e=2 buckets have weights 1 and −1. If a positions of A are in the first bucket, then the coefficient sum is 2a−i modulo 4. The count of words with **valuation exactly one** is

    ( binom(N,i) − binom(n,i/2) ) / 2.

Indeed the total is binom(N,i), and the signed difference by a-parity is the coefficient of u^i in (1−u)^n(1+u)^n=(1−u²)^n. The required parity of a is opposite to the parity of i/2, giving the minus sign. This includes the zero count for empty/full occupancy; all odd i have valuation zero.

For any fixed p and e≥2 there is also an exponential mixing theorem for the higher digits. Choose W uniformly among words of length N with i copies of A, where εN≤i≤(1−ε)N for a fixed ε>0. The law of C(W) mod p^e differs in total variation by O_(p,e,ε)(exp(−c_(p,e,ε)N)) from the uniform law on the single coset i+pZ modulo p^e. 

To see it, use bucket 0 and bucket p^(e−2) in the e-level compression. Their weight difference has exact valuation 1 by the e=2 read. Pair their B_e positions. Given all pair occupancies (0,1,2) and every unpaired position, the orientations of the singly occupied pairs are independent fair bits under the fixed-size conditioning. A singly occupied pair adds either weight, whose difference generates pZ/p^e. Thus each nontrivial character of this subgroup shrinks by a fixed factor <1 per singly occupied pair. For the probability of too few such pairs, sample independent Bernoulli(i/N) positions and then condition on the total i; before conditioning the number of singletons is binomial with mean 2(i/N)(1−i/N) B_e, and conditioning costs only O(√N) by the binomial mass at its mean. Chernoff and the finite Fourier inversion give the claimed exponential error. Consequently if p divides i and 1≤h≤e, the fraction of frozen coefficients divisible by p^h tends to p^(1−h). This is about a fixed-precision Fourier fiber and not a prime-density claim.

## Exact replay

This evaluates exact integer binomial rows, checks 13,723 compression comparisons, 174,251 dyadic address distances, 44,876 odd-prime harmonic digits, and exhausts 65,808 small binary masks. The mixing statement is the conditional-pair proof, not a statistical extrapolation from the replay.

```js

const pexp=(p,e)=>BigInt(p)**BigInt(e);
function signed(N){const a=[1n];for(let j=1;j<N;j++)a.push(-a[j-1]*BigInt(N-j)/BigInt(j));return a;}
const mod=(x,m)=>(x%m+m)%m;
const pc=n=>{let a=0;for(;n;n&=n-1)a++;return a;};
function v(x,p){if(x===0n)return Infinity;let e=0;for(;x%BigInt(p)===0n;x/=BigInt(p))e++;return e;}
function reverse(j,s){let n=0;for(let i=0;i<s;i++)n=2*n+((j>>i)&1);return n;}
function C(n,k){if(k<0||k>n)return 0n;let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n+1-j)/BigInt(j);return a;}
let compress=0,metric=0,lower=0,odd=0,count=0;
for(let p of [2,3,5,7,11])for(let s=1;p**s<=512;s++){
 const N=p**s,W=signed(N);
 for(let e=1;e<=s+1;e++){const block=p**(s-e+1),b=signed(p**(e-1)),m=pexp(p,e);for(let j=0;j<N;j++){
  if(mod(W[j]-b[Math.floor(j/block)],m)!==0n)throw Error("compressed digits");
  compress++;
 }}
 if(p===2){if(new Set(W.map(x=>String(mod(x,pexp(2,s+1))))).size!==N)throw Error("bijection");
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
   const a=reverse(i,s),b=reverse(j,s);
   if(v(W[i]-W[j],2)!==1+v(BigInt(a-b),2))throw Error("isometry");
   metric++;
 }}
 else{
  const H=[0n];for(let j=1;j<p;j++){let a=1n;while(a*BigInt(j)%BigInt(p)!==1n)a++;H.push(mod(H.at(-1)+a,BigInt(p)));}
  for(let i=0;i<N;i++)for(let j=i+1;j<N;j+=Math.max(1,Math.floor(N/80))){
   let b=0;while(Math.floor(i/p**(b+1))!==Math.floor(j/p**(b+1)))b++;
   let x=Math.floor(i/p**b)%p,y=Math.floor(j/p**b)%p,t=s-b;
   const L=(W[j]-W[i])/pexp(p,t);
   if(mod(L+W[i]*(H[y]-H[x]),BigInt(p))!==0n)throw Error("harmonic fold");
   odd++;
  }
 }
}
for(let N of [4,8,16]){const W=signed(N),tot=Array(N+1).fill(0n);
 for(let m=0;m<2**N;m++){let k=0,s=0n;for(let j=0;j<N;j++)if(m>>j&1){k++;s+=W[j];}
 if(v(s,2)===1)tot[k]++;
 count++;
 }
 for(let i=0;i<=N;i+=2){if(tot[i]!== (C(N,i)-C(N/2,i/2))/2n)throw Error("carry count");lower++;}
}
console.log({compress,metric,odd,count,lower});

```
