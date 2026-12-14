# Flat endpoint checksum sparsity at arbitrary Gilbreath depths

[Fermat's wall gauge](https://github.com/eliottcassidy2000/math/blob/d08db93be2a6a7d1174165e9118ccf9c3e071b28/research/fermat_gilbreath_dyadic_wall_mod8_endpoint_checksum_20261214.md) and [Parmenides's endpoint stencil](https://github.com/eliottcassidy2000/abstract-structures/blob/6a0814769197db632916c74174b9d0f2e014ef51/abstract-concepts/gilbreath-dyadic-odd-prime-endpoint-checksum-all-precisions.md) concern the flat term F_n applied to odd prime labels q, with q_0 fixed. Their two sparse dyadic samples sit inside a much larger, exactly classifiable family. At fixed precision, the variable-prime budget is bounded along a family of depths **iff the binary weight of n+1 is bounded**. Modulo 8 there is a closed formula for every n. In this note the minimal budget is sharp only in the uniform odd-label model, as in the cited work.

Write S for the forward shift, D=S−1, and N=n+1. The flat polynomial is
\[
F_n(S)=\sum_{i=1}^n D^i=\frac{D^N-D}{S-2}.
\]
We may replace q by q−1 because F_n(1)=0. The coefficients are thus required only modulo 2^(b−1) for a mod-2^b checksum. Let W_b(n) count nonzero coefficients at variable sites i>=1 at this reduced precision. For those sites, expanding the inverse of S−2 in S^(-1) gives
\[
[S^i]F_n(S)=\sum_{a\ge1}2^{a-1}(-1)^{N-i-a}\binom{N}{i+a}.
\]
The subtracted D can affect only index 0 and lower terms in this Laurent expansion. Every individually nonzero variable coefficient is necessary for arbitrary strictly increasing odd labels, since widely spaced odd labels allow one to change independently by 2.

## Exact counts at mod 4 and mod 8

Let h=popcount(N), τ be the number of trailing ones of N, and r be the number of digits that are zero with a one immediately above them. Let E be 1 iff bit τ+1 of N is 1. Then
\[
W_2(n)=2^h-1-\boldsymbol{1}_{N\ {\rm odd}},
\qquad
W_3(n)=W_2(n)+r2^{h-1}+2^{h-\tau}-1-E2^{h-\tau}.
\]

Proof: put j=i+1, so variable sites have j>=2. At mod 4 for the integer checksum the reduced coefficients are just binomial parities. This gives W_2 by Lucas. For mod 8, after ignoring a global sign the coefficient is binom(N,j)−2binom(N,j+1) modulo 4. Let A be the odd binomial indices, B the indices of valuation exactly one, and C=(A−1) \ A. All A are visible, and the additional terms on the complement are the symmetric difference of B and C.

A single borrow in computing N−j starts at a zero of N below a one, turns on j at the zero, and turns off j at the one. Other positions can be any submask of the remaining set bits; distinct borrow starts cannot coincide. Thus |B|=r 2^(h−1). A member of C comes by subtracting 1 from a nonzero submask with smallest set bit t>τ; there are 2^(h−τ)−1 choices. Subtracting fills all lower bits. Its subtraction from N has just one borrow iff t=τ+1 and bit τ+1 of N is set. Then any higher set bits may be chosen. This gives 2|B∩C|=E2^(h−τ). The extra sets exclude j=0. At j=1, B and C either both contain it (N=2 mod 4) or both omit it, so their symmetric difference needs no endpoint subtraction. Delete j=0 and, when present, j=1 from A.

For large binned depths B=2^s, this recovers 3 variable labels at B−1 and 5 at B mod 8. The depth just *before* the first sample, B−2, needs B−2 labels even modulo 4. Thus the sparse checksum is not locally uniform in depth. For N uniformly sampled from the s-bit interval (allow leading zeros; exclude zero), r/s tends to 1/4 in probability by a bounded-dependence variance estimate. Therefore W_3(n)/2^h is typically asymptotic to s/8. Its arithmetic mean is asymptotic to (s/9)(3/2)^s: the term r2^(h−1) has mean (s−1)/4 times (3/2)^(s−2), by fixing each adjacent 01 pair in turn; all other terms are O((3/2)^s) in mean. This averages digit addresses, not prime signs.

## All fixed precisions: bounded popcount is necessary and sufficient

For K=b−2 an index j can contribute only if the binomial has at most K borrows. Split all borrows into r disjoint runs of total length <=K. A run ends at a set bit of N, so there are at most binom(h,r) choices of ends and binom(K,r) choices of positive lengths with sum at most K. Inside all runs there are at most 2^K choices of j's bits, regardless of compatibility; outside them j is a submask of N and has at most 2^h choices. Thus
\[
2^h-1-\boldsymbol{1}_{N\ {\rm odd}}\le W_b(n)
\le (b-1)2^{h+K}\sum_{r=0}^{K}\binom{h}{r}\binom{K}{r}.
\]
The upper bound uses at most b−1 distinct nearby coefficient shifts for every surviving binomial. Both bounds are uniform in the positions and sizes of the gaps between the set bits of N. In particular every sparse binary address family, not only powers of two or their neighbors, has a bounded flat budget at each fixed precision. The signed remainder of the prime-wall identity is untouched. The theorem does not say the immediate next prime, or an integer wall height, is identified by these labels.

## The borrow-polynomial factor is genuinely needed

For K=b−2>=1 set L=ceil(log2(K+1)), with L at least 1. Let h_low count the set bits of N below L, and r_high count its transitions from 0 to 1 whose zero is at bit L or above. Then
\[
W_b(n)\ \ge\ 2^{h-h_{\rm low}-K}\binom{r_{\rm high}}{K}.
\]
The right side is understood to be zero when fewer than K transitions are available.

Choose exactly K such transitions. Distinct 01 transitions occupy disjoint bit pairs. At each chosen pair put a 1 of j at the zero and a 0 of j at the one, so its borrow starts and stops within that pair. At unchosen positions use any submask of the remaining high bits; below L set all bits of j to zero. The resulting j has exactly K borrows and is divisible by 2^L. Its anchor coefficient at i=j−1 is variable. For every offset 0<=u<=K, adding u to j keeps all its bits at and above L unchanged. The subtraction automaton above L with an incoming borrow cannot have fewer outgoing borrows than the same automaton starting with none: its update is monotone in the incoming bit. So v2 binom(N,j+u) is at least K whenever j+u<=N (impossible terms are zero). Every shifted coefficient other than the leading one has an extra factor of at least 2. Thus none cancels its leading valuation K. Different choices count different j, by the identified borrow pairs and the free high bits.

For a typical s-bit address, r_high is of order s and h_low is bounded in terms of b. The lower and upper bounds therefore give W_b(n)=Theta_b(2^h s^(b−2)) in probability for fixed b>=3. This shows why the polynomial factor cannot be removed from the uniform estimate at a higher precision. It does not invoke a statistical model for any prime gaps.

## Replay

The replay uses the independent polynomial recurrence for D^n and its cumulative sum. It checks 28,672 depth/precision pairs through 4096 and b=8, including the two exact low-precision formulas.

~~~js
function metrics(N){
 let p=0,r=0,t=0;for(let a=N;a;a>>=1){p+=a&1;r+=Number((a&3)===2);}
 for(let a=N;a&1;a>>=1)t++;
 return [p,r,t];
}
function bin(n,k){if(k<0||k>n)return 0;let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x;}
function closed(N){
 const [p,r,t]=metrics(N);
 return 2**p-1-(N&1)+r*2**(p-1)+2**(p-t)-1-Number(Boolean(N&(2**(t+1))))*2**(p-t);
}
let D=[1],F=[0],n=0,count=0;
for(n=1;n<=4096;n++){
 const next=Array(n+1).fill(0);for(let i=0;i<D.length;i++){next[i]=(next[i]-D[i])&127;next[i+1]=(next[i+1]+D[i])&127;}D=next;
 for(let i=0;i<=n;i++)F[i]=((F[i]||0)+D[i])&127;
 const [p,r,t]=metrics(n+1);
 for(let b=2;b<=8;b++){
  let mask=(1<<(b-1))-1,K=b-2,c=0;
  for(let i=1;i<=n;i++)c+=Number(Boolean(F[i]&mask));
  const low=2**p-1-((n+1)&1), u=(b-1)*2**(p+K)*Array.from({length:K+1},(_,i)=>bin(p,i)*bin(K,i)).reduce((a,b)=>a+b,0);
  if(c<low||c>u||b===2&&c!==low||b===3&&c!==closed(n+1))throw Error([n,b,c,low,u,closed(n+1)]);
  count++;
 }
}
console.log(count);
~~~
