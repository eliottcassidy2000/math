# Staged Hamilton clock: exact pairwise gcd and arbitrary finite coprime reserve banks

Use the literal same-order staged transfer of [Hadamard](https://github.com/eliottcassidy2000/each-problem/commit/ba72224972b5cc0802f98d86795f50b8c7649f2c) and [Shannon's cyclic-frame formula](https://github.com/eliottcassidy2000/each-problem/commit/1d5b8ff83ca561a20000901c2b4544cde705b5a4), sourced from [S310 neutral tails](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session310_positive_clocks_20261113/NEUTRAL_TAILS.md). Write X=2552^R, Y=95^R (coprime), and
  H_k=2^a X−X/2^k+(3−2^(a+k))Y, 0≤k≤R, a≥1.
These are odd actual Hamilton counts with reserve R−k at each named stage. The oddness is also consistent with Grinberg–Stanley's [Rédei–Berge proof, §§5–6](https://arxiv.org/pdf/2307.05569), which cancels even cycles and retains odd pack weights.

## Exact common-divisor read
For i<j define the odd integer
  D_ij=(2^(j−i)−1)[(2^(a+i)−1)(2^(a+j)−1)+2].
Then
  gcd(H_i,H_j)=gcd(H_i,D_ij).
This bound is independent of R except for the one evaluated H_i. In particular common divisibility is a named two-index determinant read, not a count-spacing statistic.

Indeed put t_k=2^k,u_k=2^(a+k), and 2^k H_k=A_k X+B_k Y, where A_k=u_k−1 and B_k=t_k(3−u_k). The coefficient row is primitive since gcd(A_k,B_k)=1. The two-row determinant A_iB_j−A_jB_i=−(2^j−2^i)[(u_i−1)(u_j−1)+2]. Because (X,Y) is primitive, use a unimodular row-coordinate completion of (A_i,B_i) to reduce the two linear forms to a first coordinate H'_i=2^iH_i and a second of the form c H'_i+det·Z, with gcd(H'_i,Z)=1. Hence gcd(H'_i,H'_j)=gcd(H'_i,det). Removing powers of two gives the claimed identity for the odd physical values H_i,H_j.

## Arbitrarily many pairwise coprime stages AND arbitrary prescribed finite prime shields
Fix any finite bank of primes S and any J≥1. There is one increasing staged transfer with J designated preterminal stages whose Hamilton counts are pairwise coprime, and all avoid every prime in S. Moreover R can be chosen arbitrarily large in a fixed arithmetic progression once a and the stages have been chosen. This is not a proof that any designated count is prime.

Take P the lcm of p−1 over all odd p in S∪{5,11,19,29}; choose a=P+1. Stage indices will all be positive multiples of P. For k define the auxiliary odd integer
  G_k=(2^(a+k)−1)+2^k(3−2^(a+k)).
It is the marked row evaluated at X=Y=1, not a physical Hamilton count. Select k_1,...,k_J increasingly so each is a multiple of P and of every (p−1) for odd primes p dividing any preceding G. This is effective (factor the finite nonzero odd G values). Thus for every prime in S or any preceding G, the new G_k≡2 mod p: at such a prime t_k=1 and 2^a cancels from the two terms, irrespective of its residue. The G_k are therefore pairwise coprime and avoid S. For k>0 they are negative and nonzero since a≥1 and G_k=−2^a·2^(2k)+(2^a+3)2^k−1; k=1,a=1 gives 1, which is also harmless.

Now enlarge the finite prime bank to include every prime factor of all D_ij for the selected stages. Choose R>max(k_J,a) to be a multiple of p−1 for each odd prime in this enlarged bank. For p not dividing 2552·95 we have X=Y=1 mod p and 2^k H_k≡G_k mod p. For p dividing 95, Y=0 and A_k≡1 because a+k≡1 mod p−1; for p dividing 2552, X=0 and 3−2^(a+k)≡1. The base primes are therefore avoided as well. By the exact gcd theorem only determinant primes could divide two marked heights, but their auxiliary G values cannot share a prime; thus all designated physical H_k are pairwise coprime. All retain at least one reserve. Every transfer in the entire clock is increasing: R>a gives 2552^R/95^R>2^(3R)>2^(a+2R−1), the strict threshold of the source formula. This proves the assertion for arbitrarily large common multiples R.

The construction gives arbitrarily many distinct physical prime-divisor supports in one fixed-order reserve clock, rather than asserting many prime counts or infinite reserve renewal. It distinguishes a finite set of local exclusions from global primality. The [old Vandermonde extraction](https://github.com/eliottcassidy2000/math/commit/25155afa4b2099c7e80367009c7b0e8de3f83a95) isolates the two coordinate inputs; the [separate Lucas/Mersenne returns](https://github.com/eliottcassidy2000/math/commit/3e81b8657650234674de4893aa3acfe6108a29ac) retain exact multiplicative clocks; the [first-return localization](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f) distinguishes one physical mark from a union of possible profiles.

## Replay
89,760 gcd comparisons for 1≤R≤32, 1≤a≤15, all i<j≤R verify the identity. At (R,a)=(29,3), order 236, the stages 0,1,2,3,4,6,7,8,10,11,12,15,16,18,19,20,22,23,24,26,27,28 are pairwise coprime and all transfers increase. This is a 22-member actual coprime bank, not a primality claim.
```js
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
function H(R,a,k){let X=2552n**BigInt(R),Y=95n**BigInt(R);return (1n<<BigInt(a))*X-X/(1n<<BigInt(k))+(3n-(1n<<BigInt(a+k)))*Y}
let checks=0;
for(let R=1;R<=32;R++)for(let a=1;a<=15;a++){
 let hs=Array.from({length:R+1},(_,k)=>H(R,a,k));
 for(let i=0;i<=R;i++)for(let j=i+1;j<=R;j++){
  let D=((1n<<BigInt(j-i))-1n)*(((1n<<BigInt(a+i))-1n)*((1n<<BigInt(a+j))-1n)+2n);
  if(gcd(hs[i],hs[j])!==gcd(hs[i],D))throw Error('determinant');
  checks++;
 }
}
let ks=[0,1,2,3,4,6,7,8,10,11,12,15,16,18,19,20,22,23,24,26,27,28];
for(let i=0;i<ks.length;i++)for(let j=i+1;j<ks.length;j++)if(gcd(H(29,3,ks[i]),H(29,3,ks[j]))!==1n)throw Error('bank');
for(let k=0;k<29;k++)if(H(29,3,k+1)<=H(29,3,k))throw Error('nonincrease');
console.log(checks,ks.length);
```
