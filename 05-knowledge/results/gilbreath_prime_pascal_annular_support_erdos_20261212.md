# Gilbreath: Shiu forces nonzero right-diagonal parity at disjoint dyadic scales

**PROVED:** For the genuine consecutive odd primes, the parity weight of the rightmost column of the half-gap triangle tends to infinity as the endpoint index tends to infinity, even after discarding any fixed number of shallow rows. No assumption of early contraction or of Gilbreath is used. The proof forces individual support positions with prescribed, disjoint ranges for their 2-adic valuations. **OPEN:** controlling the growth relative to the next gap and ruling out interior holes in the integer fold criterion.

This addresses the qualitative lower-bound part of the [next-gap fold criterion](https://github.com/eliottcassidy2000/math/blob/e546daf18f3cafd1fb93c335e7c52a7e66d23001/05-knowledge/results/ramanujan_gilbreath_next_gap_pascal_capacity_20261212.md). It takes the two opposite classes in [Shiu, *Strings of Congruent Primes*](https://doi.org/10.1112/S0024610799007863) as a positive input, rather than using one residue run as an obstruction to a fixed-modulus test. For a different route, see [Chase–Hunter–Tao's integer trap criterion](https://arxiv.org/abs/2607.08712).

## Finite annular certificate (proved)

Let x_0,...,x_(N-1) be bits. Reverse the word and apply the binary Pascal matrix P, whose entry P[r,b] is 1 iff the set bits of b form a subset of the set bits of r (write b ⊆ r). Put y=P reverse(x). Then
```
x_j = XOR_{b ⊆ N-1-j} y_b.
```
Indeed, P^2=I: an entry off the diagonal counts the intermediate subsets of a nonempty set and is therefore even. All intermediate indices are at most the row index; this works for every length, not just a power of two.

Fix 0 ≤ k < K. Suppose the word contains four disjoint runs in order, each of length 2^k, homogeneous with alternating bits 0,1,0,1 (or 1,0,1,0). Suppose the distance between the first index of the first run and the last index of the fourth run is <2^K. Then:
```
there exists b>0 with y_b=1 and k ≤ v_2(b) < K.
```
To prove it, read positions in reversed coordinates t=N−1−j. There is at most one boundary between consecutive dyadic blocks [q*2^K,(q+1)*2^K−1] across the four runs. At most one run is cut. If none is cut, one block contains at least two consecutive runs; if one is cut, one side of the cut has at least two consecutive intact runs. Thus two opposite runs lie wholly in the same block. Choose the unique point in each of those runs with t≡0 (mod 2^k). The two t have the same bits from K upward and have their low k bits all zero. Their two inverse Pascal sums differ. Some support index b participates in exactly one sum. To participate at all, its low k bits must be zero. To distinguish the sums, at least one of its bits in [k,K) must be nonzero. This forces the claimed annulus. The index b=0 never distinguishes the sums.

The certificate survives every right extension of x, because the runs are fixed and the proof works under every displacement of the dyadic block boundary. Distinct disjoint annuli certify distinct support entries.

## Application to the prime half-gap triangle (proved, using Shiu)

Index the odd primes q_0=3,q_1=5,... and put x_j=(q_j−1)/2 mod 2, so the two symbols are exactly the two units modulo 4. Shiu gives arbitrarily far monochrome runs of every specified length in *each* class. Starting at any k, choose four alternating runs of length 2^k, choose K>k so that they fit inside a span <2^K, and restart at k=K. By induction, any finite number of disjoint annuli can be certified by a finite prime prefix, and every longer prime prefix inherits all the certificates.

For a prefix of N odd primes, set g_j=(q_(j+1)−q_j)/2, j=0,...,N−2, and let c_d be the rightmost entry at depth d of the absolute-difference triangle on g (depth 0 is the input). For 0≤d≤N−2,
```
c_d mod 2 = y_(d+1).
```
Reduction mod 2 takes an absolute difference to XOR. The extra step follows from g_j mod 2=x_j XOR x_(j+1); equivalently the r-th right-edge bit of the triangle on x is the binomial row r read from the right. Thus a witness in [k,K) supplies an odd integer c_(b−1) at depth at least 2^k−1. For any fixed depth H start with 2^k−1≥H. For every B, a sufficiently long fixed prime prefix now forces at least B distinct odd entries of depth ≥H at *every* later endpoint. This proves the limit, not only a limsup.

### Consequence and limitations

For a proposed next half-gap t, the only new half-gap apex is obtained by the successive scalar comparisons z ↦ |z−c_d| starting from t. The largest t with apex at most 1 is 1+sum c_d: this value follows the all-plus branch through all comparisons and lands at 1; any larger one lands above 1. Hence that one-step largest safe half-gap tends to infinity unconditionally, in the sense of the new apex alone. This does not certify earlier apex entries. Nor does it show that the actual next prime gap lies in the safe set: holes can occur below the capacity, and the proven lower bound has no useful rate relative to the growing prime-gap bounds. For any fixed H and B, eventually all comparisons at depths d<H whose center c_d≤B satisfy the hole-free suffix inequality; the remaining centers are not controlled by this statement.

Periodic hostile: if the input residue word is periodic from the start with period 2^s, then for every prefix P reverse(x) has no support at depth r≥2^s: the mod-two difference operator at depth 2^s is I+shift^(2^s), so it annihilates the word. An eventually dyadic-periodic word can be treated by taking runs only after its transient and cannot have arbitrarily long monochrome runs of both symbols. A fixed dyadic wheel fails to reproduce the alternating-run input used here. Conversely, one long single-class run, even an infinite one, does not force this support.

## Three archive draws, and which information is retained

- [March 17: hidden comparison tournaments](https://github.com/eliottcassidy2000/math/commit/7f8374544a6d864cd80cf07b6725f66c5baa3836). Along the new boundary there is a sequence of two-vertex magnitude comparisons, whose winner determines which of two affine integer branches to take. The reduction to P deliberately forgets the winner and the magnitude: both signs agree modulo 2. We bound the original integer sum using only the support exposed by this map. This does not identify ordinary unmarked tournaments with P.
- [June 26: automaton fiber-mixing guardrail](https://github.com/eliottcassidy2000/math/commit/3e80b42e7055ad55dab4de260fa152b41b6663e6). The fiber probe here keeps one bit of the input but resolves output support by its least set bit. An unmarked weight bound alone cannot certify support beyond a particular depth; the disjoint annuli supply exactly that extra certificate. The integer magnitude and holes are still lost.
- [October 5: stitched sheets of modular multiplication tables](https://github.com/eliottcassidy2000/math/commit/28a8e9691c478b94510f88d8433c4e6e65bc0637). The tiny unit multiplication table mod 4 has two classes, encoded by x_j. Multiplication is XOR on those class bits and q_(j+1)/q_j gives the gap bit. The new input is not the table identity: it is the order-sensitive occurrence of arbitrarily long, alternating same-class runs of *consecutive primes*, supplied by Shiu. Substitute a fixed dyadic-periodic wheel and the stated hostile annihilates the high rows.

## Reproducible exact controls

For k=0,K=2, the four consecutive primes 23,29,31,37 supply the four length-one runs. For k=2,K=4 the four length-four runs start at 760453,760499,760537,760567 and the last ends at 760619. Therefore every prefix through 760619 or later has at least two distinct positive right-column parity entries, one with 0≤v_2(d+1)<2 and another with 2≤v_2(d+1)<4. This numerical lower bound illustrates the certificate; it is not a competitive estimate of the weight.

The replay checks all 84,574 binary words of lengths 4–16 containing four consecutive alternating bits, checks the two exact prime certificates in an Eratosthenes sieve, and tests the forced bands at varied endpoint phases.

```js
function primes(L){const sieve=new Uint8Array(L+1);let p=[];for(let k=2;k<=L;k++)if(!sieve[k]){p.push(k);if(k*k<=L)for(let j=k*k;j<=L;j+=k)sieve[j]=1;}return p;}

function ptransform(a){let y=a.slice();for(let bit=1;bit<y.length;bit*=2)for(let j=0;j<y.length;j++)if(j&bit)y[j]^=y[j-bit];return y;}
function witness(y,k){return y.findIndex((x,i)=>x&&i>0&&(i&(-i))>=2**(k[0])&&(i&(-i))<2**(k[1]));}

let count=0;
for(let n=4;n<=16;n++) for(let u=0;u<2**n;u++){
  const w=Array.from({length:n},(_,i)=>(u>>i)&1);
  if(!w.some((v,i)=>i+3<n&&v!==w[i+1]&&v===w[i+2]&&v!==w[i+3]))continue;
  if(witness(ptransform(w.reverse()),[0,2])<0)throw Error("word");
  count++;
}
const p=primes(1000000).slice(1), x=p.map(q=>(q>>1)&1);
for(const [i,a,L,k,K] of [[7,[23,29,31,37],1,0,2],
                         [61011,[760453,760499,760537,760567],4,2,4]]){
  if(i+4*L-1-i>=2**K||!a.every((q,j)=>p[i+j*L]===q))throw Error("starts");
  for(let j=0;j<4*L;j++)if(x[i+j] !== (x[i] ^ (Math.floor(j/L)&1)))throw Error("runs");
  if(i===61011&&p[i+4*L-1]!==760619)throw Error("end");
}
const sampled=[61027,61028,61032,61039,61040,65536,65537,70000];
for(const n of sampled){
  const y=ptransform(x.slice(0,n).reverse());
  if(witness(y,[0,2])<0||witness(y,[2,4])<0)throw Error("endpoint");
}
if(count!==84574)throw Error("count");
console.log({count, primeEndpoints:sampled.length});
```
