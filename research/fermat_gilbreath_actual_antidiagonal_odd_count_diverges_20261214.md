# The number of odd cells on the actual right antidiagonal tends to infinity

This addresses the antidiagonal used in [Perez Ibarra–Flores Rodriguez, Section 10](https://arxiv.org/html/2612.17568v1#S10), not a fixed horizontal row. It is unconditional on consecutive primes and holds along every endpoint, not only along dyadic endpoints. It gives no rate and no control of the required restricted part of that antidiagonal.

## The statement and two-coordinate read

Let p_0=3,p_1=5,... be the odd primes and b_i=(p_i−1)/2 mod 2. Put x_i=(p_(i+1)−p_i)/2−1, and let D be the adjacent absolute-difference operator. For n gaps let w_t=(D^t x)_(n−1−t), 0≤t<n. Then
```
#{t<n : w_t odd} -> infinity as n -> infinity.
```
The same statement holds for half-gaps before subtracting 1, since shifting the entire top row changes only its depth-zero cell.

Reverse the prime endings r_j=b_(n−j), 0≤j≤n, and let c_j=Σ_i binom(j,i)r_i mod 2 be the binary Pascal transform. Since x_i mod 2=b_i+b_(i+1)+1, the parity of w_t is c_(t+1)+1[t=0]. The two supports therefore differ by at most two marks (c_0 and the toggle at c_1). The binary Pascal transform is an involution: the product coefficient from column i to row j is binom(j,i)2^(j−i) modulo 2. Consequently, by Lucas,
```
 b_u = XOR over d in supp(c) of 1[d submask of n−u],   0≤u≤n.
```
Here the endpoint n is a moving address, while the forward index u is fixed. This is not the earlier [sparse left/right difference census](https://github.com/eliottcassidy2000/math/commit/388aa632ae8a8370569992675303ca6063b3addb), which treated the XOR of the two edge words.

## General compactness lemma for moving Lucas columns

If a binary tape b has bounded support in those reversed Pascal transforms along an unbounded sequence of endpoints n, then b agrees outside a density-zero set with a word of fixed dyadic period.

Take a subsequence with exactly K marks, ordered each time as d_1(n),...,d_K(n). Pass again so n converges to alpha in Z_2 and each d_j(n) converges bitwise to a mask D_j that may have infinitely many occupied bits. Take a diagonal subsequence so the individual marked-column values at each fixed forward index u also converge (they are bits). Write a_R=alpha mod 2^R, chosen nonnegative. Either the ordinary integers a_R grow without bound, or eventually a_R=A for an ordinary nonnegative integer A.

* **Infinite limit mask:** For each R, any nonzero limiting value must satisfy all occupied low bits of D_j in (alpha−u) mod 2^R. If there are h_R such bits this condition has density 2^(−h_R) on the forward index u, since u↦alpha−u permutes the residue classes. As h_R tends to infinity, this column is supported on a set of upper density zero.
* **Finite limit mask:** Being nonzero requires the fixed low-bit test (alpha−u) & D_j = D_j. Beyond a possible finite initial segment the column is either that test or identically zero. To see this, take any two fixed indices u,v passing the test. If a_R grows, choose R beyond the mask and large enough that a_R≥max(u,v). If a_R=A eventually, consider u,v>A and choose R beyond the mask with 2^R>max(u,v). For large subsequence endpoints, the low mask has stabilized and in both subtractions the high part of n−u and n−v is the same: both subtract with no borrow in the first case, and both borrow exactly one in the second. Thus their column values agree. Indices failing the low-bit test are already zero. Each of these finite columns is therefore eventually periodic of dyadic period.

The limiting XOR equals the original b at every fixed index. A finite XOR of the periodic parts is periodic, and a finite union of the exceptional supports still has upper density zero.

## Prime obstruction and the gap to cooling

The genuine prime-ending tape stays a positive Hamming fraction away from **every fixed-period** word. For a period P, every constant 0 block of length P forces k edits if the candidate period has k ones, and every constant 1 block forces P−k. A site belongs to at most P overlapping blocks, so the repair is at least the smaller constant-block count; see the [earlier repair lemma](https://github.com/eliottcassidy2000/math/commit/ae4f131d584d77b84af144ef5b25cf08d046676e). [Maynard, Theorem 3.3](https://arxiv.org/pdf/1405.2593#page=3) gives a positive proportion of both types of constant block for each fixed P. Apply it to starts below X/2 so the short spans remain in the prefix through X. This contradicts periodic agreement outside a density-zero set. Hence for each K, every sufficiently late actual right antidiagonal has more than K odd cells.

The Granville-type random theorem counts at least order n q_*(n) odd entries in a **specified sub-band** and separately bounds the deep heights before installing a hole-free extension window. Here the full-width count merely diverges; it might be small compared with the shallow gap bound, or sit in the wrong part of the antidiagonal. It supplies neither the sub-band estimate nor the deep cap, and it does not prove Gilbreath or imply endpoint equidistribution along sparse prime indices.

## Finite check

In the normalized gap convention, at 65,536 gaps the endpoint is prime 821651 and the right antidiagonal contains 32,704 odd entries. On widths 32768 through 65535 the least observed count is 16,181 at width 32,804. These are a census, not an analytical rate. The bit-parallel implementation updates the reversed parity coefficients by c'_(j+1)=c'_j XOR c_j and checks its count against the literal integer triangle through width 256.
```js
const P=1000000,N=65536,sieve=new Uint8Array(P/2+1),prime=[];
for(let p=3;p*p<=P;p+=2)if(!sieve[p>>1])for(let n=p*p;n<=P;n+=2*p)sieve[n>>1]=1;
for(let p=3;p<=P&&prime.length<=N;p+=2)if(!sieve[p>>1])prime.push(p);
function pop(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
function prefix(x){x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;x^=x<<16;return x;}
const a=new Uint32Array((N>>>5)+1), b=a.slice();let v=a,w=b,q;const stats=[],samples=[];
for(let n=0;n<=N;n++){
 const mask=-(prime[n]>>1&1);let carry=0,wt=0;
 for(let j=0;j<=n>>>5;j++){
  const x=prefix(v[j])^-carry;let out=((x<<1)|carry)^mask;
  carry=x>>>31;
  if(j===(n>>>5)&& (n&31)!==31)out&=(1<<((n&31)+1))-1;
  w[j]=out;wt+=pop(out);
 }
 q=v;v=w;w=q;
 if(n===0)continue;
 const signed=wt-(v[0]&1)+1-2*(v[0]>>1&1);
 const g=Math.floor(Math.log2(n));const s=stats[g]??={lo:n,hi:n,min:signed,minN:n,max:signed};
 s.hi=n;if(signed<s.min){s.min=signed;s.minN=n}if(signed>s.max)s.max=signed;
 if(n<=256){
  let x=prime.slice(1,n+1).map((p,i)=>(p-prime[i])/2-1), count=0;
  for(let d=0;x.length;d++){count+=x.at(-1)&1;x=x.slice(1).map((p,i)=>Math.abs(p-x[i]));}
  if(count!==signed)throw Error('integer replay '+n+' '+count+' '+signed);
 }
 if((n&(n-1))===0&&n>=512)samples.push([n,prime[n],signed]);
}
console.log(JSON.stringify({N,last:prime[N],stats:stats.slice(8),samples}));
```
