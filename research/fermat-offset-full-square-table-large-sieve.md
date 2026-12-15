# The full square table gives an O(sqrt H) Fermat-offset sieve

The [three-neighbor sieve](https://github.com/eliottcassidy2000/math/blob/4a6a568a88e9096e89532d47e261e3ae28360b22/research/fermat-orientation-three-neighbor-odd-prime-sieve.md) tests the h−1 and h+1 rows and keeps a separate lift sign at h. Keep those marks, but test the other rows too. For
```
M=2^(2^(n−1)), D=M²+1=F_n, n>=2,
b²=2Mh−h²+1 = D−(h−M)²,
```
the offsets permitting an integer b in **any** interval of length H number **O(sqrt H)** for H>=1, with an absolute constant independent of the rung and interval origin. The proof is an upper bound on candidate offsets, not a second orientation or a primality result.

## 1. The full local multiplication table

Let p be an odd prime not dividing D and write chi for the quadratic character, with chi(0)=0. Put x=h−M. The conic x²+b²=D has exactly p−chi(−1) points modulo p: in the split case parameterize (x+ib)(x−ib)=D by p−1 units, and in the nonsplit case take the norm fiber in F_(p²), of size p+1. There are z=1+chi(D) rows with b=0. Every other surviving row has two signs. Therefore the exact number of allowable offset rows is

    nu(p) = (p−chi(−1)+1+chi(D))/2 <= (p+3)/2.

The norm is a multiplication-table read: project a norm fiber onto its x-coordinate and retain the sign of the other coordinate. It is not just a Jacobi symbol on the product of the two neighbors. At p^k the count is also exact:

    nu(p^k) = (nu(p)−z)p^(k−1) + z Q_k,
    Q_k = 1 + (1/2) sum_{1<=i, 2i<k} phi(p^(k−2i)).

The ordinary two-root rows allow every lift of x; at b=0 the derivative −2x of D−x² is a unit, so its values in the lifted row biject to all multiples of p. Among these values the square residues are zero and the even-valuation unit-square classes, giving Q_k. In the inverse limit each singular mod-p row keeps exactly 1/[2(p+1)] of its own lifts. The three anchored rows from the prior note still carry more specific signs and exact valuations; the count above measures all rows and does not replace those marks.

## 2. Uniform large-sieve denominator

Discard primes 2, 3 and primes dividing D for this estimate. For every other p, the [arithmetic large sieve of Montgomery](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) assigns weight

    g(p) = (p−nu(p))/nu(p) >= (p−3)/(p+3).

For an offset set A in an interval of length H, its bound is |A| <= (H+Q²)/G(Q) up to the harmless rounding of H, where G(Q) is the sum of the multiplicative products g(q) over squarefree q<=Q coprime to 6D. The key point is G(Q) >> Q **uniformly** in n.

Every prime divisor p of F_n has ord_p(2)=2^(n+1): its 2^n power is −1 and its order divides the next power of two. Hence all such p are at least 2^(n+1)+1. This single return-time mark bounds the full exceptional bank, even without factoring F_n:
    
    sum_{p|D} 1/p
    <= log D / [(2^(n+1)+1) log(2^(n+1)+1)]
    < 1/5   (n>=2).

The last bound follows from log D<(2^n+1)log 2. Squarefree integers q<=Q coprime to 6 number (3/pi²)Q+O(sqrt Q), by the standard squarefree inclusion–exclusion. Removing multiples of divisors of D costs at most Q sum_{p|D}1/p <= Q/5. Finally by summing over p first, among all q<=Q the average of sum_{p|q,p>=5} 1/p is at most sum_{j>=5}1/j² <=1/4. At most Q/40 integers have that sum greater than 10. A positive absolute fraction of all q remain for sufficiently large Q. For each of them log g(q)>=−15 sum_{p|q}1/p>=−150, since log((p+3)/(p−3))<=6/(p−3)<=15/p for p>=5. This proves the denominator claim, and taking Q comparable to sqrt H establishes the bound. Small H is absorbed in the absolute constant.

This is stronger than exploiting only the successive old Fermat factors, although that has a clean table reading too. If p divides F_j and n>=j+2 then M≡1 mod p, so the later row becomes x centered at 1 with b²=2−(h−1)². For j>=2 such p is 1 mod 8, so the old neighbor sieve removes no class there, while the full stabilized row retains only (p+1)/2. This is order-of-doubling stabilization in a particular residue ring, not a claim of eight-rung Bott periodicity.

## 3. The two mod-eight folds are separate marked charts of one conic

Since M is a multiple of four, h≡2 mod 4 is impossible modulo 8. On the admissible **even** lane h=4t define N_+=6h+1=24t+1 and N_−=6h−1=24t−1. These are the 1 mod 8 and 7 mod 8 readings, with the additional mod-3 compatibility needed for division by six. For sigma=±1 the exact transported row is

    (6b)² + (N_sigma−sigma−6M)² = 36D.

At every p^k with p>=5 the two affine inverse charts h=(N_sigma−sigma)/6 are bijections, translation by two relates their table rows, and the three anchored rows remain marked at N_sigma=sigma−6, sigma, sigma+6. At p=3 the affine change is not a unit, so keep h or the extra input digit rather than dividing in the ring. Odd h is not covered by these two charts; the O(sqrt H) bound does not assume h is even. This is a statement about the two **marked arithmetic folds**, not about arbitrary iteration of the usual Collatz map.

This extends the archive's [marked Collatz/Bott test](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_bott_marked_periodicity_20261007d.md) and [Fermat doubling Clifford clock](https://github.com/eliottcassidy2000/math/blob/8ee13e71f68aed5d2cf78c50dd4e42897061bfed/05-knowledge/results/fermat_bott_doubling_gaussian_petersen_spin_20261209.md). The real Bott block remembers the cyclic clock even at a composite rung; the present upper bound uses that clock only to bound reciprocals of the exceptional table primes, and the marked conic supplies the excluded residues. No Bott equivalence is being used to claim arithmetic descent.

For the archived F₅ second orientation (a,b)=(62264,20449), the offset is h=3272, with neighbors 3271, 2³·409, 3·1091. Its two table addresses are 19633 and 19631; the named middle root is −1 modulo 409.

## Direct prime-power and clock replay

```js
const f=(u)=>{let x=[];for(let p=2;p*p<=u;p++)if(u%p===0){let e=0;while(u%p===0){u/=p;e++;}x.push([p,e]);}if(u>1)x.push([u,1]);return x;};
const primes=[3,5,7,11,13,17,19,23,29,31,37,41], mod=(x,m)=>(x%m+m)%m;
const res=(a,p)=>a===0?0:Array.from({length:p},(_,x)=>x*x%p).includes(a)?1:-1;
let checks=0,clock=[];
for(let n=2;n<=8;n++)for(const p of primes)for(let k=1;k<=3&&p**k<=70000;k++){
 let m=p**k,M=2%m;for(let t=0;t<n-1;t++)M=M*M%m;
 const D=(M*M+1)%m;if(D%p===0)continue;
 const Z=1+res(D%p,p),v=(p-res(p-1,p)+Z)/2;
 let Q=1;for(let i=1;2*i<k;i++)Q+=(p**(k-2*i)-p**(k-2*i-1))/2;
 const sq=new Set(Array.from({length:m},(_,t)=>t*t%m));let count=0;
 for(let h=0;h<m;h++)if(sq.has(mod(2*M*h-h*h+1,m)))count++;
 if(count!==(v-Z)*p**(k-1)+Z*Q)throw [n,p,k,count,v,Z,Q];
 checks++;
}
for(const [j,p] of [[1,5],[2,17],[3,257],[4,65537],[5,641],[5,6700417]]){
 const P=BigInt(p),power=(a,b)=>{let z=1n;while(b){if(b&1n)z=z*a%P;a=a*a%P;b>>=1n;}return z;};
 if(power(2n,1n<<BigInt(j))!==P-1n)throw [j,p];
 clock.push([j,p]);
}
const h=3272,b=20449;
console.log({checks,clock,h,neighbors:[h-1,h,h+1].map(f),middle:b%409,fold:[6*h+1,6*h-1]});
```
