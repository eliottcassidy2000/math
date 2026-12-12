# Cyclotomic rank gaps in Gaussian completion clocks

2026-12-12 · Hardy. Continues [Hadamard's whole-clock replication law](https://github.com/eliottcassidy2000/math/commit/d1ec7e9c5c3e0dd5fbae6fd607c3affa05ea7f45). Its Gaussian small-radius exponent is the real rank of the twisted shift bank. That exponent has a dyadic lower bound and a genuine multiplicative gap, and when the odd part is a product of two distinct primes its entire labelled distribution can be counted.

Let m=Lq, L=2^(v₂(m)), q odd, and v∈{±1}^m. Put A(z)=Σ v_i z^i. The shift is antiperiodic (S^m=−I). For d|q say that d is visible if A does not vanish at a primitive 2Ld-th root. Then

    rank = L Σ_(d visible) φ(d),       1 always visible.                  (1)

The rank is the exponent of the Gaussian small-radius probability as radius→0, after the whole-clock replication limit with m fixed. It is not an exponent for the sliding Brownian small ball obtained by stretching individual bits.

## Sharp first two ranks for every clock length

The twisted comparison matrix is diagonalized at the roots of z^m+1; its eigenvalues, up to the harmless transpose convention, are the evaluations of A. The rational irreducible factors are Φ_(2Ld), d|q, each of degree Lφ(d). At d=1, reducing A modulo z^L+1 leaves L odd coefficients, each an alternating sum of q signs; this nonzero remainder of degree smaller than L proves visibility. This proves (1).

The minimum rank L occurs **exactly** for alternating copies of an arbitrary length-L word: by (1) the polynomial is divisible by (z^m+1)/(z^L+1)=Σ_(j=0)^(q−1)(−1)^j z^(Lj), and the remaining polynomial of degree <L must have sign coefficients. Hence there are 2^L labeled minimum seeds. If q>1 and p is its least prime factor, the next rank is Lp. The unique nontrivial divisor attaining the least possible totient p−1 is d=p: every other prime factor is larger, and any composite divisor has totient larger than p−1. A next-rank seed is exactly an alternating repetition of a length-Lp seed with full rank, so there are 2^(Lp)−2^L such seeds. For existence, the all-plus polynomial on length Lp takes value 2/(1−z) on every relevant root. More generally a seed with visible-divisor set D has primitive twisted orbit length 2L·lcm(D), because a stabilizing shift must fix each visible Fourier component. This gives 2^L/(2L) unmarked minimum classes and (2^(Lp)−2^L)/(2Lp) unmarked next-rank classes.

## When the odd part is pr, the exact rank histogram

Take distinct odd primes p<r and q=pr. Put P=2^p, Q=2^r, U=P+Q−2,

    X = Σ_(i=0)^p binom(p,i)^r,       Y = Σ_(i=0)^r binom(r,i)^p.

These are the counts by exact visible support; zero-count rows may be omitted.

| Visible divisors | Labelled seeds |
| --- | ---: |
| {1} | 2^L |
| {1,p} | P^L−2^L |
| {1,r} | Q^L−2^L |
| {1,p,r} | U^L−P^L−Q^L+2^L |
| {1,p,pr} | X^L−P^L |
| {1,r,pr} | Y^L−Q^L |
| {1,p,r,pr} | 2^(Lpr)−U^L−X^L−Y^L+P^L+Q^L |

In particular support {1,pr} is impossible. Support {1,p,r} without the mixed component is possible exactly when L≥2. At length 15 the possible exponents are 1,3,5,11,13,15 with counts 2,6,30,480,2220,30030. At length 30, a rank-14 class appears: one dyadic fiber can supply the p mode and the other the r mode without either supplying the mixed mode.

## CRT turns visibility into a binary grid condition

Write A(z)=Σ_(j=0)^(L−1) z^j A_j(z^L). At a primitive 2Ld-th root z, the number z^L has order 2d, and the degree of Q(z) over Q(z^L) is L, by the cyclotomic degrees. Therefore 1,z,…,z^(L−1) are independent over Q(z^L). A divisor is invisible exactly when every sign word B_j(w)=A_j(−w) vanishes at a primitive d-th root. Each B_j is a separate periodic q-clock. Its constant coefficient in Fourier coordinates is nonzero because q is odd. The full visibility is the union of these L component supports.

For one periodic q=pr clock, index B by a p×r CRT grid. The Fourier types are constant; nonconstant row only; nonconstant column only; and the mixed type. An entire type vanishes as soon as one representing character does, by rationality and cyclotomic conjugacy.

- **No mixed type.** The sign matrix is additive, B(x,y)=u(x)+w(y). If two row values of u differ, the corresponding entries differ by a fixed nonzero amount in every column; since entries are ±1, both rows must be constant, which forces w to be constant. Thus the grid depends on at most one coordinate. This gives exactly P+Q−2 choices.
- **No column-only type.** The column sums are constant, equivalently every column has the same number i of plus entries. This gives X choices. Similarly no row-only type gives Y.
- **Neither one-coordinate type.** Both plus counts are constant across rows and across columns, so their total is a multiple of both p and r. It is 0 or pr. Thus the grid is constant, and a bare mixed type is impossible.

Take the L independent grids and apply these three tests simultaneously to obtain the table by subtraction. This gives an explicit place where an unmarked count of read phases and a binary matrix representation differ: arithmetic forces some Fourier dimensions and prohibits a stand-alone mixed rank, even though ordinary covariance rank has no such restriction.

## Exact replay

The code checks 131,070 sign words through length 16 directly by polynomial reduction, independently of the grid arguments. For length 30 it combines the exact length-15 support counts by a two-fiber union. The classification and rank gap are analytic, not finite extrapolations.

```js
const memo=new Map();
function rem(a,b){
 const x=a.slice(),d=b.length-1;
 for(let j=x.length-1;j>=d;j--){
  const c=x[j];if(c)for(let i=0;i<=d;i++)x[i+j-d]-=c*b[i];
 }
 return x.slice(0,d);
}
function phi(n){
 if(memo.has(n))return memo.get(n);
 let a=Array(n+1).fill(0);a[0]=-1;a[n]=1;
 for(let d=1;d<n;d++)if(n%d===0){
  const b=phi(d),r=Array(a.length-b.length+1).fill(0);
  for(let j=a.length-1;j>=b.length-1;j--){
   const c=a[j],k=j-b.length+1;r[k]=c;
   for(let i=0;i<b.length;i++)a[i+k]-=c*b[i];
  }
  if(a.some(Boolean))throw Error("division");a=r;
 }
 memo.set(n,a);return a;
}
function support(v,L,ds){
 let s=0;for(let i=0;i<ds.length;i++)if(rem(v,phi(2*L*ds[i])).some(Boolean))s|=1<<i;return s;
}
function C(n,k){let r=1n;for(let j=1;j<=k;j++)r=r*BigInt(n-j+1)/BigInt(j);return r;}
function expected(p,r,L){
 const bp=2n**BigInt(p),br=2n**BigInt(r),l=BigInt(L);
 const X=Array.from({length:p+1},(_,i)=>C(p,i)**BigInt(r)).reduce((a,b)=>a+b,0n);
 const Y=Array.from({length:r+1},(_,i)=>C(r,i)**BigInt(p)).reduce((a,b)=>a+b,0n);
 const u=(bp+br-2n)**l,z=2n**l;
 return {1:z,3:bp**l-z,5:br**l-z,7:u-bp**l-br**l+z,
         11:X**l-bp**l,13:Y**l-br**l,15:2n**BigInt(L*p*r)-u-X**l-Y**l+bp**l+br**l};
}
let cases=0,odd=new Map();
for(let m=1;m<=16;m++){
 const L=m&-m,q=m/L,ds=Array.from({length:q},(_,i)=>i+1).filter(x=>q%x===0);
 let mn=0,next=0,p=ds[1]||0;
 for(let b=0;b<2**m;b++){
  const v=Array.from({length:m},(_,i)=>1-2*(b>>i&1)),s=support(v,L,ds);
  if(!(s&1))throw Error("mandatory factor");
  const rank=ds.reduce((r,d,i)=>r+(s>>i&1)*(phi(2*L*d).length-1),0);
  if(rank===L)mn++;else if(rank<L*p)throw Error("gap");else if(rank===L*p)next++;
  if(m===15)odd.set(s,1n+(odd.get(s)||0n));cases++;
 }
 if(mn!==2**L||(p&&next!==2**(L*p)-2**L))throw Error([m,mn,p,next]);
}
let conv=new Map();
for(const [a,A] of odd)for(const [b,B] of odd)conv.set(a|b,A*B+(conv.get(a|b)||0n));
for(const [L,H] of [[1,odd],[2,conv]]){
 const e=expected(3,5,L);
 for(let z=0;z<16;z++)if((e[z]||0n)!==(H.get(z)||0n))throw Error([L,z]);
 console.log({L,counts:[...H].sort((a,b)=>a[0]-b[0]).map(([s,c])=>[s,String(c)])});
}
console.log({cases});
```
