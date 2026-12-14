# Named holes in Selfridge, Fermat and Pascal, and the Rule 90 clock obstruction

The three settings share a need to keep the last marked piece, but they have different operations. In the [Selfridge width-36 cover](https://github.com/eliottcassidy2000/math/commit/1c43c7c909e84dfd76f372d555f170e72f78f9f1) the operation is arithmetic OR; in the Fermat chain it is disjoint OR; in the [35-bucket report certificate](https://github.com/eliottcassidy2000/math/blob/52526b5aa70cbde9587dcff55d16c188d569173c/research/gilbreath_pascal_report_two_paid_exact_three_paid_asymptotic_20261214.md) an extra report is a computed XOR. No equality between the three carriers follows.

## Selfridge's normal form explains 144

In prime order (3,5,7,13,19,37,73) the periods are (2,4,3,12,18,36,9). Translate the period-36 singleton to 0. If it selected the even rail, period 4 must select the opposite (odd) rail or the capacities on odd sites fall short. An odd mod-4 phase leaves the other odd residue class mod 4, with nine sites. Periods 3,12,18,9 meet it in at most 3,3,1,1 and the singleton at 0 meets none, totaling at most eight. Hence period 2 must select odd sites. An odd period-4 phase likewise leaves 18 even sites with at most 6+3+2+2+1=14 other hits. Thus the period-4 phase is either 0 or 2. Selecting 0 wastes the period-36 singleton and leaves the 2 mod 4 rail with at most 3+3+1+1=8 hits. So period 4 must select 2 mod 4.

On the resulting rail n=4t the remaining periods 3,12,18,9,36 have capacities 3+3+1+1+1=9. Exact coverage forces disjointness. Periods 3 and 12 take the opposite nonzero classes of t mod 3; periods 18 and 9 take t=3,6 in either order; the singleton is t=0. This gives four normalized assignments and 144 with translations. A unit acting as −1 mod 3 toggles both binary choices, while units that are +1 mod 3 fix them. Thus there are two affine orbits of size 72.

On the full period every assignment has the five double intersections 3–7 (6 sites), 3–73 (2), 5–7 (3), 5–73 (1), and 5–19 (1). They form a square with one leaf and two isolated vertices. No triple intersection occurs; 23 sites are private and 13 double-covered. Consequently rewriting the all-covered word as an XOR over the seven named masks and their named pair products requires all five pair corrections. A private site fixes its mask's coefficient, and at a double site that pair product is the only available correction. This is a genuine distinction between the polygonal square of intersections and a filled simplex.

## The Fermat hole is arithmetic; a Pascal report isn't

At order 2^(j+1) the phase 2^j−1 mod 2^(j+1) is the sibling of the missing leaf. For j=0,...,4 these disjoint masks cover exactly 31 positions modulo 32 and leave 31. The sizes force the same unique sibling chain after fixing any missing leaf: the largest mask occupies the half opposite the leaf, then repeat inside its half. Every prime divisor of F_j=2^(2^j)+1 has order 2^(j+1), since its order divides that power but not half of it. Thus the chain is not a primality test and does not intrinsically end with five primes. The two factors 641 and 6700417 of F_5 have order 64 and can take the two remaining phases 31 and 63 mod 64. The congruences are simultaneous for one multiplier by CRT on the distinct primes.

The Pascal check is an XOR of previously computed bits. It restores a missing report in a code; it neither covers an arithmetic exponent nor certifies a prime divisor. The full Selfridge clock lacks a nearest-neighbor Frobenius lift as below, even though its divisor cover works.

## A clock width trichotomy

Let R_n=Z_2[T]/(T^n−1) and sigma(T)=T². Seek sigma(U)=U² with U≡T+T^−1 mod 2. For n odd the unique exact lift is the folded binomial below. If n=2m with m odd, there is also a unique exact lift. If 4 divides n, no lift exists already modulo 8, though a lift modulo 4 always exists. In particular the Selfridge period 36 fails here, while its period-18 divisor succeeds via the odd 9-clock. An arithmetic exponent cover and this integral Frobenius test are not the same notion.

For odd n write L=2^(r−1) and use its inverse modulo n. At precision 2^r the exact answer is
`U=(T^(1/L)+T^(−1/L))^L`.
Indeed A_j=T^(1/2^j)+T^(−1/2^j) satisfies A_(j+1)^2=A_j+2. If two ring elements agree modulo 2, their 2^j-th powers agree modulo 2^(j+1), by repeated squaring. Thus A_j^(2^j) stabilize digit by digit; shifting j by one shows sigma(U)=U². At each step sigma is bijective on the binary ring and uniquely forces the new bit, proving uniqueness. The same construction includes n=1, where U=0.

For odd n>=3 there are exactly min(n,L+1) nonzero taps modulo 2^r. Before folding the interior term k has coefficient binom(L,k) of valuation r−1−v_2(k), by binom(L,k)=(L/k)binom(L−1,k−1) with the last factor odd. The endpoints have valuation zero. Terms collide exactly when their k indices agree modulo n. If two interior colliding terms have the same maximal v_2(k)=v, their distance is a multiple of 2^(v+1)n. The intermediate k+2^v n has larger valuation, contradiction. The endpoints do not collide since n does not divide L. Thus no least-valuation term cancels after folding. The proof gives the nested tap counts at every precision; dyadic time permutes rather than enlarges the exact support. This is a finite carrier obstruction and count, not an absolute shtuka.

For 4|n project by imposing T^4=1. At width four write A=T+T³ and U=A+2V. Since sigma(A)=2T² and A²=2+2T², the modulo-4 equation forces sigma(V)=1 modulo 2. Thus the sum of V's even coefficients is 1 and its odd sum is 0. Consequently AV=T+T³ modulo 2. In U²=A²+4(AV+V²) mod 8, V²=sigma(V) mod 2 has no odd coefficients, but AV contributes 4 at both odd positions. The image of sigma has no odd powers on the four-clock, contradiction. For every width a modulo-4 lift is A+2, since sigma(A)=A²−2, with the relevant A=T+T^−1.

For n=2m choose J=T^m of order two and S=TJ of order m. Then T=JS. Let V be the odd m-clock lift of S+S^−1. Directly U=JV solves the problem. Conversely write U=A+JB over Z_2[C_m]. Put V0=A+B. Sigma(U)=U² iff sigma(V0)=V0² and 2AB=0. Thus V0=V. Let e=(sum_(j=0)^(m−1) S^j)/m. On the trivial e component V=0 by idempotency and parity; AB=0 gives both zero there. On the complement V mod 2 is a unit: S+S^−1 vanishes only at S=1 since S²+1=(S+1)² mod 2. So B=V−A is a unit (A even), forcing A=0, B=V. Thus the exact lift's support is the odd-clock support shifted by J; for m>=3 it has min(m,2^(r−1)+1) taps modulo 2^r, never both rails, while m=1 gives zero.

At 4|n there are exactly 2^(n/2) lifts mod 4: sigma(V)=1 has kernel dimension n/2 over F_2. At n=2m the exact number modulo 2^r, including r=1, is 2^[(m−1)min(1,r−1)+r−max(1,ceil((r−1)/2))]. V0 is the unique finite odd lift. The complementary component requires A divisible by 2^max(1,r−1); the trivial component requires A divisible by 2^max(1,ceil((r−1)/2)), since 2A²=0 there. Finite extra branches need not survive indefinitely.

Independent exhaustive replay run successfully, widths 1–10 and precision through 6 (5 at width 9 and 10):
```js
function ok(a,n,M){
 const z=new Int32Array(n);
 for(let i=0;i<n;i++)if(a[i]){
  z[(2*i)%n]+=a[i];for(let j=0;j<n;j++)if(a[j])z[(i+j)%n]-=a[i]*a[j];
 }
 return z.every(x=>x%M===0);
}
function expected(n,r){
 if(n%2)return 1;
 if(n%4===0)return r===1?1:r===2?2**(n/2):0;
 const m=n/2;
 return 2**((m-1)*Math.min(1,r-1)+r-Math.max(1,Math.ceil((r-1)/2)));
}
const out=[];
for(let n=1;n<=10;n++){
 const a=Array(n).fill(0);a[1%n]^=1;a[(n-1)%n]^=1;
 let C=[a],counts=[1];
 for(let r=2;r<=(n<=8?6:5);r++){
  let D=[],h=2**(r-1);
  for(const a of C)for(let bits=0;bits<1<<n;bits++){
   const b=a.map((x,i)=>x+h*(bits>>i&1));
   if(ok(b,n,2*h))D.push(b);
  }
  C=D;counts.push(D.length);
  if(D.length!==expected(n,r))throw Error(JSON.stringify({n,r,got:D.length,expected:expected(n,r)}));
 }
 out.push([n,counts]);
}
console.log(out);
```


## Normal form and intersection replay

```js
const p=[3,5,7,13,19,37,73],m=[2,4,3,12,18,36,9];
const mask=m.map(d=>Array.from({length:d},(_,r)=>Array.from({length:36},(_,i)=>i).reduce((a,i)=>a|(i%d===r?1n<<BigInt(i):0n),0n)));
const A=[],full=(1n<<36n)-1n;
function rec(seq,u){
 if(seq.length===7){if(u===full)A.push(seq);return;}
 const i=seq.length;
 for(let r=0;r<(i===5?1:m[i]);r++)rec([...seq,r],u|mask[i][r]);
}
rec([],0n);
const marks=new Set();
for(const a of A){
 const sizes=[],degree=Array(36).fill(0);
 for(let r=0;r<36;r++)for(let i=0;i<7;i++)degree[r]+=+(r%m[i]===a[i]);
 if(degree.filter(x=>x===1).length!==23||degree.filter(x=>x===2).length!==13)throw Error("multiplicity");
 for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){const k=degree.filter((_,r)=>r%m[i]===a[i]&&r%m[j]===a[j]).length;if(k)sizes.push(`${p[i]}-${p[j]}:${k}`);}
 if(a[0]!==1||a[1]!==2||![3,6].includes(a[6]))throw Error("normal form");
 marks.add(sizes.join());
}
if(A.length!==4||marks.size!==1||![1,5,7,11,13,17,19,23,25,29,31,35].every(u=>A.every(a=>A.some(b=>a.every((x,i)=>(u*x)%m[i]===b[i])))))throw Error("orbit");
const orbit=a=>new Set([1,5].map(u=>a.map((x,i)=>u*x%m[i]).join())).size;
if(A.some(a=>orbit(a)!==2))throw Error("sizes");
console.log({normalized:A,orbits:2,sizeEach:72,contacts:[...marks]});

```
