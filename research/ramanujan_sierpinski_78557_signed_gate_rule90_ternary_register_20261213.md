# The 78,557 cover: a signed period gate and two different cellular clocks

**Archive entry points.** The [September Gilbreath–Fermat note](../05-knowledge/results/gilbreath_fermat_platonic_20260926.md) identifies the binary Sierpiński automaton; the [October 3-adic Sierpiński tournament](../01-canon/theorems/THM-4754-three-adic-sierpinski-tournament-collatz-arc-flip-steiner-midpoint.md) uses a ternary *address* tree. Neither is automatically the exponent covering problem. Compare the [signed-cover obstructions for smaller candidates](sierpinski_five_candidates_period_gcd_barrier_20261213.md), the [same-day bank-minimality result](https://github.com/eliottcassidy2000/math/commit/30fbd7d1a59a99c29a047ff63df071bff0a5231f), and the [odd Moore-clock and Collatz chart](../05-knowledge/results/ternary_euler_moore_curry_20261209/README.md). The [3,5,15 Moore interpolation note](../05-knowledge/results/moore_3_5_15_interpolation_hinge_spc_20261208.md) defines the separate rooted-simplex degrees and 6–18–36 hinge; it is not a statement about divisibility certificates.

## 1. One signed exponent certifies the least period

Use a finite prime-cover certificate for 78557·2^n+1 and let L be any common multiple of its active primes' doubling orders. Apply the certificate to a positive n≡−9 mod L. For the prime p that covers it, multiplying the congruence by 2^9 gives
```
p | 78557 + 2^9 = 79069 = 37·2137.
```
Both factors are prime and their doubling orders are 36 and 1068=12·89. Hence **36 | L or 1068 | L**. In particular, below 1068 only multiples of 36 can be periods, and all those multiples work by lifting [Selfridge's seven-prime cover](https://www.cs.uwyo.edu/~ruben/static/pdf/sierpinski.pdf). This proves least *certificate period* 36 for the fixed multiplier, not least multiplier, and does not assert a cover of period 1068.

At period 36 exhaust the available primes from 2^36−1=3³·5·7·13·19·37·73·109. The classical seven are individually forced: their private addresses, in that order, can be chosen as 0,9,7,11,15,27,3. The remaining prime 109 covers 31 only, already covered by 7. Thus the seven-prime bank is the unique inclusion-minimal bank with period dividing 36 for this multiplier. This is different from minimizing multiplier over one fixed bank. The occurrence of 89 in the alternative period is an exact factor, not a claim about a Golay code or a modulus applied as a divisor.

## 2. The actual two-trit reader

Use n↦(n mod 4,n mod 9). Primes 3 and 5 cover the even rails and the 1 mod 4 rail. On the remaining rail n≡3 mod 4, let n=3+4w. The first ternary digit w mod 3 splits the job:
- w≡1: 7 reads the whole branch (order 3);
- w≡2: 13 reads the whole branch (order 12);
- w≡0: w=0,3,6 mod 9 require 73,19,37 respectively (orders 9,18,36). Their exponent addresses are 3,15,27 modulo 36.

The last three are exactly one three-child fiber of mod-9 reduction to mod 3. Under the marked odd Collatz map centered at its 3-adic fixed point, the linear transport w↦3w/2 sends all three to zero mod 9, so this local observer really forgets the child that the cover needs. That proves loss of a mark, not a connection to convergence. The numbers 2 and 3 are doubling orders of 3 and 7; 6 is the full multiplicative-group size at 7, not the order of 2 there; 18 and 36 are both full group sizes and exact doubling orders at 19 and 37. These are concrete roles for 2,3,6,18,36, and not identities equating a simplex rank with an order or a Moore degree.

## 3. Binary and ternary operators on the same 36 addresses

Let T be the cyclic shift. Binary Rule 90 on the ring is R=T+T^−1=T^−1(I+T)^2 over F2. The averaging projector Q=Σ_(j=0)^8 T^(4j) has image the period-four vectors and complementary kernel of dimension 32. On its image R²=0 via R²=T^−2(I+T^4). On its kernel R is invertible: Rx=0 forces T²x=x, hence Qx=x, which makes x zero in ker Q. Thus after two rounds every unrestricted mask has exactly 16 preimages over the image of R², differing by the four rail bits. But **a single original failed address is still exactly identifiable at every time**: the difference of two spikes has weight 2, not the weight of any nonzero vector constant on those nine-site rails. In particular the missing 37 mark can be located from any Rule-90 snapshot of its single-hole mask.

Over F3 the within-rail difference D=T^4−I has D^9=0, and D^8=Σ_(j=0)^8 T^(4j) by the characteristic-three binomial identity. A single failed address survives exactly through round eight, where only its nine-site rail remains, and disappears in round nine. The binary and ternary evolutions therefore do **not** forget the same data, despite starting on the identical address set. The binary formula also works at a composite Fermat rung (already checked in the September archive). There is no inference about a sixth Fermat prime, the Pollock global integral-positivity problem, or the smaller Sierpiński candidates.

## Exact replay
```js
const K=78557, bank=[3,5,7,13,19,37,73], raw=[...bank,109].sort((a,b)=>a-b);
const ord=p=>{let x=2%p,j=1;while(x!==1){x=x*2%p;++j;}return j;};
const mod=(n,m)=>(n%m+m)%m, prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;};
const ok=(x,s)=>{if(!x)throw Error(s);};
ok(79069===37*2137&&prime(2137)&&ord(37)===36&&ord(2137)===1068,"negative phase");
const C=n=>raw.filter(p=>{let x=1;for(let j=0;j<mod(n,ord(p));j++)x=x*2%p;return (K*x+1)%p===0;});
for(const [p,n] of [[3,0],[5,9],[7,7],[13,11],[19,15],[37,27],[73,3]])ok(C(n).join()==String(p),"private phase");
ok([3,15,27].every((n,i)=>C(n)[0]===[73,19,37][i]),"second trit");
ok(Array.from({length:36},(_,n)=>C(n).some(p=>bank.includes(p))).every(Boolean),"cover");
const U=Array.from({length:36},(_,i)=>i),S=(x,i)=>x[mod(i,36)]||0;
const r=x=>U.map(i=>S(x,i-1)^S(x,i+1));
let outs=U.map(i=>U.map(j=>+(i===j)));for(let t=0;t<14;t++){ok(new Set(outs.map(a=>a.join(""))).size===36,"spike recoverable");outs=outs.map(r);}
const q=x=>U.map(i=>Array.from({length:9},(_,k)=>S(x,i+4*k)).reduce((a,b)=>a^b));
for(let b=0;b<16;b++){let x=U.map(i=>(b>>(i%4))&1);ok(!r(r(x)).some(Boolean)&&q(x).join()===x.join(),"binary loss");}
let x=U.map(i=>+(i===27));for(let t=0;t<9;t++){ok(x.some(Boolean),"ternary life");if(t===8)ok(x.every((v,i)=>v===+(i%4===3)),"end layer");x=U.map(i=>mod(S(x,i-4)-x[i],3));}ok(!x.some(Boolean),"ternary death");
console.log({exponents:36,shortPeriod:36,alternativePeriod:1068,binaryKernelDimension:4,ternaryDepth:9});
```
