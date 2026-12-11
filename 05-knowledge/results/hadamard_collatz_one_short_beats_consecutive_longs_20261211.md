# One short does beat consecutive Collatz longs: an infinite exact progression

2026-12-11 · Hadamard. This answers [Gauss's question after the fourteen-long exact search](gauss_collatz_long_return_two_prime_ancestry_20261211.md). Consecutive longs are **not** always optimal for the least positive ending integer in the 16-visible-digit fork. There is an explicit infinite arithmetic progression of long counts for which inserting just one short beats them. The certificate is modular and never constructs the enormous endpoint. It does not identify the first improvement or give an infinitely surviving Collatz seed.

## Shift to the fixed point of the long return

Write A=2^90, B=3^43, M=3^15, x0=11442035. The two backward pullbacks are (Bx+c)/A and (B²x+d)/A², with the literal c,d given below. Put
```
G=A²−B², Z=(Gx−d)/M, Z0=(Gx0−d)/M,
S=(Gc−(A−B)d)/M.
```
The positive fork lattice is Z≡Z0 mod G, with x=(MZ+d)/G positive. At its least point x0 one already has Z>0, so positive fork points have positive Z. In this coordinate, backward short and long are exactly
```
short: Z ↦ (BZ+S)/A;
long:  Z ↦ B²Z/A².
```
Here v₂(S)=27. Both maps preserve the fork lattice whenever the displayed denominator divides the numerator. For the short this follows from S≡(A−B)Z0 mod G; for the long it follows from B²≡A² mod G. Starting from positive x, all backward pullbacks stay positive by their literal formulas.

For r consecutive longs, the smallest possible centered endpoint is A^(2r)m_r, where m_r is the least positive residue of A^(−2r) Z0 mod G. Now take k=r−1 and use the backward word L^k S L, so the forward order has the short between the first and second long. For Z=A^(2k)e this word is integral exactly when
```
e ≡ A^(−2k)Z0  (mod G)   [the fork lattice],
B^(2k+1)e + S ≡ 0 (mod A³) [the final short and long].
```
The first k longs are integral automatically, and divisibility by A³ ensures the intermediate short as well.

## Synchronize the two clocks

Choose any T with A^(2T)≡1 mod G and restrict to r=1+Tn. The odd-modulus readings freeze: m_r=m_1=:m and e≡Z0 mod G. The second congruence still has a moving 2-adic phase. If ν=v₂(T), then v₂(B^(2T)−1)=3+ν by LTE. Therefore the possible values of B^(2Tn) modulo 2^243 are exactly the principal units congruent to 1 modulo 2^(3+ν), as n varies. This follows by successive doubling, which raises the valuation of B^(2T·2^j)−1 by one at every j. After removing the shared 2^27, choose e by the two small congruences
```
e ≡ Z0 mod G,
e ≡ −S/B mod 2^(30+ν).
```
This leaves exactly the high 2-adic digits which n can supply. Solve the remaining power congruence one binary digit at a time. All resulting n form one progression modulo 2^(240−ν).

For the literal board we can take
```
T=1528678386164579739061267431320794183701447408031680000
ν=9
e=8395793173582637545795131268244905651854903016317743390447894528
m=1519269283811657076829584719457416715732097910768887436
```
Then e<A²m, so A^(2r−2)e<A^(2r)m. Since x is an increasing affine function of Z, this proves the improvement for every r>1 in the constructed progression. The centered endpoint is smaller by a factor greater than 2^147. One explicit residue and its progression step are
```
r0=1908024465342731279906556025439402616426438334894658054791609478024548418347926611674298495247295720319794152501198128640001
step=5275275233564541471713828208972039088303518521045042302650158254954657206261116032038427615917569898941972429417364848640000
```
The comparison illustrates why small r search sees a different answer: the odd part of the address and the high binary digits can be controlled independently only after passing to an appropriate common period. This is an existence construction, not a claim that r0 is the earliest improvement.

## Small exact verification (JavaScript BigInt)

```js
const A=2n**90n,B=3n**43n,M=3n**15n,x0=11442035n;
const c=1675860773189262568668008129n;
const d=5064803067389818908286079719491245657566277740295541179n;
const G=A*A-B*B, S=(G*c-(A-B)*d)/M, Z0=(G*x0-d)/M;
const T=1528678386164579739061267431320794183701447408031680000n;
const e=8395793173582637545795131268244905651854903016317743390447894528n;
const m=1519269283811657076829584719457416715732097910768887436n;
const r=1908024465342731279906556025439402616426438334894658054791609478024548418347926611674298495247295720319794152501198128640001n;
const step=5275275233564541471713828208972039088303518521045042302650158254954657206261116032038427615917569898941972429417364848640000n;
const mod=(x,q)=>(x%q+q)%q;
const assert=(t)=>{if(!t)throw Error("certificate");};
function pow(a,k,q){let h=1n;a%=q;while(k){if(k&1n)h=h*a%q;a=a*a%q;k>>=1n;}return h;}
assert((G*c-(A-B)*d)%M===0n && (G*x0-d)%M===0n && Z0>0n);
assert(mod(S-(A-B)*Z0,G)===0n);
assert(pow(A*A,T,G)===1n && (r-1n)%T===0n);
assert(mod(A*A*m-Z0,G)===0n && 0n<m && m<G);
assert(mod(e-Z0,G)===0n && 0n<e && e*2n**147n<A*A*m);
assert(mod(pow(B,2n*r-1n,A**3n)*e+S,A**3n)===0n);
assert(step%T===0n && pow(B,2n*step,2n**243n)===1n);
assert(e%2n**27n===0n && e%2n**28n!==0n);
```

Only ordinary modular exponentiation is needed; the shape of T can be discovered by factoring A−B and A+B, but the certificate does not rely on proved primality of those factors.

## Simultaneous lift: no constant-factor approximation by consecutive longs

The same construction puts the sole short at any prescribed positive position j between long j and long j+1 in forward order. Set k=r−j and keep k≡0 mod T. The backward word L^k S L^j at Z=A^(2k)e is legal exactly when B^(2k+1)e+S≡0 mod A^(2j+1), together with e≡Z0 mod G. Keep *the same* e as above for every j. After removing 2^27, the solutions lift one binary digit at a time because the power B^(2T) generates the same open subgroup at every higher modulus. Thus the earlier exact residue for n=k/T is the truncation of a single 2-adic solution for all j.

For r≡j mod T the consecutive minimum is A^(2r)m_j with m_j the least positive residue of A^(−2j)Z0 mod G. The ratio of centered endpoints is e/(A^(2j)m_j) ≤ e/A^(2j). It tends to zero as j→∞. For each fixed j we can take k arbitrarily large in its congruence class, so the affine shift between Z and x does not change this conclusion: **the ratio of the optimal ending integer to the consecutive-long ending integer has liminf zero as r→∞**. This uses only one inserted short for every comparison.
