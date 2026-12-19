# Fermat orientation: no odd offset with four bits, and a wide gap at five bits

Let F_n=M²+1, M=2^s, s=2^(n−1). For a positive sum-of-two-squares representation, let A be its **odd** coordinate (not necessarily its larger coordinate), and write h=M−A. Exclude the trivial pair (M,1). For every n≥4, the odd binary address h has at least five ones. For n≥7, if it has exactly five then

    h = 1+7·2^t+2^(t+k),   t≥5 odd,   k a positive multiple of 20,160.

For n≥9, the finite phase bank below strengthens the spacing to a positive multiple of 80,640. These are necessary restrictions on a second orientation, not a proof that another orientation exists. The [Fermat divisor catalog](https://t5k.org/top20/page.php?sort=FermatDivisor) still lists only the first five Fermat primes and has F_33 as the first undecided index.

## Collapse the low bits before running a phase bank

The even coordinate B satisfies B²=1+2Mh−h², with odd 1≤h<M. At every odd divisor p of h−1 we must have (2/p)=1, and at every odd divisor p of h+1 we must have (−2/p)=1 (reduce the equation and use that M is a square). In particular the odd parts of h−1 and h+1 must be 1 or 7, and 1 or 3, modulo 8, respectively. This uses the previous [neighbor screen and marked dyadic rails](fermat-offset-full-square-larger-sieve-and-dyadic-sign-rails.md), but now applies them to the Hamming weight of the entire offset.

Put e=max(v_2(h−1),v_2(h+1)). The endpoints h=1 (odd 2-valuation of 2M) and h=M−1 (trivial) are handled separately. For e<s we have v_2(B²)=e+1, since v_2(h²−1)=e+1≤s. Thus e is odd. The only possibilities with e=s−1 are h=M/2±1. At M/2−1, the normalized odd square would be 3·2^(s−2)−1≡7 mod 8. At M/2+1 it would be 1+3·2^(s−2). Its root y would have y+1<2^(s−3) for s≥8, but one of y−1,y+1 must have valuation s−3, impossible.

We may now take e≤s−3. For h=1+c2^e with c odd, the normalized square B²/2^(e+1) is congruent to −c−2^(e−1)c² mod 8; for h=−1+c2^e it is congruent to c−2^(e−1)c². At e=3 these require c≡3 and c≡5 respectively, both impossible by the neighbor odd-part restrictions. At e≥5 they require c≡7 and c≡1 respectively.

The negative branch already has e trailing ones. Its only possibility with at most five ones is e=5,c=1, h=31, impossible modulo three: M≡1 and h≡1 make B²≡2. In the positive branch, c has its low three bits set. To get at most four ones in h, only c=7 is possible. Modulo 17, M≡1 for s divisible by 8, and with e odd we obtain B²≡2−49·4^e≡10 or 11, neither square. Thus at least five bits are needed. At exactly five, c=7+2^k for k≥3. If k is odd, then h≡1 mod 3, again impossible. This gives the asserted five-bit shape even before the phase bank.

## Exact finite phase bank

Let Q=20,160 and use every odd prime p≤70,000 such that 2^Q=1 mod p. Write (s,t,k) modulo Q, where s ranges over the repeated-doubling orbit of 64 mod Q. All n≥7 are covered. For the early sieve use p=3,5,17,257,65537 with M≡1; the pairs (t,k) modulo 32 left are exactly
```
(5,8), (13,0), (13,8), (13,24), (21,8), (29,0), (29,8), (29,24).
```
Apply the full B² square test to lifts of those pairs. The 14 survivors all have k=0 mod Q. In every phase t=s−3 mod Q survives; there are just two additional t residues, (s,t)=(512,10589),(10112,29). The universal residue signature is not a random gap: k=0 and t=s−3 gives h=M+1 in the whole modular bank, a shifted image of the trivial orientation. Ties on this bank cannot be interpreted as actual small coordinates.

To extend, lift the survivors to Q'=4Q, and add the [two known prime factors each of F_6 and F_7](https://www.fermatsearch.org/factors/faclist.php). For n≥9, M≡1 at these primes. The only survivors for each phase have k=0 and t=s−3 mod Q/2 multiplied by four (equivalently t=s−3 mod 40,320). In particular k≥80,640 for the required positive k.

```js
const mod=(a,p)=>(a%p+p)%p;
function pow(a,n,p){let r=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)r=r*a%p;return r;}
const S=(s,t,k,p)=>{
 const m=pow(2n,BigInt(s),p), h=(1n+pow(2n,BigInt(t),p)*(7n+pow(2n,BigInt(k),p)))%p;
 return pow(mod(1n+2n*m*h-h*h,p),(p-1n)/2n,p)<=1n;
};
const base=[];
for(let t=1;t<32;t+=2)for(let k=0;k<32;k+=2)
 if([3n,5n,17n,257n,65537n].every(p=>S(32,t,k,p)))base.push([t,k]);
const Q=20160, cap=70000, composite=new Uint8Array(cap+1), bank=[];
for(let p=2;p<=cap;p++)if(!composite[p]){
 for(let i=p*p;i<=cap;i+=p)composite[i]=1;
 if(p===2||pow(2n,BigInt(Q),BigInt(p))!==1n||[3,5,17,257,65537].includes(p))continue;
 const E=new Int32Array(Q), square=new Uint8Array(p);
 E[0]=1;for(let i=1;i<Q;i++)E[i]=2*E[i-1]%p;
 for(let i=0;i<p;i++)square[i*i%p]=1;
 bank.push([p,E,square]);
}
const phase=(s,Q)=>{const out=[];for(s%=Q;!out.includes(s);s=2*s%Q)out.push(s);return out;};
const survivors=[];
for(const s of phase(64,Q))for(const [u,v] of base)
for(let t=u;t<Q;t+=32)for(let k=v;k<Q;k+=32){
 if(bank.every(([p,E,square])=>{const h=(1+E[t]*(7+E[k]))%p;return square[mod(1+2*E[s]*h-h*h,p)];}))
   survivors.push([s,t,k]);
}
if(survivors.length!==14||survivors.some(([, ,k])=>k!==0))throw Error("base bank");
const more=[274177n,67280421310721n,59649589127497217n,5704689200685129054721n], lift=[];
for(const s of phase(256,4*Q))for(const [ss,u,v] of survivors)if(s%Q===ss)
for(let t=u;t<4*Q;t+=Q)for(let k=v;k<4*Q;k+=Q)
 if(more.every(p=>S(s,t,k,p)))lift.push([s,t,k]);
if(lift.length!==24||lift.some(([s,t,k])=>k!==0||mod(t-s+3,2*Q)!==0))throw Error("lift bank");
```

## Scope and the exact geometry

Gaussian unique factorization makes existence of a second orientation equivalent to compositeness for M²+1: M+i and M−i have no common Gaussian prime, since their gcd would divide 2i but their norms are odd. If the rational norm is composite, split M+i into two nonunit Gaussian factors and flip conjugation on one of them. The resulting orientation cannot be a unit multiple of the old one or of its conjugate, by the same disjointness. The converse follows because a rational prime has only one unordered positive two-square representation. The new bit restrictions do not furnish the nonunit factor or force a second orientation. They complement rather than extend the earlier [absolute small-offset collar](fermat-offset-uniform-collar-through-two-to-24.md). The archive’s [dyadic-mark no-go](fermat-dyadic-offset-no-go-and-quartet-gluing-incidence.md) excludes one-hot offsets of either parity, while the [guarded Ferrers address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md) illustrates why spacing must be retained separately from bit count.
