# Riesel covers as marked automorphism orbits: two obstinate progressions

Cross-links: the archive's [signed Sierpiński guards](https://github.com/eliottcassidy2000/math/blob/47536da079d1978cd183e7738b5ac11975446466/research/sierpinski-five-survivors-signed-guard-cover-lower-bounds.md) and [CRT neighbor ledger](https://github.com/eliottcassidy2000/math/blob/e79a49b0c17c78027961d95fd1663aa20b5d4aa5/research/sierpinski-signed-prime-crt-neighbor-ledger.md), the linked [divergent automorphism tower manuscript, Theorem 1 and §1.1](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf), and the linked [elliptic RH manuscript, §§1.1–1.2](https://github.com/openai/math/blob/main/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026/paper.pdf).

## Signed-cover transfer and the proper-divisor guard

Suppose distinct odd primes Q cover every exponent n by divisibility q | k*2^n−s for some q in Q, with s=+1 on the Riesel rail and s=−1 on the Sierpiński rail. Let M be their product and X=s/k mod M (all selected primes are coprime to k). Then q divides N−2^n at the same exponent for every N≡X mod M. An obstinate N is a positive odd N that is not a prime plus a nonnegative integer power of 2.

Divisibility alone permits N−2^n=q, which must be excluded. It is enough to check q+2^n not congruent to X mod M for all q in Q, with n modulo the lcm L of the exact orders. When that finite test succeeds, **every odd N≡X mod M** is obstinate. If it does not, one can refine using only a power of 2: choose b so that 2^(b−1)>|Q|, and select an odd residue modulo 2^b unequal to each q residue. This eliminates equality for n>=b. Taking N>max(Q)+2^(b−1) handles the finitely many smaller exponents. The signed cover thus always gives an infinite arithmetic progression, and sometimes needs only the original odd modulus and the parity restriction.

Both archived rails give examples with **no equality exception and no refinement beyond parity**:
```
signed rail      k        Q                         L       M            X mod M
Riesel         509203     3 5 7 13 17 19 37 241      72      3931460715   3438425092
Sierpinski      78557     3 5 7 13 19 37 73          36        70050435     12000697
```
Their positive odd progressions start at 7,369,885,807 (step 7,862,921,430) and 12,000,697 (step 140,100,870). This is a transfer of finite certificates, not a proof that either k is minimal. Related primary source: [Filaseta et al., On Powers Associated with Sierpiński Numbers, Riesel Numbers and Polignac’s Conjecture](https://people.math.sc.edu/filaseta/papers/SierpinskiEtCoPap5.pdf).

## What actually embeds in the divergent tower

Let A=Z/MZ additively and let C_L act on A by the automorphism D:x↦2x, which has order exactly L. Then H=A⋊C_L is centerless: a central element (a,j) must have j=0 because the action on A is faithful, and commuting with D forces 2a=a, hence a=0. The labelled exponent register is the conjugacy orbit of the marked element 1∈A under D, with its projection to each q retained. The equality of a projection to the marked residue X mod q is exactly the original cover test.

Theorem 1 of the linked tower manuscript states that every finite group embeds into all sufficiently high finite stages of its example. Once H is embedded in any such stage, the tower's conjugation map is injective on H: its kernel intersects H inside Z(H)=1. The same argument applies at every later stage, so the **whole marked covering computation** embeds persistently. This is a concrete application of the theorem as stated, not a proof of the manuscript. In particular, replacing the labelled orbit by the abstract automorphism group of A would discard the acting element D and the named targets. There is no claim that the tower's growth generates the covers.

## The sign obstruction and the elliptic comparison

If one holds k and the prime bank fixed and asks whether changing s can be achieved by a single translation n↦n+t on the covering clocks, the condition is 2^t=−1 mod every q. A local shift exists iff d_q=ord_q(2) is even, in which case it is d_q/2 mod d_q. A common shift exists **iff all d_q are even with the same 2-adic valuation**. Necessity follows from the valuations of t forced by these congruences. Sufficiency follows by taking t=L/2, since every L/d_q is odd. For example, on q=3 and q=5 the shifts would have to be odd and 2 mod 4, respectively. Thus local sign reversals can each exist without a common exponent shift.

The elliptic paper's §1.1 gives a comparison where sign information is genuinely forgotten. At a good unramified prime a quadratic twist multiplies each Frobenius eigenvalue by chi(p)∈{+1,−1}. The symmetric-m power at the rth Frobenius iterate consequently multiplies every eigenvalue by chi(p)^(m*r). Even m or even r cannot detect that sign. This is an exact check of what the local data retain, not an implication from a covering system to the Riemann hypothesis. The linked manuscript's global step compares a height lower bound and a local intersection upper bound for one common arithmetic degree; CRT phase compatibility supplies no analogue of that height inequality.

```js
const tables=[[509203,1,[3,5,7,13,17,19,37,241]],[78557,-1,[3,5,7,13,19,37,73]]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const expect=[[72,3931460715n,3438425092n],[36,70050435n,12000697n]];
for(let i=0;i<tables.length;i++){
 const [k,sign,qs]=tables[i];let M=1n,X=0n,L=1;const rows=[];
 for(const q of qs){
  for(let p=2;p*p<=q;p++)if(q%p===0)throw Error(q);
  let a=1,r=-1,d=0;
  do{if(k*a%q===(sign+q)%q)r=d;a=a*2%q;d++;}while(a!==1);
  if(r<0)throw Error(q);rows.push([q,d,r]);L=L*d/gcd(L,d);
  while((BigInt(k)*X-BigInt(sign))%BigInt(q)!==0n)X+=M;M*=BigInt(q);
 }
 let t=1n;
 for(let n=0;n<L;n++){
  if(!rows.some(([q,d,r])=>n%d===r))throw Error(["uncovered",n]);
  if(qs.some(q=>(t+BigInt(q))%M===X))throw Error(["could equal its divisor",n]);
  t=t*2n%M;
 }
 const [e,m,x]=expect[i];if(e!==L||m!==M||x!==X)throw Error("CRT");
 console.log(rows,L,String(M),String(X),String(X%2n===1n?X:X+M),String(2n*M));
}
```
