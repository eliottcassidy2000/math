# The primitive squarefree layers are binary-necklace polynomials

For [Erdős #1209 with shift two](./lagrange_erdos1209_integer_shift_two_prime_clock_wieferich_20261212.md), [Weil's coprime layer observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797043280176359) factors D_k=(2^(2^k−1)+1)/3 by exact first clocks for odd k. Here we identify the polynomials of those layers and show that every admissible mixed order profile contains a prime.

## Cyclotomic factors and necklaces

For odd k>1 set
```
S_k = {d | 2^k−1 : ord_d(2)=k},
P_k(X) = ∏_{d∈S_k} Φ_(2d)(X).
```
The primitive layer L_k is exactly P_k(2); these factors are pairwise coprime even within one layer. To prove this, put M=2^k−1 and use X^M+1=∏_{d|M}Φ_(2d)(X). At any prime p dividing 2^M+1, necessarily ord_p(2)=2d with d|M, and p does not divide M (k is odd). At each e|M its valuation in 2^e+1 is v_p(2^d+1) if d|e and zero otherwise, by the odd-exponent lifting identity. Möbius inversion therefore puts its entire valuation in just Φ_(2d)(2), with nothing at the other factors. The d=1 factor is the discarded 3. Exact time k is ord_d(2), proving the claim.

The degree is a binary-word count:
```
deg P_k = Σ_{d∈S_k} φ(d) = Σ_{j|k} μ(k/j) 2^j.
```
Multiplication by 2 on ℤ/(2^k−1) is rotation of the k-bit word of a residue. Use the representative other than the all-ones word when the all-zero residue has two words. At exact period k>1 this omission has no effect. There are φ(d) residues of additive order d, and their period under rotation is ord_d(2). Each primitive necklace contributes k such words. Thus deg P_k/k counts primitive binary necklaces of length k. This is the cyclic rotation automaton, not a claim about Rule 30 orbits.

## Every order profile has a prime

Fix d∈S_k. By [Zsigmondy's primitive-divisor theorem](https://zenodo.org/records/2131326) at exponent 2d, there is a prime with ord_p(2)=2d: the only relevant exception would be 2d=6, but d=3 has even return period and cannot belong to S_k. Thus L_k contains at least
```
|S_k| = Σ_{j|k} μ(k/j) τ(2^j−1)
```
distinct primes. The right side counts divisors by their exact return period. For a simpler lower bound, for each nontrivial divisor j|k choose a prime r_j with ord_(r_j)(2)=j, again by Zsigmondy (j odd). These primes are distinct. For any subset J of the nontrivial divisors whose least common multiple is k, the product of the r_j for j∈J belongs to S_k. Taking all subsets containing k gives at least 2^(τ(k)−2) distinct profiles and hence primes in L_k. This does not test their exponents.

For k=15, there are five profiles, since 2^15−1=7·31·151 and their individual orders are 3,5,15. A genuinely mixed profile is d=7·31 with no individual prime of period 15. The prime 16,233,337 has order 2d=434 and therefore first strikes the layer at 15. Exact replay checks that order without factoring the layer at 15. This separates the combined clock from any individual root-of-unity clock.

## Replay

The code checks the integer factorization and necklace degree at all odd orders through 15, as well as the mixed-order prime. It supplies no bound on which of the primitive divisors can be Wieferich, so the fixed-shift squarefreeness question is still open.

```js
const check=x=>{if(!x)throw Error("failed");};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const divs=n=>{let d=[];for(let j=1;j*j<=n;j++)if(n%j===0){d.push(j);if(j*j!==n)d.push(n/j);}return d.sort((a,b)=>a-b);};
const order=n=>{if(n===1)return 1;let x=2%n,i=1;while(x!==1){x=2*x%n;i++;}return i;};
const phi=n=>{let z=0;for(let i=1;i<=n;i++)if(gcd(i,n)===1)z++;return z;};
const D=new Map(), L=new Map(), report=[];
for(let k=1;k<=15;k+=2){
 const m=(1<<k)-1, Φ=new Map();let a=1n, degree=0, dcount=0;
 for(const d of divs(m)){
  let q=(1n<<BigInt(d))+1n;for(const c of divs(d))if(c<d){check(q%Φ.get(c)===0n);q/=Φ.get(c);}
  Φ.set(d,q);
  if(k>1&&order(d)===k){a*=q;degree+=phi(d);dcount++;}}
 let Dk=((1n<<BigInt(m))+1n)/3n;
 let Lk=Dk;for(const j of divs(k))if(j<k){check(Lk%L.get(j)===0n);Lk/=L.get(j);}
 let primitive=(1<<k);for(const j of divs(k))if(j<k)primitive-=D.get(j).words;
 if(k>1){check(a===Lk);check(degree===primitive);}
 D.set(k,{words:primitive});L.set(k,Lk);
 if(k>1)report.push([k,dcount,degree]);
}
const mod=(a,n,m)=>{let z=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)z=z*a%m;return z;};
const p=16233337;for(let i=2;i*i<=p;i++)check(p%i!==0);
check(mod(2n,217n,BigInt(p))===BigInt(p-1));
for(const q of [2n,7n,31n])check(mod(2n,434n/q,BigInt(p))!==1n);
console.log(report);
```
