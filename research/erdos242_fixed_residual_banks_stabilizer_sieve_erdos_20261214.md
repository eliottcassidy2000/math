# Fixed near-quarter rows for Erdős–Straus: a stabilizer sieve

**PROVED for fixed rows of [Erdős #242](https://www.erdosproblems.com/242).** Fix any r distinct integers a₁,…,aᵣ>1, all 3 mod 4. Among primes p≤X with p=1 mod 4, at most
```text
O_(a₁,…,aᵣ)( X / (log X)^(1+r/2) )
```
miss all r choices x_i=(p+a_i)/4 for the first denominator. This does not count all possible decompositions and is not a better bound for the unrestricted exceptional set. It improves the statement of coverage *at a prescribed finite set of distances from p/4*: each new fixed row gives another half power of log X, even though its residual modulus is not allowed to grow with X. There is no assertion that some fixed bank solves every prime.

## Row failure means few factors outside a named subgroup

Use the [exact Cayley row test](https://github.com/eliottcassidy2000/math/commit/6284b3363e86c28df8ebc5855b882a4ea58146a1). For one row write G=(Z/aZ)^× and x=∏q^e. The divisor quotient set S=D/D is the product of the factor intervals {q^j:−e≤j≤e}. A missed row means S excludes −1, −p, −p^−1. Let H=Stab_G(S). Its cosets partition S, and H⊆S, so H excludes those targets too. Use B for the set of distinct target cosets in G/H, b=|B|.

The following specialize the [quotient-growth certificate](https://github.com/eliottcassidy2000/each-problem/blob/main/erdos-242/divisor-prisms-and-quotient-expansion.md) and the [stabilizer argument of Dahan](https://arxiv.org/html/2611.08717v1). Here is a direct argument in this particular box. The projected S has trivial stabilizer. Insert one interval at a time. If qH≠H, the set after its interval cannot be invariant under qH because all remaining factors would preserve that invariance. Accordingly at least one qH-cycle has both an occupied and an empty site after expansion. Inside that cycle, a nonempty gap survives; the gap it came from lost e slots on both sides. Thus that step creates at least 2e new sites. In particular a projected order-two factor is impossible, as even the first expansion would fill every occupied order-two cycle. Therefore
```text
1 + 2 Σ_(q outside H) v_q(x) <= |S/H| <= [G:H] - b.
```
This is a pointwise statement, with no equidistribution premise on the factors of an individual x. For a subgroup of index two there are **no** outside factors. If there is no index-two subgroup excluding both targets, the missing-row branch has stronger arithmetic restrictions.

## The sieve over actual prime inputs

Take one fixed tuple (H_i) of possible subgroups; there are only finitely many. Write δ_i=1−|H_i|/φ(a_i), κ=1+Σδ_i, and K=Σ floor(([G_i:H_i]−1−b_i)/2). For a bound independent of p use just b_i≥1; for a prescribed unit progression mod all a_i the b_i are fixed. Nonempty branches have K≥0. Except for finitely many primes dividing 4 times a modulus or a difference a_i−a_j, or q≤2r+3, small primes q outside H_i in (Z/a_iZ)^× would impose bad congruences p≡−a_i mod q. These are distinct from 0 and from each other. A missed row can use at most its prescribed number of such primes. Set z=X^η with η>0 sufficiently small depending on the fixed bank. Discard p≤z at negligible cost.

Mark all exceptional q≤z that actually occur, including their row label. There are at most K in all. Their squarefree product d determines one class mod d by CRT, and with p=1 mod 4 a single class mod 4d. For each q≤z not dividing d and not in the fixed omitted set, forbid
```text
ν(q) = 1 + number of rows i with q mod a_i outside H_i
```
residues, the first being 0 because p is prime. On the CRT progression the variable runs over an interval of length X/(4d)+O(1), and all these forbidden sets still have the same sizes. The standard [Selberg upper-bound sieve, Theorem 1.1](https://web.math.princeton.edu/~gyujino/Selbergsieve.pdf#page=1) applies to these residue constraints: for squarefree m the main density is ∏_(q|m)ν(q)/q, and the counting error is at most ∏_(q|m)ν(q). In its formula |λ_m|≤∏_(q|m)q/(q−ν(q))≤m, so the remainder is O(z^6) by summing over the two indices ≤z. The main denominator is
```text
V(z) = Σ_(m<=z, squarefree and supported on allowed sieve primes) ∏_(q|m) ν(q)/(q−ν(q)).
```
To lower-bound V, use only q≤z^c for a small fixed c. Under the corresponding product weight the independent inclusion probability of q is ν(q)/q. The mean log m is at most (r+1)Σ_(q≤z^c)(log q)/q=O_r(c log z), so at least half the weight is on m≤z by Markov. Fixed-modulus Mertens in progressions gives the total product ≫(log z)^κ: its log is Σ ν(q)/q+O_r(1)=κ log log z+O(1), and omitting at most K additional primes changes the product by a bounded factor. This yields O(X/(d(log X)^κ)+z^6) per marked tuple. A fixed input congruence can be included in the starting CRT modulus by omitting its prime divisors as well.

Sum over the marks: the total weight Σ 1/d is O((1+log log X)^K), since each q has at most r labels and at most K marks are used. The unweighted number is O_r(z^K), so choose η(K+6)<1/2 to make the remainder negligible. Thus the branch upper bound is
```text
O( X (1+log log X)^K / (log X)^κ ).
```
If all indices are 2, K=0 and κ=1+r/2. Otherwise some index is ≥3, increasing κ by at least 1/6, which absorbs the fixed log–log factor. Sum over the finite subgroup choices. No Bombieri–Vinogradov estimate over growing residual moduli is used.

### A joint-target improvement on a fixed progression

For p=1 mod 4, p=5 mod 7 and p=2 mod 11, take a₁=7,a₂=11. In the cyclic group of order 6, −p has order 3, and −1 has order 2. The simultaneous exclusions force H₁ to be trivial. The order-10 group similarly has −p of order 5, so H₂ is trivial. The exponent is then 1+5/6+9/10=41/15 rather than 2. Here b=3 on both rows, so K≤1+3=4. In the a=7 row x≡3 mod 7; any failed row on that class has exactly one outside prime factor, congruent to 3 and of exponent one, with all the others 1 mod 7. This finer condition follows because x itself must be the lone outside factor modulo 7.

## Replay and scope

The replay checks 10062 actual fixed-residual rows, including 3664 failed rows and 917 index-two branches. It checks the factor-budget inequality and the mod-7 sharpening; no finite counts are used in the analytic proof.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const isprime=p=>{if(p<2||p%2===0)return p===2;for(let q=3;q*q<=p;q+=2)if(p%q===0)return false;return true;};
function fac(n){let P=[];for(let q=2;q*q<=n;q++)if(n%q===0){let e=0;while(n%q===0){n/=q;e++;}P.push([q,e]);}if(n>1)P.push([n,1]);return P;}
function test(p,a){
 const x=(p+a)/4, U=Array.from({length:a-1},(_,i)=>i+1).filter(t=>gcd(t,a)===1), mod=n=>(n%a+a)%a;
 const inv=q=>U.find(r=>q*r%a===1), P=fac(x);let S=new Set([1]);
 for(const [q,e] of P){const V=new Set([1]);let up=1,dn=1;for(let i=0;i<e;i++){up=up*q%a;dn=dn*inv(q)%a;V.add(up);V.add(dn);}
 S=new Set([...S].flatMap(s=>[...V].map(t=>s*t%a)));}
 const T=[mod(-1),mod(-p),mod(-inv(p))];if(T.some(t=>S.has(t)))return null;
 const H=new Set(U.filter(h=>[...S].every(s=>S.has(s*h%a))));
 const C=new Set(T.map(t=>Math.min(...[...H].map(h=>t*h%a))));
 const O=P.reduce((s,[q,e])=>s+(H.has(mod(q))?0:e),0);
 if(P.some(([q])=>!H.has(mod(q))&&H.has(mod(q*q))))throw [p,a,P,H];
 if(1+2*O>S.size/H.size||S.size/H.size>U.length/H.size-C.size)throw [p,a,S,H,O,C];
 return H.size;
}
let rows=0,bad=0,index2=0,sharp=[];for(let p=61;p<=20000;p+=4)if(isprime(p))for(const a of [3,7,11,15,19,23,27,31,35]){
  const h=test(p,a);rows++;if(h!==null){bad++;if(2*h===Array.from({length:a-1},(_,i)=>i+1).filter(t=>gcd(t,a)===1).length)index2++;if(a===7&&p%7===5){const P=fac((p+a)/4), W=P.filter(([q])=>q%7!==1);if(h!==1||W.length!==1||W[0][0]%7!==3||W[0][1]!==1)throw [p,P];if(sharp.length<3)sharp.push([p,(p+a)/4,h]);}}
}
console.log({rows,bad,index2,sharp});
```
