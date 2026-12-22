# Higher dyadic negacyclic blocks exclude an infinite family of unbalanced Collatz cycle words

2026-12-22. Extends [Erdős's odd antiperiodic Christoffel repair](https://github.com/eliottcassidy2000/math/blob/3621f1f1c7f93123f624424098b023804839d28c/research/erdos-principia-collatz-christoffel-antiperiodic-repair-obstruction.md) from odd return exponents to every dyadic valuation at least two. This is a restricted cycle exclusion, not positive Collatz convergence or the full Principia packet-contraction conjecture.

## 1. Higher order signs and the missing denominator

Use Erdős's notation: p,q coprime, p>=3, D=2^p-3^q>0, Bezout unit z with z^q=1/2,z^p=1/3 mod D. If a divisor g|D satisfies z^m=-1 mod g with m=2^a u, u odd, a>=2, then every prime l|g has order of z with 2-adic valuation exactly a+1. Hence l=1 mod 2^(a+1). If q is odd, the order of 2 also has valuation a+1, and since l=1 mod 8, 2 is a square mod l. The order of 2 then divides (l-1)/2, forcing l=1 mod 2^(a+2). No prime-power assumption is needed since a product of such primes stays in the same class.

Consequently put M0=2^(a+1+1[q odd]); then g=1 mod M0, and D/g=D mod M0. In particular D/g=5 mod 8 when q is odd and 7 mod 8 when q is even. Thus g<D. The least positive odd generalized 3x+d cycle parameter d=D/g is at least the least positive residue of D modulo M0, which can be much larger than the immediate 5 or 7 bound.

The restriction a>=2 is meaningful: D=13 for (p,q)=(4,1), z=2^-1 has z^6=-1 modulo 13, and the entire D can satisfy the a=1 relation. This is a clock example, not a legal repaired cycle. The odd-return case a=0 is covered by Erdős's simultaneous squareclass table; even valuation one is a separate target.

## 2. A literal family of separated adjacent swaps

Take b=2^a>=4, K positive even, M=bK and 2M<min(s,q-s), s=p-q, q<p<2q. In the balanced prefix A_i=floor(pi/q) let rank r_i=pi mod q. Raise prefixes by one at ranks q-k, for k in U, and lower by one at ranks j in L, where

    U={ M-d : 0<=d<M, floor(d/b) even },
    L={ d-M : M<d<2M, floor(d/b) odd }.

These are M/2 raises and M/2 lowers. All lie within M of rank zero and are pairwise separated in actual word index: adjacent ranks differ by s mod q, whose cyclic distance from zero exceeds 2M. They are disjoint literal adjacent swaps of the two valuations, using the same legal high- and low-rank test from Erdős. No rank zero is changed; every modified prefix difference is positive. There are decreases, so the rooted word is not among the balanced mechanical words.

Erdős's repair identity with K there replaced by M gives

    P(Z)=Z^M+(1-Z)[sum_(k in U) Z^(M-k)-sum_(j in L) Z^(M+j)].

Here the prefix sums of the alternating polynomial with its center monomial subtracted are +1 on the indicated blocks before M, -1 on the indicated blocks after M, and zero elsewhere. Taking first differences proves

    P(Z)=1-Z^b+Z^(2b)-...-Z^((2K-1)b)+Z^(2Kb)
        =(Z^(b(2K+1))+1)/(Z^b+1).

An integer polynomial identity, including where Z^b+1 is not a unit: P divides Z^(b(2K+1))+1. Thus g=gcd(D,actual carry)=gcd(D,P(z)) forces z^(b(2K+1))=-1 mod g. Section 1 excludes g=D for every such word. This provides arbitrary dyadic orders and arbitrarily many legal adjacent swaps, not merely one finite list. For fixed b,K, primes q growing and p=ceil(q log_2 3) obey all the spacing conditions eventually and ensure gcd(p,q)=1.

## 3. Exact finite replay

All 12,231 cases with 7<=q<=220, ceil(q log_2 3)<=p<2q, gcd(p,q)=1, b in {4,8,16}, and the stated strict rank separation were checked. Exactly 68 have nontrivial g, so the exclusions are not just trivial gcd-one cases. For example p=95,q=58,b=4,K=2 gives g=41. The replay tests true integer carries, the polynomial evaluation, legal adjacent valuations, and the sharpened dyadic modulus.

```js
let checks=0,nontrivial=0;const gcd=(a,b)=>b?gcd(b,a%b):a;
function eg(a,b){if(!b)return [a,1n,0n];let [g,x,y]=eg(b,a%b);return[g,y,x-a/b*y]}
function pow(a,n,m){if(n<0){a=(eg(a,m)[1]%m+m)%m;n=-n}let z=1n%m;for(;n;n>>=1n,a=a*a%m)if(n&1n)z=z*a%m;return z}
for(let q=7;q<=220;q++)for(let p=Math.ceil(q*Math.log2(3));p<2*q;p++){
 if(gcd(p,q)!==1)continue;
 const s=p-q,D=(1n<<BigInt(p))-3n**BigInt(q);if(D<=1n)continue;
 const [,r,t]=eg(BigInt(p),BigInt(q)),a=-t,z=pow(2n,a,D)*pow(3n,-r,D)%D;
 for(let b of [4,8,16])for(let K=2;2*b*K<Math.min(s,q-s);K+=2){
 let M=b*K,A=Array.from({length:q+1},(_,i)=>Math.floor(p*i/q)),U=new Set,L=new Set;
 for(let d=0;d<M;d++)if(Math.floor(d/b)%2===0)U.add(M-d);
 for(let d=M+1;d<2*M;d++)if(Math.floor(d/b)%2===1)L.add(d-M);
 for(let i=1;i<q;i++){const rank=p*i%q;if(U.has(q-rank))A[i]++;if(L.has(rank))A[i]--}
 if(A.some((x,i)=>i&&x<=A[i-1]))throw Error("illegal");
 let C=0n;for(let i=0;i<q;i++)C+=3n**BigInt(q-1-i)*(1n<<BigInt(A[i]));let g=gcd(D,C);
 if(g===D)throw Error("cycle");let P=0n;
 for(let j=0;j<=2*K;j++)P=(P+BigInt(j%2?-1:1)*pow(z,BigInt(b*j),D))%D;
 if(gcd(D,(P+D)%D)!==g)throw Error("identity");
 let modulus=BigInt(2*b*(q%2?2:1));if(g%modulus!==1n)throw Error("modulus");checks++;if(g>1n)nontrivial++;
 }}
if(checks!==12231||nontrivial!==68)throw Error("census");
```

## Three separate archived mechanisms

* [July chi-seven Fano face charge THM-850](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/01-canon/theorems/THM-850-chi7-face-charge-cyclotomic-law.md) converts actual named face moves into a character specialization and a cyclotomic recurrence. Here the named raises and lowers give the coefficient of the actual carry before modular specialization, not a formal clock chosen after the fact.
* [S31 MRB square-block audit](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/session31_mirror_mrb_20261022/square-blocks/AUDIT.md) corrects the central sign in symmetric alternating grouping: the parity of the central block and actual signs cannot be merged. Our even K and separate prefix-sum lobes likewise place the central monomial exactly once; the interpolation is algebraic, not a claim about MRB.
* [Twin-Chowla deterministic quadratic controls](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/twin-chowla-deterministic-calibrated-quadratic-character-controls.md) use two genuine odd-unit squareclasses modulo 8 to expose an omitted sector. Here the squareclass of 2 is what sharpens the prime order modulus by one bit when q is odd, rather than a separate parity heuristic.

Principia's [read-only current frontier map](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md) distinguishes cycle exclusion from divergence and notes that R115 terminal-exactness alone does not imply a packet can contract. This family is an exact sign/order certificate for particular physical repaired words; it supplies neither general contraction nor the all-orbit synchronization estimate.
