# Exact one-below-ceiling transfer for prime-gap caps 2 modulo 6

The [near-ceiling stability estimate](https://github.com/eliottcassidy2000/math/blob/a72efee4dc788f8cc6e3f72d46031a298025e58d/research/gilbreath_near_ceiling_total_defect_budget_20261213.md) measures leaf defects. The complementary question here is whether a one-below-ceiling cell can exist at all. [Hardy's ceiling theorem](https://github.com/eliottcassidy2000/math/blob/70aaf87309d1486178f7e4e0d5490243536593c2/research/hardy_gilbreath_prime_gap_ceiling_exact_modular_obstruction_20261214.md) applies at the full ceiling. The new transfer turns that exact-height theorem at one cap into a near-ceiling theorem at another, without weakening its depth.

Let physical gaps be at most C, with C>=8 and C=2 mod 6. Use normalized gap g/2-1 at depth zero, then successive absolute differences. For primes above 5 and every depth d>=2, a height C/2-2 cell appears **if and only if** the same cone is a full-ceiling cone for physical cap M=C-2. More explicitly its gaps are M^a,2,M^b, where a+b=d and a&b=0 (gap multiplicities, not powers). This equivalence already holds for words with partial sums avoiding some class modulo 3; full prime admissibility enters below.

**Proof.** The two gaps 2 and C have the same nonzero residue modulo 3, so cannot occur next to each other in any word avoiding a residue. Hence depth one is bounded by K=C/2-2. If the apex at d>=2 is K, all its row-one ancestors are in {0,K}: a 0 or K child must come from equal or opposite endpoint parents once the row is an endpoint row and contains a K. More precisely, propagate from the apex: the two immediate parents are {0,K}. At each step, a K child pins both parents; along adjacent zero children equalities propagate this endpoint constraint to the rest of the ancestor row. A zero at depth one means equal physical gaps. A K means that the two gaps form one of the disjoint pairs {2,C-2} or {4,C}. The dependency interval is connected and has a K, so every gap in it lies in just one of these pairs. The second pair has two opposite nonzero modulo-3 steps and must strictly alternate; row one is then constant and cannot produce K at depth two or later. The first pair proves the transfer; its modulo-3 tape allows at most one gap 2, and an all-M word has zero apex. With one gap 2 the apex is K iff the Pascal coefficient binom(d,a) is odd, i.e. a&b=0. Conversely that gap word gives precisely K for either cap.

At depth one, the extra {4,C} words may occur. At depth zero the equivalence is immediate without imposing a constraint on adjacent gaps.

## Sharp prime-wheel depth scale and the exact residue test

Let q>=5 be the first prime not dividing M. The two M runs have a,b<=q-2; otherwise their offsets already fill all residues mod q. Write h=floor(log2(q-2)), and B=2^(h+1)-1. Since a&b=0, **d<=B**, improving the elementary 2q-4 bound. For every prime q>=5 this dyadic bound is attained for infinitely many cap values C in the *locally admissible pattern model*. Take a=2^h, b=a-1. Impose M=0 mod every prime below q and M=-2/a mod each prime q<=p<=B+2. This is compatible CRT, with a invertible at these primes. After division by M, the second run starts at a+2/M=0 mod p, so the runs use only [0,a]. Above B+2 there are not enough offsets to fill the modulus. Below q the offsets occupy at most two classes (and only one modulo 2). A sufficiently large positive CRT representative gives the desired cap. For any one such fixed cap, Dickson gives infinitely many actual consecutive-prime realizations: use fresh primes above the span to force every nonselected intervening offset composite, as in Hardy's construction. The unconditional upper bound needs no such hypothesis.

For arbitrary fixed M, the wheel screen need not construct the offsets. For each candidate split and each p>=q not dividing M with p<=d+2, let s be the least residue of a+2/M mod p. The split fails at p **exactly when**
```
p-1-b <= s <= a+1.
```
The first interval is [0,a]; the second circular interval must cover the entire complementary arc [a+1,p-1] to fail. Its length b+1<p determines precisely the displayed range of starts. The needed count has no ambiguous wrap: an interval starting later than a+1 would miss it unless it wraps far enough to reach it; wrapping that far from a later start would then miss the preceding point of the complement. For p dividing M the two constant residues never exhaust p>=5. The formula also exhibits which nonzero M residues fail, via a+2/M, rather than only deciding one fixed M.

## Actual-prime consequences at small caps

For C=8,14,20,26 modulo 30, Hardy's smaller-cap classification immediately gives last possible depth 3,2,3,3, respectively, for the height C/2-2. For the smallest representatives 8,14,20,26 these are attained unconditionally by the previously verified consecutive-prime blocks at caps 6,12,18,24:
- 8: 47,53,59,61,67.
- 14: 197,199,211,223.
- 20: 74453,74471,74489,74507,74509.
- 26: 1659299,1659323,1659347,1659349,1659373.

In particular for physical cap 8, from depth four onward the normalized values are at most one: depth one already excludes height three, and the transfer excludes height two. This is an interior bounded-gap statement, not a transfer to the prime-3 apex. Cap 10 is a different residue class and is not covered.

The interval test was replayed against explicit residue unions for 354,624 cases:
```js
const mod=(x,p)=>(x%p+p)%p;
let checks=0;
for(let p=3;p<50;p++)
 if(!Array.from({length:p-2},(_,i)=>i+2).some(d=>p%d===0))
  for(let a=0;a<=p-2;a++)for(let b=0;b<=p-2;b++)for(let u=1;u<p;u++){
   const s=mod(a+u,p);
   const seen=new Set([...Array.from({length:a+1},(_,i)=>i),
     ...Array.from({length:b+1},(_,i)=>mod(s+i,p))]);
   if((seen.size===p)!==(p-1-b<=s&&s<=a+1))throw Error([p,a,b,u]);
   checks++;
  }
if(checks!==354624)throw Error(checks);
```
