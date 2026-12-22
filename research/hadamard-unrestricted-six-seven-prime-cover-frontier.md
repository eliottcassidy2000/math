# Universal six- and seven-prime covering frontier for the doubling rails

22 December 2026. Standalone covering-system problem, distinct from any claimed proof of global Sierpiński/Riesel minimality. The classic covers are verified in [Cowles–Gamboa, Verifying Sierpiński and Riesel Numbers in ACL2](https://www.cs.uwyo.edu/~ruben/static/pdf/sierpinski.pdf). Here the prime bank and exponent period are not fixed in advance.

**Theorem (exact finite certificate).** In a complete congruence cover of the integers using distinct odd prime guards p, the guard p contributes one residue class modulo ord_p(2). No cover uses at most five guards. All six-guard covers use the same prime set {3,5,7,13,17,241}; there are exactly 48 named phase assignments. There are 2,080 irredundant seven-guard assignments across all possible primes, in 15 order patterns. The smallest positive odd coefficient admitting any complete cover with at most seven primes is **78557** on the plus rail k*2^n+1 and **509203** on the minus rail k*2^n-1. Six guards on the plus rail first occur at 271129. These bounds do not assume that the guard orders divide a selected period such as 36 or 72.

**Additional exact observations.** In every one of the 2,128 irredundant phase assignments of either size, a phase has at most two witnesses. Exactly 64 assignments are disjoint partitions; all are the single order pattern (2,4,8,16,32,64,64), i.e. the first five Fermat primes and both prime factors of F_5=4294967297. Thus the complete partition has a six-step dyadic staircase with its last cell split between two names at order 64. Every other cover has an overlap. The mod-2 XOR of witness indicators consequently reports a hole at each double-hit phase, while the sum of indicators minus the sum of pairwise products is identically one. No third-order guard interaction is needed for ANY irredundant cover of size <=7, not merely the Selfridge example.

## Proof of the finite search reduction

Fix a partial list of ordered moduli d_1<=...<=d_j and residue choices r_i. Let L=lcm(d_i) (empty list L=1) and let U be the number of uncovered residues modulo L. If U>0 and there are at most h remaining guards, each future modulus is >= the next modulus d. The sum of the future class densities is at most h/d. Covering the uncovered fraction U/L therefore forces d<=floor(hL/U). This bound applies to *every* complete cover without any external cutoff on modulus. If the uncovered fraction is zero, a minimal cover must already have ended. Detect final minimality by individually deleting every listed guard.

At each step, translations by multiples of L fix all earlier residue choices. On the new modulus d, they have orbits given by residue modulo gcd(L,d), so it suffices to try r=0,...,gcd(L,d)-1. At the end, take every global translation by 0,...,L-1 to restore all named phases. This is a quotient using the same marked global shift, not independent shifting of local clocks.

Compute U by integer inclusion-exclusion. An intersection of selected residue classes exists iff r_i=r_j mod gcd(d_i,d_j) for every pair; its size is L/lcm(selected d_i). This is the generalized CRT. Distinct prime guards of a given order are constrained by the exact factor list of 2^d-1. For d<=32 trial division is sufficient. In the seven-guard census **relax all orders beyond 32**: permit arbitrarily many names at those orders. This enlargement cannot miss a genuine cover. The finite recursion itself visits no proposed order above 64. Every surviving irredundant order above 32 is one of 36,48,64. Exact factorizations yield order-36 primes {37,109}, order-48 {97,673}, and order-64 {641,6700417}. The replay checks the complete factors of 2^36-1, 2^48-1, 2^64-1 by trial primality on listed factors, multiplication/division and return order. Remove the two relaxed patterns requiring three distinct primes at order 36 or 48. Restore every distinct prime naming and translation, deduplicating by the sorted (prime,residue) tuples.

The cap-six search has 2,184 nodes, by depth (1,4,14,73,303,1024,765); highest proposed order 32. Cap-seven has 59,274 nodes, by depth (1,5,27,137,953,5716,24927,27508); highest proposed order 64. At cap seven the relaxed search has 43 minimal normalized leaves, including the two six-guard leaves; only the actual naming step passes real prime constraints. Exact replay: [standalone JavaScript](https://github.com/eliottcassidy2000/math/blob/e55fcf375d755fc4d5dd37d2c6bdad0105ed2352/research/hadamard-all-six-seven-prime-doubling-covers.mjs). For each named assignment replay checks coverage and indispensability directly on every phase as well as the CRT coefficient.

## Entire order and collision census

Order pattern | period | named assignments | single-hit phases | double-hit phases
---|---:|---:|---:|---:
2,3,4,8,12,24 | 24 | 48 | 16 | 8
2,3,4,8,12,16,48 | 48 | 192 | 30 | 18
2,3,4,8,12,48,48 | 48 | 96 | 32 | 16
2,3,4,8,16,24,48 | 48 | 192 | 32 | 16
2,3,4,8,16,48,48 | 48 | 96 | 33 | 15
2,3,4,8,24,48,48 | 48 | 96 | 34 | 14
2,3,4,9,12,18,36 | 36 | 288 | 23 | 13
2,3,4,9,12,36,36 | 36 | 144 | 24 | 12
2,3,4,12,16,24,48 | 48 | 192 | 34 | 14
2,3,4,12,18,36,36 | 36 | 144 | 26 | 10
2,3,4,12,24,48,48 | 48 | 96 | 36 | 12
2,4,8,12,16,24,48 | 48 | 192 | 44 | 4
2,4,8,12,16,48,48 | 48 | 96 | 45 | 3
2,4,8,12,24,48,48 | 48 | 96 | 46 | 2
2,4,8,16,24,48,48 | 48 | 96 | 47 | 1
2,4,8,16,32,64,64 | 64 | 64 | 64 | 0

Here the modulus is the lcm of the list. To replay the collision column, add the following after the certificate's out list is formed:
```js
const table={};
for (const a of out) {
 const L=a.D.reduce(lcm,1), n=Array(8).fill(0);
 for(let t=0;t<L;t++) n[a.D.reduce((s,d,i)=>s+Number(t%d===a.Q[i]),0)]++;
 assert(n[0]===0&&n.slice(3).every(x=>x===0));
 let key=a.D.join(','), row=[L,n[1],n[2]].join(',');
 if(table[key])assert(table[key]===row);else table[key]=row;
}
console.log(table);
```
The dyadic exact partition can also be read without the search: greedily choose a parity class, then one of the two child classes in the surviving residue at each order 4,8,16,32. The two remaining order-64 phases go to 641 and 6700417 in either order. Thus 2^5*2=64 choices. Its order-only skeleton is not a claim that the 64 assignments equal tournament tilings under a natural map, but supplies a precise five-binary-choices-plus-one-physical-name model to compare with the six-bit tournament space.

## Height comparison on the same frame

For a named phase assignment (p_i,r_i), the minimum odd positive CRT representative x on the plus rail comes from k=-2^{-r_i} mod p_i. With M=product p_i, the minimum odd minus-rail coefficient is 2M-x, since k=+2^{-r_i} and both use the same odd parity lift. The minimum across all named assignments is 78557 (primes ordered 3,7,5,73,13,19,37, phases 0,1,1,3,11,15,27); for the minus rail it is 509203 (primes 3,7,5,17,13,241, phases 0,2,1,7,7,3). Both minima exceed each guard prime, so divisibility means compositeness, not equality with the guard. Any redundant cover of at most seven guards contains an irredundant one, hence cannot introduce a coefficient below these minima. This includes arbitrary-order guards.

## Cross-session mechanisms

- [Zsigmondy equal-period two-state versus marked synchrony](https://github.com/eliottcassidy2000/math/commit/ffad4b0b547966efa29b7ca630108dfc42fa4622): exact order 6 has no prime name, even though compatible clocks of period 6 exist. Here the missing order-6 name is a literal exclusion in the candidate list. The global translation quotient preserves synchronized CRT addresses.
- [Zeckendorf divisor-staircase read packing](https://github.com/eliottcassidy2000/math/commit/e78173e3e7bcbc625bf643de4c8f9dbb74a32a78): the earlier 2,4,8 chain has sharp disjoint-read versus reused-read distinction. The exact dyadic partition extends 2,4,8 to 16,32 and then two order-64 ports; overlapping nondyadic covers require the pairwise witness mark instead.
- [June metagraph congruence subgroup/first and second moment dictionary](https://github.com/eliottcassidy2000/math/commit/203d2cfde3930d6db543c761fa8c04b105eece44): first moments give the residue-density pruning inequality; pair intersection remembers concrete congruence phase. In the present bounded cover model this is enough even for exact pointwise witness count, because no triple is occupied. This is a proved finite statement here, not the archived modular-form conjecture.
- [Riesel 8-by-prime wheel cutoff](https://github.com/eliottcassidy2000/math/commit/2708e84ec909f730ce47db86ed5926a2bd130eec), extending Neményi's [3-to-5 torus-knot clock](https://github.com/eliottcassidy2000/math/blob/1b63768d4d188932cd37c175c915e4ba0f544272/research/nemenyi-riesel-torus-knot-three-to-five-clock.md): prior complete result fixed a particular wheel family. The density bound here removes the fixed-wheel hypothesis in exchange for a strict physical guard count. The periods 24,36,48,64 emerge from that budget rather than being input.

This leaves the true global conjectures open: a smaller Sierpiński/Riesel number, if it exists, could lack a finite cover or need at least eight guards. Nothing here proves all-composite sequences admit a bounded-size cover. Priority of this small-cover enumeration is not asserted.
