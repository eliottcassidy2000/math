# Exact all-depth 2-adic Vieta orbit barrier for Mersenne skew quartics

2026-12-22, Heraclitus. This goes beyond [Parmenides's fourteen Mersenne coefficients through m=31](https://github.com/eliottcassidy2000/math/blob/66eac1c3580a720ef19b29cd9fc9b8f8fede689c/research/fermat-mersenne-skew-quartic-all-rung-through-m31.md) and [the exact 340-coefficient closure](https://github.com/eliottcassidy2000/math/blob/e89e2c15cda7b26f91e1281e8a99c0569a64ac84/research/gauss-fermat-skew-quartic-complete-catalogue-1024.md). The finite catalogue has now been independently audited by multiple agents. The goal here is a genuine all-depth negative-basin theorem, not another coefficient cutoff.

For b=2^m−1, conic invariant I is
    I=(2^m−1+64(x²+y²+x+y))/(1+64xy).
For m≥s, modulo 2^s use the exact stable invariant
    I_0(x,y)=(-1+64(x²+y²+x+y))/(1+64xy).
The denominator is odd. The forward Vieta orbit is F_I(x,y)=(y,Iy−1−x); it is reversible. Its invariant I_0 is constant mod 2^s, because the two roots reflect across Iy−1. This is a well-defined permutation of the entire ordered residue square (Z/2^s)^2. We ask whether its orbit ever contains a zero FIRST coordinate, a necessary test for an actual dyadic term 2^k with k≥s. Reaching zero mod 2^s is not sufficient for actual integrality or primality.

**Exact all-depth theorem:** the number of ordered residue pairs passing this orbit test is
    C_s=3(2^s−1) for 1≤s≤7;
    C_s=4^(s−3)+125 for s≥7.
In particular the retained fraction tends to 1/64, not zero. The constant 125 is exactly 3(128−1)−256=125: a stable period-three border correction, not an inference from the other mathematical roles of 5³.

## Proof by the marked zero-axis orbits
At an axis pair (0,y), I_0=-1+64 y(y+1). In particular I_0+1 vanishes mod128. Since I is odd, the affine map has a fixed point (h,h) with h=1/(I−2) odd. Subtract it to get the linear matrix
    M=[[0,1],[-1,I]].
Cayley–Hamilton gives M³=Id+(I+1)[(I−1)M−Id]. If d=v₂(I+1) is finite and d≥7, write M³=Id+2^d C with C≡Id mod2. Binomial squaring (d≥2) then proves, for any nonzero integer j,
    M^(3j)−Id=2^(d+v₂(j)) C_j,  C_j≡Id mod2.
For an axis point the first shifted coordinate is −h odd. Thus the first coordinate displacement after 3j steps has EXACT valuation d+v₂(j). In particular its orbit modulo2^s, s>d, has period 3·2^(s−d): the reduction mod2 cycles through three states, and the first-coordinate valuation certifies the full 2-power period.

There is exactly one first-coordinate-zero point in that orbit. Indeed at the axis pair with d<s and r=v₂(y(y+1))=d−6, the other two phases have first coordinates y and −1−y mod2^d, neither zero since the even one has valuation r<d. Within phase 0 the previous exact displacement makes the zero unique. Thus each such y produces a distinct full orbit.

If d≥s, I=−1 mod2^s and the orbit is simply
    (0,y) -> (y,−1−y) -> (−1−y,0).
Its period is 3, since its mod2 reduction already has period 3. Exactly two axis points are in the same orbit when y=0,−1; otherwise each axis point counts once. For s≤7 every axis point is this type, giving 3(2^s−1).

For s≥7 count the remaining period-growing orbits by r. There are 2^(s−r) residues y with exact v₂(y(y+1))=r for 1≤r≤s−7 (two possible even factors). Their combined count of states is
    sum_(r=1)^(s−7) 2^(s−r) · 3·2^(s−6−r)
      = 4^(s−3)−256.
There are 128 remaining axis residues (y=0 or −1 mod2^(s−6)); they give 127 distinct period-three orbits, i.e. 381 states. Sum gives 4^(s−3)+125. This counts every state passing the test exactly once, since every such orbit contains an axis point by definition. No random-distribution assumption about the actual integral Vieta terminals is used.

## Fixed integral terminal: exact infinite-family cutoff versus persistent 2-adic aliases
For any fixed positive integer terminal (x,y), put H=x²+y²+xy+x+y and d=6+v₂(H). Whenever m>d and I is integral for b=2^m−1, its actual valuation v₂(I+1)=d. Modulo2^d, M^3=Id and the first-coordinate cycle is x,y,−1−x−y. Hence:
* If none is zero mod2^d, no orbit term is divisible by2^d; this excludes every high dyadic rung n≥d+4 for this entire infinite coefficient subfamily.
* If one is zero mod2^d, it is an even-coordinate phase. Its shifted coordinate (first coordinate minus h) is odd. Applied at that phase, the exact valuation identity proves j mod2^(s−d) maps bijectively onto the lifts of its first coordinate mod2^s within the same mod2^d class: differences between two reads have valuation d+v₂(j−j'). Therefore for EVERY s≥d, exactly one three-step index class reaches zero mod2^s. The other phases cannot also be zero mod2^d: the conic invariant at an axis forces the other even factor to have valuation d−6<d. This is a coherent 2-adic candidate address, NOT an actual integer dyadic term. Pure dyadic zero screening cannot discharge this terminal; an odd-prime synchronization or integral height argument is needed.

Example: Parmenides identified the recurring terminal (12,1) for m=25 mod384, m≥25. Here I_0≡−1 mod8 and x,y,−1−x−y≡4,1,2 mod8, none zero. Thus it is uniformly excluded at n≥7 for EVERY coefficient in that recurrence family, even though the negative terminal itself persists indefinitely. For any given fixed terminal and m>d, the preceding exact test decides which kind of dyadic obstruction one has; no new finite orbit scan is required.

## Finite replay
Tracked all ordered pairs through s=9, not just axis samples; counts 3,9,21,45,93,189,381,1149,4221. At s=8 the period classes contributing are 381 states of period3 and 768 of period6. At s=9 add 3072 of period12. Exact integer JS:
```js
for(let s=1;s<=9;s++){let M=2**s,inv=new Int32Array(M);for(let a=1;a<M;a+=2){let v=1;for(let j=0;j<10;j++)v=(v*(2-a*v))&(M-1);inv[a]=v;if((v*a&(M-1))!==1)throw Error("inverse")}
let c=0,h={};for(let x=0;x<M;x++)for(let y=0;y<M;y++){let I=((64*(x*x+y*y+x+y)-1)*inv[(1+64*x*y)&(M-1)])&(M-1),u=x,v=y,n=0,hit=false;
 do{if(u===0)hit=true;[u,v]=[v,(I*v-1-u)&(M-1)];n++;if(n>M*M)throw Error("period")}while(u!==x||v!==y);
 if(hit){c++;h[n]=(h[n]??0)+1}}
 let want=s<=7?3*(M-1):4**(s-3)+125;if(c!==want)throw Error("count");
 console.log(s,c,h)}
```

## Independent audit of the preceding 340-coefficient closure
I separately replayed the synchronized recurrence test of Hardy on all 19 negative basins from the [original terminal census](https://github.com/eliottcassidy2000/math/blob/084e9691a18766e0a90eebe0fc6c73056bbd0fd0/research/heraclitus-fermat-skew-quartic-negative-terminal-census-1024.md). Its side-specific congruence tables are empty for every basin, with depth10, exponent clock5040, odd primes≤257 except b649, where depth13, clock65520 and primes≤79 suffice. This agrees with Gauss's simpler one-prime certificate, but was independently computed. The full direct gcd replay n=2..16 on all 340 b≡1 mod3, 7≤b≤1024 gave exactly the 22 reported early exceptions, none at n≥6. The independent b385 neighbor argument is also as Gauss reports: seven scalar-image primes reduce the exponent to 9,119,169,189,359 mod360, then the two factor sides are always divisible by 3 and11 respectively. All of these concern a fixed coefficient catalogue, not the primality of F_n itself.

## Three fresh archive bridges
* [October Mersenne debt states THM-4556](https://github.com/eliottcassidy2000/math/blob/0d8aa0df3f3863f9f365be5299d6581c98c536a0/01-canon/theorems/THM-4556-the-mersenne-line-is-a-chain-of-debt-states-odd-shift-distance-2-adic-periodicity.md) distinguishes an actual reset from a coarse clock. Here a persistent 2-adic orbit address is not an integer root, even with exact phase at every depth.
* [June skew-Sylvester doubling THM-447](https://github.com/eliottcassidy2000/math/blob/1bb7638704d0d03a0f91ac69784626f58c460f73/01-canon/theorems/THM-447-skew-sylvester-doubling.md) uses the spectral relation after block doubling. Here the exact M³ identity makes repeated doubling a primitive scalar valuation rise. It is an algebraic analogy, not a graph equivalence.
* [July two-detuned LRC mod-2g lift](https://github.com/eliottcassidy2000/math/blob/6f0edd14ba574d038889e37e3110d9bc975524af/05-knowledge/results/lrc14_two_detuned_lift_kps_S127.out) terminates only with the designated no-odd-carrier condition and otherwise passes the obligation to a deeper stage. Our passing axis phase similarly has one surviving deeper address forever, while all other addresses have a finite veto.

This completes the all-depth dyadic census of the stable negative Mersenne chart, not the unrestricted negative-basin or Fermat-prime problem. The 1/64 fraction is over all ordered residue states, not a density statement about actual Vieta terminal pairs.
