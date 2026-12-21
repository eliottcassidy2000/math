# Actual fixed-phase 3-torsion crown completed by two more prime witnesses

The [missing 3263615436 corner](https://github.com/eliottcassidy2000/math/blob/6237e9a0f29e41fae171f2b6f066d8a4aae51633/research/gilbreath-actual-fixed-phase-missing-crown-3263615436-prime-witness.md) was one of the two tapes identified by [Littlewood's Smith completion](https://github.com/eliottcassidy2000/math/blob/bbc279acbfbf71659177b2200967bf6541fd2df4/research/littlewood-gilbreath-actual-crown-board-two-missing-torsion-tapes.md). The second is now also an actual consecutive-prime block in the original named phase, and a third originally missing accepted tape has also been found.

```
3263453436: x=127405557782851, j=55153921118, x mod2310=271,
holes 12:31, 18:29, 40:23, 42:13, 76:29 (offset:divisor),
all eleven retained sites prime; trial cap 11287407, 744222 primes tested.

3245453436: x=48770735955751, j=21112872708, x mod2310=271,
holes 12:19, 22:13, 40:31, 42:17, 76:17 (offset:divisor),
all eleven retained sites prime; trial cap 6983604, 475603 primes tested.
```
Both fourth difference rows are exactly 111111. The first literal z-label is 1 and the second 2.

The eight actual accepted tape types specified by Littlewood's completion are now all verified on consecutive primes in **one fixed wheel phase**:
```
3623633436   2,420,506,051
5423453436  93,181,304,641
5423615436  93,592,581,661
3263435436 118,168,431,421
5423435436 328,201,591,681
3245633436 342,251,757,811
3263453436 127,405,557,782,851
3263615436 308,138,266,721,941
```
Their named incidence matrix has Smith list (1,1,1,1,1,1,1,3). Thus actual separate consecutive-prime blocks, all in phase 271, suffice to realize the sought **order-three torsion** in this finite named readout. The extra 3245453436 occurrence extends it to a nine-tape bank and gives five of the original six accepted corners in the fixed phase. The remaining original accepted type is 3623615436. Neither the eight-tape result nor the extra corner claims that their roots admit the prescribed *integer additive* placement, that the full original hexagon is realized, or a proof of Gilbreath.

## The four-guard-plus-one search

The earlier five-guard search fixed every omitted site by one of primes13,17,19,23,29. To increase yield, keep classes with exactly four of the five holes already composite by these primes; then the last hole can be certified composite by any prime. For 3263453436 there are 2,626 such classes modulo 2,800,733; for 3245453436 there are 2,025. Starting at j=2,500,000,000, search in these classes with the same retained-site sieve and probable-prime prefilter. At the respective hits the numbers of candidates surviving through197 were 339,636 and 92,861. Among them 19,157 and 5,220 survived through1030, and 31,494 and 8,740 site-level base-two tests were performed. Both hits use a previously missing composite guard at p=31. These are targeted scans, not global minimal-height claims.

## Exact independent replay

```js
const X=[{"w":"3263453436","x":127405557782851,"j":55153921118,"holes":[12,18,40,42,76],"f":[31,29,23,13,29],"cap":11287407,"count":744222},{"w":"3245453436","x":48770735955751,"j":21112872708,"holes":[12,22,40,42,76],"f":[19,13,31,17,17],"cap":6983604,"count":475603}];
const wheel=[0,6,10,12,18,22,28,36,40,42,46,52,60,66,76,78];
for(let z of X){
 let P=[0];for(let g of z.w)P.push(P.at(-1)+2*+g);
 if(P.at(-1)!==78||z.x%2310!==271||wheel.filter(o=>!P.includes(o)).join()!==z.holes.join())throw Error("phase/holes");
 if(!z.holes.every((o,i)=>(z.x+o)%z.f[i]===0))throw Error("guard");
 let cap=Math.floor(Math.sqrt(z.x+78)),s=new Uint8Array(cap+1),count=0;
 for(let p=2;p<=cap;p++)if(!s[p]){count++;if(P.some(o=>(z.x+o)%p===0))throw Error("composite");
  if(p*p<=cap)for(let q=p*p;q<=cap;q+=p)s[q]=1;
 }
 if(cap!==z.cap||count!==z.count)throw Error("sieve");
 let a=[...z.w].map(Number);for(let k=0;k<4;k++)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 if(a.join("")!=="111111")throw Error("row");
}
```
Use Littlewood's liveSmith replay on the eight words above: the exact gcds of maximal minors yield one factor3, all other nonzero factors1. All asserted new prime sites were independently trial-division checked with the above code.

The actual crown gluing now retains the comparison bit which disappears under independent scalar labels. Modular squarefree guards enforce the genuine consecutive boundary, Rule90 certifies the parity shadow but the integer fourth row certifies acceptance, and the marked Ferrers-like incidence lattice supplies the extra 3-torsion. The numerical equality of the label is not substituted for primality. This is a finite unconditional realization, not an assertion that the infinite Gilbreath leading column has been proved.
