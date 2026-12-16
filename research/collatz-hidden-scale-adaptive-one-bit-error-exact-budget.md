# Exact bit-query budget with one error and an unknown Collatz merger scale

For the [common-aperture actual merger family](https://github.com/eliottcassidy2000/math/blob/8a84f86fba0cdec22cdedfa5b81c7cb62f00b99b/research/collatz-unknown-merger-scale-adaptive-bit-lower-bound.md), let G be the number of allowed scales. Keep radius R, and let each physical bit be read at most once. To decide **zero versus two broken gaps** with one arbitrary erroneous bit report, the sharp adaptive budget is
```
3 if G=1;  5 if G=2;  2G if G>=3.
```
The sharp fixed bank has 3G bits. The target is the break class, not necessarily the identity of the hidden scale. The result does not model a fault that corrupts the whole central cell. [Euler's bit distance](https://github.com/eliottcassidy2000/math/blob/6a13eddb5d3fb4014bb92bb97905c13f96a72423/research/collatz-hidden-merger-scale-three-bit-error-threshold.md) rules out two errors altogether at this aperture.

## Physical bit dictionary

Normalize each bit by XOR with the background bit on its position. Outside the active eleven-bit band every answer is then 0. Within its band call the zero-break class A and the two-break class B. There are exactly two A-only deviation bits (named A1,A2), one B-only deviation bit (B), and at least two locator bits (L1,L2) that deviate for either class. In both rails the A-only bits are k+2 and k+4, the B-only bit is k+3, and k+5,k+8 are locators: this follows from the low-nine values 215/203 against all ones on plus and 308/296 against all zeros on minus (on minus A is the larger of the two low-nine values). The high CRT adjustment is shared within each pair, so any additional nonconstant bit is just another locator. Other cells are constant on the entire promised family.

## Fixed and adaptive bounds

A fixed bank must contain all three class-differing bits in each band, since within that band the opposite classes differ exactly at those positions. Those 3G bits suffice: classes differ at distance three within a band, and across different bands an A input has two deviations and a B input one, on disjoint supports, again distance three. It is irrelevant if two inputs of the same class are closer.

For any adaptive bank follow the all-zero normalized transcript. To eliminate A altogether, every A candidate must have at least two queried deviations, and similarly for eliminating B. A useful queried bit belongs to at most one band. Thus one cannot terminate on that transcript before 2G queries for G>=2. At G=1 the pair distance needs three. A four-query exhaustive recurrence for G=2 is given below and rules it out even granting extra locator bits.

For G>=4, read two locators of the first band. If both are 0 the band is impossible and the one-error budget remains for the other G−1 bands. If both are 1 the band is identified, and the three class bits correct the wrong report if any. If the replies split, the possible error has been spent for every candidate. Read one A-only and the B-only bit in this first band. They either decide its class or rule out the band, after which one A-only read per remaining band is enough. The respective worst costs are 2+2(G−1), 5, and G+3, all <=2G. The same first-band rule gives five at G=2 using the three-bit G=1 solution for a unanimous locator pair. For G=3 the following finite decision-tree recurrence supplies a six-query strategy (and 2G is already a lower bound).

## Small exact replay

The query list contains real distinct copies of A1,A2 (same Boolean function) and different locators. The G=2 impossibility test gives four locators per band, which can only help any depth-four tree and subsumes extra physical locators. Constant reports can be omitted, since an adversary can always answer them truthfully. The no-lie and one-lie masks x,y are updated exactly after each report; the remaining physical-query mask q prevents rereading. Stop as soon as all remaining candidates have the same class. Try all legal queries and require both branches to succeed. This supplies the strategy by retaining a successful query in each feasible state.

```js
function win(g,locators,depth) {
  const u=(1<<(2*g))-1, A=(g===2?5:21), B=u^A, Q=[];
  for(let j=0;j<g;j++){
    const a=1<<(2*j), b=2<<(2*j);
    Q.push(a,a,b);
    for(let i=0;i<locators;i++)Q.push(a|b);
  }
  const memo=new Map();
  function go(x,y,q,n){
    const z=x|y;
    if(!(z&A)||!(z&B))return true;
    if(!n)return false;
    const key=[x,y,q,n].join(",");
    if(memo.has(key))return memo.get(key);
    for(let j=0;j<Q.length;j++)if(q>>j&1){
      const m=Q[j], c=u^m, r=q^(1<<j);
      if(go(x&c,(y&c)|(x&m),r,n-1) &&
         go(x&m,(y&m)|(x&c),r,n-1)){memo.set(key,true);return true;}
    }
    memo.set(key,false);return false;
  }
  return go(u,0,(1<<Q.length)-1,depth);
}
if(win(2,4,4)||!win(3,2,6))throw Error("unexpected depth");
```

The disjoint bands make this different from a generic pair-literal carry game: cheap common locator bits can discard a whole band, but those locators alone never determine the break class. This is a conditional table-read tariff, not an extension of the observed Collatz histories to infinite orbits.

Archive transfers: [one-unit Smith precision](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) is a cue to retain the exact layer where a difference lives; [CRT tournament trace robustness](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1) supplies the distinction between redundant physical queries and repeated reports; [Golay centroids](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) motivate distinguishing recovery of the class from recovery of the individual marked input.
