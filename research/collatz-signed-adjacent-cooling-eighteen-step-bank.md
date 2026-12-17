# A signed 18-step adjacent-join bank after a long odd run

Extend [Littlewood’s depth-eight adjacent-pair bank](https://github.com/eliottcassidy2000/math/blob/cfc0aab2873af13ef2d2ec0043663fc9929f78b3/research/littlewood-collatz-adjacent-merge-after-long-odd-run-two-clock-cutoffs.md) without a square restriction. Write T_s for the shortcut map with odd branch (3n+s)/2, s=±1. Start at n=2^ℓ u−s with u positive odd. The marked smaller source is (n−s)/2=2^(ℓ−1)u−s. With q=3^(ℓ−1)u, after their respective initial odd runs the values to compare are 3q−s and q−s. Measuring times from these two addresses is equivalent on the plus rail to comparing the original adjacent pair at equal absolute times, since the smaller source is the first halving of n−1.

**Second cooling.** For q≡3s mod 4, the main path takes 00 and the smaller path takes 01. Both reach (3q−s)/4. This uses the very same odd u throughout, all comparisons are exact, and on the plus rail happens before any drop for ℓ≥4. Thus the second-cooling phase is universal within its eligible half of the lifts, even though its compatible smaller branch can be longer than one step. The identity is not a square-source requirement.

**New bank.** With up to 18 shortcuts beyond the two comparison addresses, there are **72,418 of 131,072 odd dyadic classes** giving an affine-identical meeting, or **55.25055%**. For every ℓ≥20, all of these are certified pre-drop on both signed rails. The sign changes the class by q↦−q rather than changing the counts. Among odd classes, 65,536 meet at relative step 2 and 6,882 more meet at steps 8–18. The earliest synchronous meeting gives a fresh last edge: identical incoming parity on that step would force the two preceding states to agree. This is a bounded bank for that marked companion, not a universal Collatz proof.

## Why the check applies to complete residue classes

At relative time i the main value is (3^(o+1)q+s(C−3^o))/2^i, where o is its odd count and C its standard positive-rail offset. Both arms' parity words through 18 are determined by q mod 2^18; checking both the integer constant and the 3-power slope proves an identity on every lift. For an unequal slope, an accidental synchronous equality requires q≤2·3^18, since both scaled offsets lie within ranges of total difference at most 2·3^18. But q≥3^19 when ℓ≥20, so the census is exact on the synchronous bank at that run length.

For the pre-drop comparison subtract n before normalizing:
```
2^i(T_s^i(3q−s)−n)
 = (3^(ℓ+o)−2^(ℓ+i))u + s(C+2^i−3^o).
```
The unsigned carry in the second term is nonnegative: C≥3^o−2^o, by moving the o odd positions as early as possible. Test the minus sign and u=1 at ℓ=20 on every successful main prefix. The margin is strictly positive, and grows with ℓ because 3^(ℓ+o)>2^(ℓ+i). The initial ℓ odd steps themselves increase the positive seed. This verifies the same pre-drop claim at the least lift on both signed rails.

## Replay
```js
const D=2**18,stats={};let min=null;
for(let q=1;q<D;q+=2){
 let a=3*q-1,b=q-1,A=3,B=1,o=0n,C=0n,margin=null;
 for(let i=1;i<=18;i++){
  const ea=a%2,eb=b%2;
  a=ea?(3*a+1)/2:a/2;b=eb?(3*b+1)/2:b/2;
  if(ea){A*=3;o++;C=3n*C+2n**BigInt(i-1);}if(eb)B*=3;
  const back=2n**BigInt(i),power=3n**o;
  const m=3n**20n*power-2n**20n*back-(C+back-power);
  if(margin===null||m<margin)margin=m;
  if(a===b&&A===B){stats[i]=(stats[i]??0)+1;if(min===null||margin<min)min=margin;break;}
 }
}
if(stats[2]!==65536||Object.values(stats).reduce((x,y)=>x+y,0)!==72418||min!==3482590094n)throw Error(JSON.stringify(stats));
console.log(stats);
```

## Join with the complementary nine-gate

[Weil’s one-halving spill certificate](https://github.com/eliottcassidy2000/math/blob/6fc0cb68a38bf8ed997580ada173593aadbd2978/research/collatz-one-cooling-spill-exact-fresh-length-and-nine-gate.md) applies on the plus rail for ℓ≥5 whenever u≡0 mod 9 and q≡1 mod 4. Every odd dyadic class omitted by the 18-step companion bank already has q≡1 mod 4 (the entire q≡3 mod 4 half is covered). Since q=3^(ℓ−1)u and multiplication by 3^(ℓ−1) is invertible mod 2^18, each omitted class splits into exactly nine original u classes mod 9, with one new certificate. On the plus rail for every ℓ≥20, the union therefore certifies precisely **710,416 of the 1,179,648 odd u classes modulo 9·2^18** (about 60.22%), as a count of these two receipts, without assuming independence of events along an orbit. The independence needed is just CRT on the one original u address.
