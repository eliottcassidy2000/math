# Cap-10 second drop is sharp for every congruence filter

[Gauss's cap-10 theorem](https://github.com/eliottcassidy2000/math/commit/88af63f82aac375fdd4a22432fac36a68c92f2b8) removes normalized height 3 by depth 31 on any raw-gap-at-most-10 block of primes above 17. The last possible height 3 cannot be removed by adding more prime-residue restrictions: a single admissible 32-tuple already realizes it at depth 30. In particular the bound is sharp for actual consecutive primes **conditional on Dickson's prime-tuple conjecture**. No actual prime realization is claimed.

Take the offsets

    0, 4, 6, 16, 24, 34, 42, 52, 60, 70, 72, 82, 84, 94, 102, 112, 114, 124, 126, 136, 144, 150, 154, 156, 160, 166, 174, 184, 192, 202, 210, 216

Their consecutive gaps are 2,4,6,8 or 10. After halving the gaps and subtracting 1, repeated absolute differences give apex 3 at depth 30, where depth zero is the normalized gap row. The same cone has cap 3 after depth two, and height 3 survives in every subsequent row. For primes 2,3,5,7,11,13,17,19,23,29,31 the distinct offset-residue counts are respectively 1,2,4,6,10,12,16,18,21,24,21; all are strictly smaller than the modulus. For any larger prime there are just 32 offsets. Therefore this tuple passes all prime clocks at once, with the actual integer comparison signs. For any finite bank of prime clocks, CRT realizes a common translate avoiding all their zero residues.

**Consecutive-prime conditional lift.** Merely invoking a prime tuple would allow extra internal primes. For every omitted candidate of odd value (here there are 77 omitted even offsets in [0,216]), assign a distinct prime larger than 216; prescribe the base translate to make that omitted point divisible by its assigned prime. Also prescribe an odd base. The CRT class is x=a+Lt. For each prime dividing L, all 32 target linear forms a+Lt+o are nonzero mod that prime: at the assigned large prime the difference between any target offset and that prime's omitted offset is nonzero and smaller than the modulus. At any prime not dividing L, multiplication by L and translation preserve the proper offset-residue count. Thus the linear forms are admissible. Dickson gives arbitrarily large t making all target integers prime; every omitted point is either even or a larger multiple of its assigned prime. Hence the targeted primes are consecutive. An unconditional cap-10 drop from 3 to 2 already at depth 30 for all sufficiently large primes would therefore contradict Dickson.

**How found.** Use Gauss's 2310-directed acyclic graph for depth-two {0,3} words, and pursue 29 emitted symbols with a high Lucas apex. Carry a seen-offset mask for each prime 13 through 31 and prune paths the moment a mask becomes full. Verification of the exhibited tuple needs only the code below. The finite-wheel question for height 3 is now settled under admissibility; height 2 and unbounded input gaps are different problems.

```js
const O=[0,4,6,16,24,34,42,52,60,70,72,82,84,94,102,112,114,124,126,136,144,150,154,156,160,166,174,184,192,202,210,216];
const P=[2,3,5,7,11,13,17,19,23,29,31], want=[1,2,4,6,10,12,16,18,21,24,21];
if(P.some((p,i)=>new Set(O.map(a=>a%p)).size!==want[i]))throw Error("bad phase counts");
let a=O.slice(1).map((x,i)=>(x-O[i])/2-1);
if(a.length!==31||Math.min(...a)!==0||Math.max(...a)!==4)throw Error("bad gaps");
for(let r=1;r<=30;r++){
 a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 if(r>=2&&Math.max(...a)!==3)throw Error("bad apex at cut "+r);
}
```
