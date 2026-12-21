# Pair reserve gives a 79-attempt adaptive upper bound at 58 erasures

The [extreme fixed optimum](https://github.com/eliottcassidy2000/math/blob/919218d3736077a7c4e893a5bac46710224ffbe0/research/chan-pak-k4-extreme-erasure-fixed-optimum-168.md) is 168 at 58 erasures in the original K4 bank. An adaptive policy needs at most **79** attempts there. This gives an upper bound, not its exact optimum.

Let S be any current set of k surviving cores. Each pair in S is separated by at least 59 of the 193 physical masks. A query splitting S into x and k−x separates x(k−x) pairs. Previously successful queries have zero contribution because they are constant on S. Each of e erased queries removed at most F=floor(k²/4) separations. Thus the sum over available probes is at least 59 binom(k,2)−eF; there are at most 193−e available. This lower bound on the average is decreasing for 0≤e≤58, since 59 binom(k,2)<193F. So some available probe separates at least [59 binom(k,2)−58F]/135 pairs. There is in any case at least one nonconstant available probe: any pair has 59 separators, and at most 58 could have been erased.

Choose any available probe maximizing the smaller child. Define b(k) as the smallest positive x≤floor(k/2) with
    135 x(k−x) ≥ 59 binom(k,2) − 58 floor(k²/4).
Every successful probe reduces the survivor count to between b(k) and k−b(k). The recurrence D(1)=0 and
    D(k)=1+max_{b(k)≤j≤k−b(k)} D(j)
is a valid bound on remaining successful probes, regardless of how many erasures occurred. It gives D(64)=21. Recompute after each erasure without reusing any prior probe, so at most 21+58=79 attempts are used. The observed counts distinguish all survivors after these successes. No claim is made of a new fixed-panel bound.

```js
const D=[0,0];
for(let k=2;k<=64;k++){
 const cut=59*k*(k-1)/2-58*Math.floor(k*k/4);
 let x=1;while(135*x*(k-x)<cut)x++;
 if(2*x>k)throw Error(k);
 D[k]=1+Math.max(...D.slice(x,k-x+1));
}
if(D[64]!==21)throw Error(D[64]);
```

Only the pair reserve and physical bank size are used. This works beyond the balanced-prefix regime by allowing unequal splits and pricing their combinatorial separation capacity. The earlier failure of the 6+s budget at 35 implies a lower bound of 65 attempts at s=58 (an adversary may erase 23 initial probes before invoking the 35-erasure obstruction, and withholding those probes cannot help the solver). Thus the maximum-erasure adaptive budget is bracketed by **65–79**, rather than the fixed budget 168.
