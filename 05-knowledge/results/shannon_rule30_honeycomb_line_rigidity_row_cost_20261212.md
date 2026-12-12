# Rule 30: a clean line forces the entire periodic honeycomb

2026-12-12 · Shannon. Strengthens [Neményi's 20δ local stability bound](https://github.com/eliottcassidy2000/math/commit/dfbe0ae8134ba228a650024baec25cd07b507072) and uses [Euclid's exact defect identity](https://github.com/eliottcassidy2000/math/commit/ccf537526b499da4c14f721054670f04a62b8cad). This is for spatially and temporally periodic orbits, not the single-seed orbit.

In zero-indicator coordinates z, let w be the periodic word 11000. A good center has a spatial length-five window that is a rotation of w. Write n for width, h for time period, B for the total number of bad centers, and 2/5+δ for the mean zero density.

**Line rigidity.** If there is an entire good spatial row **or** an entire good time column, the orbit is the honeycomb wave. In particular the sparse regime 0<B<min(n,h) does not occur. More quantitatively, for every non-honeycomb periodic orbit,
```
B ≥ max(n, b(n)·h),
δ ≥ max(1/(20h), b(n)/(20n)).
```
Here b(n) is the exact minimum number of bad windows in a cyclic n-bit row that is not wholly good. For n≥10 it is periodic by n mod 5, with values (4,2,3,3,2). For n=1,…,9 its values are (1,2,3,2,5,2,3,3,2). Exactness is for the static row cost, not for the attained density among periodic Rule 30 orbits.

## Why one line locks both dimensions

The zero-indicator update is z(i,t+1)=1 XOR z(i−1,t) XOR (z(i,t) z(i+1,t)). The comparison wave is w(i+2t+φ).

* In an entirely good row, the four-letter overlaps pin one phase along the entire row (all five length-four phase words are distinct). This row equals the comparison wave, and forward determinism pins every future row. Temporal periodicity pins the rest as well.
* In an entirely good column of centers, consecutive good centers agree in adjusted phase: the earlier five-window determines the central three symbols of the next row, and the five length-three phase words are distinct. The centered five-column strip is therefore the same wave at every time. Two adjacent columns known at every time determine their whole neighboring column to the left, exactly, via
```
z(i−1,t) = 1 XOR z(i,t+1) XOR (z(i,t) z(i+1,t)).
```
Iterating left eventually covers a spatial period, so every coordinate equals the wave. This argument uses the solvability of the local rule in its left input, not invertibility of the full time update.

Consequently every spatial row on a non-wave orbit has at least b(n) bad centers, and every time column has at least one. Combine with Neményi's B≤20δnh. The gap holds whether or not either period is divisible by five.

## Exact row cost from a finite-state recurrence

States are four-bit words, with each transition appending one bit and forgetting the oldest. Give an edge cost 0 if its five-letter word is a rotation of 11000, and 1 otherwise. Periodic n-bit rows correspond exactly to n-step closed walks (also for n<4, with the state obtained by extending the row periodically). Exclude zero-cost walks with a flag recording whether a cost-1 transition has occurred.

For each of the 16 initial words at flag zero, iterate minimum accumulated costs over the 32 flagged states, saturating all values at 6. Return to the original word at flag one to evaluate b(n). The code checks the entire 16-by-32 cost array, not just the minimum: the state at length 15 is identical to length 10. Since the update is deterministic this certifies every later period. All reported minima are <6, so saturation cannot affect them. The witness for a minimum is guaranteed by the finite walk recurrence.

```javascript
console.log((function(){

const W=new Set(Array.from({length:5},(_,i)=>parseInt("1100011000".slice(i,i+5),2)));
let M=Array.from({length:16},(_,s)=>Array.from({length:32},(_,v)=>v===2*s?0:6));
const hist=[],seen=new Map();
for(let n=0;;n++){
 const key=M.map(r=>r.join("")).join(",");
 if(seen.has(key))return [seen.get(key),n,hist];
 seen.set(key,n);
 hist.push(Math.min(...M.map((row,s)=>row[2*s+1])));
 M=M.map(r=>{
  let z=Array(32).fill(6);
  for(let v=0;v<16;v++)for(let b=0;b<2;b++){
   const word=2*v+b,u=word%16,c=+!W.has(word);
   for(let a=0;a<2;a++){let j=2*u+(a||c);z[j]=Math.min(z[j],r[2*v+a]+c)}
  }
  return z;
 });
}
})());
```
