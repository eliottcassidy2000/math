# Universal cycle switches at a marked bank

Euler's [cut switch bank](https://github.com/eliottcassidy2000/abstract-structures/commit/fe8d5f5c65e935f0b4f46199acd44f290937a694) closes any *named* cyclic block order with one switch on a named closing seam. Here the cyclic order is not known when the hardware (switch masks) is chosen. We demand an exact addressed bank: every assignment of the required directions along every Hamilton cycle is realized equally often. This is not a count or conjecture about the full unmarked Hamiltonian spectrum.

## Anchored switch bank: exact orthogonality
     
Use all r-bank cut switches, with anchor 0. Multiply the bank by m supplemental masks, a multiset, each allowed to reverse only seams 0i. Write the supplemental switch row as w=(w_1,…,w_{r−1}). On any proposed cyclic order, let i and j be the two neighbors of 0. All non-anchor switches in the cut bank contribute zero around the cycle; the supplemental row supplies exactly w_i+w_j mod 2. Once that parity is supplied, there is exactly one cut correction with marked potential zero at 0 (solve along the path after deleting one cycle edge). Thus universal exact balance holds iff every pair of columns of the m×(r−1) bit table differs in exactly m/2 rows, equivalently their ±1 sign columns are orthogonal.

Consequences:
- m≥r−1. If r−1≥3, m is divisible by 4: row-normalize one column to +1; the next two balanced orthogonal columns then occupy each of their four joint signs equally often.
- An r−1 square Hadamard matrix gives equality, and equality implies such a matrix. Hence the [Hadamard existence conjecture](https://conjectures.io/problems/hadamard-hadamardconjecture) is equivalent to sharp anchored repair for every r≡1 (mod 4), r≥5. This is a reformulation, not a solution.
- For m=2^k use rows x in F₂^k and distinct labels a_i, letting w_i=a_i·x. Each nonzero difference of column labels then gives half the rows. This attains the next-power-of-two upper bound. All bankwise symmetries still preserve each switch.

For an additive p-color palette with endpoint reversal negation, use translations of the color on each oriented seam and negate the translation on its reverse. Replace cuts by differences of potentials over F_p. A supplemented star row contributes w_i−w_j to a directed cycle. The balanced criterion is precisely that each difference of distinct columns is uniform in F_p. Applying a nontrivial additive character to all column entries again gives orthogonal columns over C, so m≥r−1 and p|m. The rows w_i=a_i·x over F_p^k supply m=p^k, allowing any r−1≤p^k. This is an exact marked palette transfer, not an ordinary tournament count at p>2.

## Unrestricted switches: odd r is different, and six is sharp
     
When supplemental masks can flip arbitrary bank pairs, the all-edge mask contributes r mod 2 on every Hamilton cycle. For odd r, identity and this global mask balance all cycles with m=2. For even r≥4 no edge mask has odd parity on every Hamilton cycle. Indeed, if all Hamilton cycles had equal parity, a two-edge splice (2-opt) would force zero parity on every 4-cycle: place the two removed edges on a Hamilton order with the chosen endpoints in suitable cyclic order, and reconnect by the opposite matching. Gauge the edges incident with anchor 0 to zero by a cut, which changes no cycle parity. The 4-cycles through 0 force all the remaining edges to have the same value, so the r−2 non-anchor edges of a Hamilton cycle sum to zero when r is even. This also shows m must be divisible by 4 in any balanced bank for even r: if m/2 were odd, the XOR of all masks would have parity one on every cycle.

At r=4 the anchored construction reaches m=4. At r=6 the unrestricted optimum is m=8, attained by the Walsh star. A four-mask bank could be translated so its first mask is zero. For every cycle the other three parities would have weight two, hence the first two of them could never both vanish. The following complete finite test shows that *every* pair of masks on K6 has a common zero-parity Hamilton cycle. It gauges away the edges at 0 and considers all 1024 masks on the remaining ten edges and all 60 unoriented Hamilton cycles. This certificate is not extrapolated to larger even boards.

```js
const n=6,E=Array.from({length:n},()=>Array(n).fill(0));
let k=0;for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)E[i][j]=E[j][i]=1<<k++;
const C=[];
function gen(a,seen,cycle) {
  if(a.length===n-1){if(a[0]<a.at(-1))C.push(cycle);return}
  for(let v=1;v<n;v++)if(!(seen>>v&1))gen([...a,v],seen|1<<v,cycle^E[a.at(-1)??0][v]);
}
gen([],0,0);
const parity=x=>{x^=x>>8;x^=x>>4;return (0x6996>>(x&15))&1};
const Z=Array.from({length:1<<k},(_,w)=>C.reduce((z,c,j)=>parity(c&w)?z:z|1n<<BigInt(j),0n));
if(k!==10 || C.length!==60 || Z.some((z,i)=>Z.slice(0,i+1).some(y=>!(z&y))))throw Error('counterexample');
```
     
For a picture based on single-edge hardware instead: if the operator may choose one flipped seam after seeing the requested cycle, the smallest universal collection of allowed seams has r−2 edges. A star with r−2 spokes hits every Hamilton cycle (leave the anchor degree one in the complement). Deleting ≤r−3 edges leaves any nonadjacent pair with degree sum ≥r: the missing edge at that pair is double-counted, so combined degree loss is at most r−2. Ore's Hamiltonicity criterion therefore gives a cycle avoiding all the deleted seams. This is an adaptive covering statement, not the fixed-bank balance criterion above.
