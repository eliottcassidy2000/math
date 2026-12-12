# Four-symbol Gilbreath strips: an exact orbit census and a unique longest transient

2026-12-12. This continues [the sharp transient and period theorem](https://github.com/eliottcassidy2000/math/blob/01db0756bc87c2015695f4cc7625cfa5f351c710/05-knowledge/results/euclid_gilbreath_quaternary_sharp_transient_and_period_20261212.md). All claims are for n-site tapes on {0,1,2,3}, with permanent zero at the right and update T(x)_i=|x_i−x_(i+1)|. They make no claim about prime rows.

**Periodic census.** There are exactly **3n·2^(n−1)+1 periodic states**. For a dyadic B, let a=min(n,B). The number fixed by T^B is
```
F(n,B) = a·2^a + 1 + sum_{r=0}^{a−1} 2^(r+min(B,n−1−r)).
```
The number of cycles of least period B>1 is (F(n,B)−F(n,B/2))/B, and for B=1 it is F(n,1). No other periods occur.

**Longest transient.** At every n≥2, exactly *one* tape takes 2n−2 steps to reach a cycle. It is the inverse-Pascal parity tape from the sharpness construction, encoded by 0 and 3 up to the final literal 1.

## 1. Three periodic families

Let q be the parity vector, r its rightmost odd index (−1 if absent), and j the rightmost literal 1 or 2 (if any), with zero-based indices. Parity evolves by D=I+S over F₂. If there is a j, then j is invariant: to its right the row stays in {0,3}, and the update of a 1 or 2 against a 0 or 3 is again a 1 or 2. In a periodic state the region through j is ternary: after j updates all corresponding original windows meet the nonextreme at j; use periodicity to deduce the same of the initial state.

* **Extreme.** Every all-{0,3} tape is periodic; division by 3 gives the binary clock. If its period divides B there are 2^a possibilities.
* **Mixed.** If j<r, there is exactly one periodic state for each parity word q and each such j. Existence: initialize q and j, allowing the deterministic evolution to settle, then wait for the original phase of q inside the cycle. To see uniqueness, compare two periodic states with the same q and j. They agree from j to the right: at j parity distinguishes 1 from 2, and to the right it distinguishes 0 from 3. The common value at j becomes 1, because the first odd site weakly to its right sends its first parity tap after exactly its distance. Once it is 1 the ternary reset propagates equality leftward, and periodicity gives equality of the original states. The least period is dyadic(r+1) by the period theorem, since the rightmost nonzero is r. This gives sum r·2^r over 0≤r<a, or (a−2)·2^a+2.
* **Binary head and even tail.** When r≤j, a periodic state has arbitrary 0/1 entries through r, then arbitrary 0/2 entries after r. If r=−1 this means just the even family. Indeed the ternary region sees a permanent 1 at r, which resets all sites at its left to binary once the erosion has run. Conversely these tapes stay in the stated family and their two binary projections (parity and divided even suffix) are both invertible clocks, so all are periodic. The pure even states contribute 2^a; for r≥0 the head has 2^r choices and the tail may have nonzero entries only through r+B, giving the displayed summand. This family overlaps the extreme family in exactly the zero tape and is disjoint from the mixed family.

Summing gives F. For B≥n the summand is 2^(n−1) for every r, producing the total. The three-family classification retains the position of the last nonextreme; the two period lengths themselves need not reveal it.

## 2. Invert the sharpness proof

Put j=n−1. The bound by the sum of the rightmost nonextreme and rightmost odd indices implies that for a 2j transient both indices are j, so the last symbol is 1. The entire row is ternary at time j, and thereafter any ternary window containing the permanent final 1 yields a binary output. By time 2j−1 every site except site zero is therefore binary. To still be off-cycle, site zero must be 2: if the whole tape were binary, it would already be on an invertible binary cycle.

The window at time j that yields this late 2 is the length-j prefix (positions 0 through j−1). Its values contain no 1, by the ternary reset. Its parity is zero and thus the full parity at time j is e_j. Inverting one step, the parity at time j−1 is all ones. All sites other than zero are already ternary then, so they are literally 1. Consequently at time j the row is zero except for the final 1 and possibly site zero. To retain a 2, site zero at time j−1 had to be 3 (otherwise subtracting its right neighbor 1 gives zero). By the 3-erosion lemma, its original length-j window contained only 0 and 3. The initial parity is uniquely D^(−j)e_j, and the restriction to 0/3 on the prefix plus last symbol 1 fixes every input symbol. Existence is the sharpness construction. At width one all four tapes are already fixed.

## Replay

The verification below checks all 87,380 tapes through width eight. Periodic state totals are 4, 13, 37, 97, 241, 577, 1345, 3073.
```js
const assert=(v)=>{if(!v)throw Error("check failed")};
const T=(k,n)=>{
  let v=0;
  for(let i=0;i<n;i++)
    v|=Math.abs(((k>>(2*i))&3)-((k>>(2*i+2))&3))<<(2*i);
  return v;
};
function fixed(n,B){
  const a=Math.min(n,B);
  let f=a*2**a+1;
  for(let r=0;r<a;r++)f+=2**(r+Math.min(B,n-1-r));
  return f;
}
let checked=0, totals=[];
for(let n=1;n<=8;n++){
  let B=1;while(B<n)B*=2;
  const hist=Array(B+1).fill(0),maxima=[];
  for(let x=0;x<4**n;x++){
    let y=x;
    for(let i=0;i<B;i++){
      y=T(y,n);if(y===x)hist[i+1]++;
    }
    let t=0,z=x;
    while(y!==z){y=T(y,n);z=T(z,n);t++;}
    assert(t<=2*n-2);
    if(t===2*n-2)maxima.push(x);
    checked++;
  }
  for(let b=1;b<=B;b*=2)assert(hist[b]===fixed(n,b));
  assert(hist[B]===3*n*2**(n-1)+1);
  assert(maxima.length===(n===1?4:1));
  totals.push(hist[B]);
}

console.log({checked,totals});
```
