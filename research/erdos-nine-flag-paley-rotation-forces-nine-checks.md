# The nine-flag Paley bank needs nine checks if its physical rotation is kept

**PROVED** for the explicit eighteen-state bank and independently faulty reports. Two unknown wrong reports can be corrected in the full bank with three extra fair XORs, and with four after puncturing the isolated column, [without a covariance constraint](https://github.com/eliottcassidy2000/math/blob/11e59bdfdd51ef6be20d99a8ae69f19ec9f15140/research/project-zeros-nine-flag-fair-xor-two-error-frontier.md). If the physical nine-cycle must permute the check addresses, the sharp number is instead **nine**, both before and after that puncture. This lower bound holds for arbitrary Boolean checks, even unfair ones. The upper bound uses fair single-coordinate XORs.

## A subgroup witness, not a count of fair functions

In the [Paley construction](https://github.com/eliottcassidy2000/math/blob/6e5a569ba24544c2f4ef7acbc9bbaa3a990b3ba5/research/project-zeros-nine-flag-signed-cycle-and-puncture-law.md), the ten columns are 0 and the nine nonsquares mod 19. Multiplication by 5 is a square, has order nine, and preserves the construction under simultaneous permutation of row and column indices; it follows the directed agreement cycle. Let g act on rows this way. A covariant bank assigns a binary check word to each true row and intertwines g with a permutation of its physical check addresses.

With fewer than nine addresses the C9-action can have orbits only of lengths one and three. Therefore g³ fixes every check address; any row and its g³ translate have identical check words. In the original archive's column order the row with bitmask 570 has g³ translate 812, with XOR 278 of weight four. Neither uses the isolated bit in the difference, so that same pair is one error-shortfall witness in both banks: every covariant bank with fewer than nine checks still has distance at most four. In fact the nine nonzero square-index rows each have distance four to their own g³ translates, whereas all nine nonsquare-index rows have distance six to theirs. These are different named row orbits, not just different classes of fair masks.

For the converse, reread each of the nine cycling coordinates through an independently faulty check. This is fair and covariant. The punctured distance was at least three, so the new distance is ≥6 punctured and ≥7 full (these distances are attained). The result does not apply to one shared fault that corrupts both copies.

## Exact certificate and reuse

In general, let g have order p^a on the rows, with p prime. Extra check banks on fewer than p^a physical addresses factor through the quotient killing g^(p^(a−1)). Any pair in the same orbit of that subgroup gets no extra separation. This is the next rung of the [fivefold address obstruction](https://github.com/eliottcassidy2000/math/blob/94c3c98ce52b582c42ea426548407253fd468e94/research/erdos-petersen-five-flag-one-error-nonlinear-versus-xor.md), but the order-three subgroup test is essential: order-three address orbits are allowed at widths three through eight. This is an observable-read obstruction, not a no-go for arithmetic descent.

```js
const qr=new Set(Array.from({length:18},(_,i)=>(i+1)**2%19));
const C=Array.from({length:19},(_,i)=>i).filter(i=>!qr.has(i));
const X=Array.from({length:18},(_,i)=>C.reduce((x,c,j)=>
  x | ((qr.has((19+c-(i+1))%19)?1:0)<<j),0));
const p=C.map(c=>C.indexOf(5*c%19));
const g=x=>p.reduce((y,j,i)=>y|((x>>i&1)<<j),0);
const w=x=>x?1+w(x&(x-1)):0;
if(X.some(x=>!X.includes(g(x)))||g(g(g(570)))!==812||(570^812)!==278)
  throw Error("symmetry/witness");
if(X.some((x,i)=>w(x^g(g(g(x))))!==(qr.has(i+1)?4:6)))
  throw Error("orbit split");
let f=100,h=100;
for(let i=0;i<X.length;i++)for(let j=0;j<i;j++){
  const z=X[i]^X[j], a=w(z), b=w(z&1022);
  f=Math.min(f,a+b); h=Math.min(h,2*b);
}
if(f!==7||h!==6)throw Error([f,h]);
```
