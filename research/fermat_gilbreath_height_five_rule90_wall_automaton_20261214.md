# A two-label Rule 90 screen for height-five wall origins

**Actual-prime exclusions:** no orange cell at the prime-3 half-gap wall comes from a top gap <=4. For a possible height-five source, the first two folds are forced to pay 1,1. After those two exact rows, parity gives a complete test for whether a *relaxed* route could survive. On 16,382 eligible prefixes the screen excludes 15,155 height-five candidates but leaves 1,227; those are unexcluded by this information, not actual orange wall cells. Gilbreath remains open.

Start with [Euler's ordered residue-rise budget](https://github.com/eliottcassidy2000/abstract-structures/blob/d326a42a28101cfa687ecb8b177b8125ced825f2/cards/marked-ray-escape/gilbreath-boundary-residue-rise-budget.md), Cauchy's height-three wall argument, and [Euclid's independent height-four extinction and height-five birth classification](https://github.com/eliottcassidy2000/math/blob/0d299f1b83b236449e9f91cf680c8d4c4f7c5717/research/gilbreath_height_four_prime_wheel_extinction_20261214.md). This note adds the full tagged automaton, its prime replay, and a general mod-six lower toll table.

## What the top prime wheel forces

If adjacent half-gaps are equal and nonzero modulo 3, the three indicated primes occupy all three residue classes modulo 3. This is impossible above 3. In the actual tape the only exceptional pair is (1,1) at the start (3,5,7), and the next gap is 2. This check uses even physical prime steps 2g, not a hypothetical modulo-3 random model.

On a forward larger-parent route from a seed g to a hot (height >=2) cell, the seed minus the current height is the sum of the sibling heights. Its first charge is positive. Moreover, if the parity of the bottom pair agrees and every later sibling bit is zero, the entire supporting top interval has that common parity: enlarging the interval by one site with a skipped sibling of parity zero forces that site by its endpoint coefficient 1 in Pascal XOR. At the prime-3 wall, every top prefix of length >=3 begins (1,1,2), so such a constant top parity is impossible. Equivalently the character (-1/p) on the actual top primes cannot alternate forever along that prefix or stay fixed.

- g=2 cannot survive the first charge. g=3 must pay 1, then skip only zeros; the first pair is odd and the wall contains 2. g=4 cannot pay 1 by the mod-3 test, so must pay 2 and then only zeros. Its pair is even, impossible at the wall. Euclid proves more for g=4: the next zero would require adjacent (4,4) or (2,2), both forbidden, so no such origin anywhere survives depth two. At depths zero and one the actual wall values are 1 and 0.
- For any seed g>=3 feeding a hot actual wall at depth >=2, a general toll lower bound by g mod 6 is (1,2,2,2,3,2). If g is odd, cost 1 would be an odd bottom pair and no later charge, contradicted by the mixed prefix. If g=4 mod 6, cost 1 is forbidden mod 3; cost 2 would require the single first charge 2 (a first charge 1 was excluded) and then only zeros, contradicting the even bottom pair. If g=2 mod 6 and cost 1 were possible, the second skipped sibling would have to be zero next to a (g,1) pair; that duplicates g or 1. Both same-residue pairs are forbidden except the initial (1,1), whose next gap 2 is too small to be a hot origin. If the target parity differs from the parity of g minus the listed bound, round the minimum up by one, because total cost is g minus the target height. These are lower certificates only.
- For g=5 specifically, first charge 2 is forbidden mod 3, and first charge 3 leaves only zero future tolls with an odd bottom pair. The first charge must be 1. The second must be positive: a zero would require (5,5) or (1,1), the latter not next to a 5 at the actual wall. A second charge 2 would leave only zeros with all skipped sibling parities except the first equal to zero, still forcing all top gaps odd. Therefore the first two charges are (1,1). The three top gaps at birth, up to reversal, are exactly (4,5,1), (6,5,1), (5,1,2). The actual consecutive blocks (401,409,419,421), (619,631,641,643), (181,191,193,197) realize them. A valid depth-two cell has height 3.

## Seed at row two and propagate one marked bit

Give a cell the pair (q,z): q is its genuine Rule 90 parity, and z is whether a named path from one of the birth motifs could retain height >=2 when only parity of skipped siblings is charged after row two. At row two mark the three motifs and their reversals. Their initial residual is 3 (odd). Thereafter a marked odd cell has residual 3; a marked even cell has residual 2. The only additional allowed positive charge is one odd sibling, reducing 3 to 2. A marked even cell can only pay an even parity bit (zero in this relaxation). Therefore

    q' = q_L XOR q_R.
    z' = z_L OR z_R             if q_L=q_R;
         z of the odd parent   if q_L≠q_R.

In the equal cases, 00 gives a free continuation and 11 spends the one parity unit. In the unequal case choosing the even parent would drop its budget below 2. This is exact for the stated relaxation in both directions. It is not a claim that an even sibling is physically zero or an odd sibling physically 1.

This both connects to and sharpens the positional read: an odd target names a unique backward odd path to row two. At an even target, let r be the last odd normalized wall bit through the target, if there is one at row >=2. The wall from r+1 to the target is all even, so the entire appropriate row-(r+1) base is even by inverse Pascal. The row-r base is then all odd (its differences all vanish mod 2 and its leftmost bit is odd). The single extra odd charge must occur leaving this row r. The OR clauses retain which of those options actually sees a marked birth, rather than selecting an arbitrary path by its parity alone.

## Prime replay and why it stops

First 16,384 half-gaps through 180,533: 354 marked row-two births. Of the 8,206 even wall addresses at depths >=2 the screen leaves 645; of the 8,176 odd addresses it leaves 582. Total 1,227 survive and 15,155 are excluded. The first surviving parity candidates are depths 133 and 232, respectively; the last in this finite window are depths 11,647 and 11,642. No claim is made beyond the scanned endpoints.

There are actual deep *interior* height-five births, so passing an arithmetic local sieve does not establish a wall counterexample. On consecutive primes from 21,529 through 21,673, the half-gap word
`14,1,2,3,4,5,1,5,1,5,1,2,15,1,6,6`
has a height-two apex with the unique height-five origin (index 5, zero-based); its only nonzero sibling charges are 1 at steps 1, 2, and 12. This agrees with Euclid's larger independent census. The surviving parity candidates at the actual wall must still be charged for positive even siblings, or for odd siblings above 1.

```js
function scan(n=16384,lim=200000) {
const s=new Uint8Array(lim+1),p=[];
for(let i=2;i*i<=lim;i++)if(!s[i])for(let j=i*i;j<=lim;j+=i)s[j]=1;
for(let i=3;i<=lim&&p.length<=n;i+=2)if(!s[i])p.push(i);
if(p.length!==n+1)throw "small sieve";
const g=Int32Array.from(p.slice(1),(x,i)=>(x-p[i])/2);
const q=new Uint8Array(n-2),z=new Uint8Array(n-2);
let seeds=0,eligible=[0,0],accepted=[0,0],last=[null,null],first=[null,null];
function word(x,y,z){return (x===5&&y===1&&z===2)||((x===4||x===6)&&y===5&&z===1);}
for(let i=0;i<n-2;i++){
 const x=g[i],y=g[i+1],v=g[i+2];
 q[i]=(x^v)&1;z[i]=Number(word(x,y,v)||word(v,y,x));seeds+=z[i];
 if(z[i]&&!q[i])throw "non-odd seed";
}
for(let d=2;d<n;d++){
 const a=q[0];eligible[a]++;
 if(z[0]){accepted[a]++;last[a]=[d,p[d+1]];if(!first[a])first[a]=[d,p[d+1]];}
 for(let i=0;i<n-d-1;i++){
    const u=q[i],v=q[i+1];
    z[i]=u===v?(z[i]|z[i+1]):(u?z[i]:z[i+1]);
    q[i]=u^v;
 }
}
return {n,lastPrime:p[n],seeds,eligible,accepted,first,last};
}
console.log(scan());
```
