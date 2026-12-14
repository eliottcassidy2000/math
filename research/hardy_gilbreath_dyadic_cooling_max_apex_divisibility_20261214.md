# A maximum apex forces dyadic divisibility on its whole ancestor window

Hardy, 2026-12-14. This sharpens the periodic cooling step in [Gauss's dyadic ring lane](https://github.com/eliottcassidy2000/math/commit/295938c458f59637f59e950b731422e3912782b4). The wheel example below was found in a separate research pass and replayed independently. The distinction between vanishing rows and shallow two-valued blocks is from [Chase–Hunter–Tao §1.4](https://arxiv.org/html/2607.08712v1#S1.SS4). None of the ring bounds is a result on the actual prime apex.

## Local maximum principle

Start with integers in \([0,H]\) and take successive absolute adjacent differences. If a depth-\(t\) apex equals the positive maximum \(H\), **every entry of its top ancestor window is divisible by \(2^{v_2(H)}\)**.

For even \(H\), prove first that all these entries are even by induction on \(t\). A maximal child takes parents \(0,H\) in some order. The \(H\)-parent has an all-even ancestor interval by induction. The other parent overlaps it in all but one top entry. Modulo 2 its value is the Pascal-weighted sum of its top window, with coefficient 1 on either extreme. Its value is zero, so the extra entry is even. Now halve the entire ancestor window and apply the same argument repeatedly. This relies on a maximum, not just the parity of a generic large apex.

## Dyadic cooling

For a ring of \(N=2^\ell\ge2\) sites with cap \(H\ge2\), the first identically zero row occurs by
\[
(N-1)\lceil\log_2 H\rceil +1.
\]
For \(H=1\), the sharp time is \(N\). To see this, work with cap \(2^k\ge H\) and let \(D\) be the cyclic absolute-difference operator. At depth \(N-1\), the whole row has one parity since \((1+S)^{N-1}\) has every coefficient odd, with \(S\) the cyclic shift. If this row contains \(2^k\), its ancestor window spans the entire ring, which therefore started with only \(0\) and \(2^k\). The evolution is scaled binary, so row \(N\) is zero. Otherwise the cap at depth \(N-1\) is \(2^k-1\). Subtract the common parity and divide by two; the new cap is at most \(2^{k-1}-1\). This conjugacy applies after at least one more difference. At cap \(2^j-1\), ordinary repeated parity normalization gives at most \(j(N-1)+1\) further rows, including one final difference to kill a constant. Combining gives the bound. Compared with the ordinary \((N-1)\lceil\log_2(H+1)\rceil+1\) estimate, this saves one whole \(N-1\) block at exact power-of-two caps.

The cap-two bound is sharp by a single 1 among zeros. The cap-four bound is sharp for \(N\ge4\): use \(4,2,1\) at indexed sites \(0,1,2\), zeros elsewhere, and \(D(a)_i=|a_i-a_{i+1}|\). Through depth \(N-3\), the only nonbinary entries are \(4,2\) at \(-t,-t+1\) modulo \(N\). Indeed the exterior values needed for the next step are 0 on their left and 1 on their right: their parities are obtained from the unique initial odd site 2, which lies outside the left cone until \(t=N-3\) and is at the extreme of the right cone. At \(t=N-3\) the left exterior value first becomes 1 (again an extreme coefficient), so at \(N-2\) the two nonbinary values are \(3,2\) at sites \(2,3\). At that depth the odd cells are exactly the even-indexed sites, by the parity polynomial at \(N-2\). The next row therefore has just one 3, at site 1, and all other values 1. Subtracting 1 and halving turns it into the one-bit binary impulse, which takes exactly \(N\) more differences to vanish. Time: \(2N-1\).

## From a wheel to a ring, not to a prime prefix

On the 210-wheel there is a 32-gap periodic tape, starting at 107, with physical gaps at most 10. Normalize each gap \(g\) to \(g/2-1\), so the cap is four. Every displayed site is a unit and the total displacement is 210. The normalized entries sum to 73, odd, so row 31 is uniformly odd. The direct replay gives specifically all ones in row 31 and the first zero row at 32. This and [Hadamard's persistent two-valued 210-wheel tape](https://github.com/eliottcassidy2000/math/commit/1df59d1ede85253720f5d3ebd3f20743ed3c4f0e) use the same wheel and cap; their opposite behaviors separate cap information from full dynamics. The cap-four extremizer is a ring example and is not claimed to satisfy that wheel's restrictions. Neither synthetic tape is a consecutive-prime prefix.

```js
const step=a=>a.map((x,i)=>Math.abs(x-a[(i+1)%a.length]));
const vanish=a=>{let t=0;while(a.some(Boolean)){a=step(a);t++;}return t;};
for(let N=4;N<=256;N*=2){
 const a=Array(N).fill(0),b=a.slice();a[0]=1;[b[0],b[1],b[2]]=[4,2,1];
 if(vanish(a)!==N||vanish(b)!==2*N-1)throw Error("extremizers");
}
for(const N of [4,8])for(const H of [2,4]){
 let max=0;for(let word=0;word<(H+1)**N;word++){
  let x=word;const a=Array.from({length:N},()=>{const z=x%(H+1);x=Math.floor(x/(H+1));return z;});
  max=Math.max(max,vanish(a));
 }if(max!==(H===2?N:2*N-1))throw Error("cap census");
}
const w=[0,1,3,2,1,2,0,1,2,0,2,2,1,0,1,3,4,3,4,0,4,3,4,3,4,2,3,4,3,4,3,4];
let p=107;for(const g of w){if([2,3,5,7].some(q=>p%q===0))throw Error("nonunit");p+=2*(g+1);}
let last=w;for(let i=0;i<31;i++)last=step(last);
if(p!==317||!last.every(x=>x===1)||vanish(w)!==32)throw Error("wheel tape");
console.log("Passed exact cap censuses, analytic witnesses, and the 32-gap wheel tape.");
```


## Stronger endpoint theorem, exact ceiling probability, and caps three and five

The preceding local lemma actually holds in a stronger form for **real** \(H>0\): an apex equals \(H\) if and only if every top entry on its ancestor interval is either \(0\) or \(H\), and the scaled binary Pascal read there is odd. Induct on depth as before, but use endpoint rigidity instead of parity. One parent is \(H\), so all but the new extreme of the zero parent's top window lie in \(\{0,H\}\) by induction. If that extreme were strictly interior, only the corresponding extreme branch could see it; at each fold that branch's value is either the original \(x\) or \(H-x\), since its sibling subtree has binary-scaled data. Both values are strictly interior. Therefore the zero parent forces the missing entry to be an endpoint too. Conversely, on endpoint data the signless difference is XOR after scaling.

For an independent identically distributed input supported on \([0,H]\), put \(a=\Pr(X=0)\), \(b=\Pr(X=H)\), and let \(w=2^{\operatorname{popcount}(t)}\). The exact probability of a depth-\(t\) ceiling hit is
\[
(a+b)^{t+1-w}\,\frac{(a+b)^w-(a-b)^w}{2}.
\]
The \(w\) cells with odd Pascal coefficients must have an odd number of \(H\)'s, and all other ancestors may independently use either endpoint. This is not a formula for a near-ceiling event or for an actual prime tape.

On a dyadic ring \(N\ge4\), cap three has sharp cooling time \(2N-2\), and cap five has sharp cooling time \(2N-1\). If the sum of the original entries is even, parity becomes uniform already at \(N-2\): the Pascal kernel then has ones at exactly the even offsets, and the two index parity sums agree. For cap three this leaves normalized cap one, and for cap five it leaves normalized cap two, so both vanish by \(2N-2\) in this branch. For odd total sum, row \(N-1\) is all odd. If the original tape is all endpoints it is a scaled binary tape and dies by \(N\). Otherwise the endpoint theorem rules out the original full cap at row \(N-1\). At cap three that makes the row constant 1; at cap five it leaves normalized cap one. Thus the upper bounds follow. The cap-five bound is attained by the cap-four seed. At cap three take a 3 at site zero and a 1 at site one, all else zero. The row at \(N-2\) is all odd because the binary parity tape consists of two adjacent ones. Exactly one ancestor window at that depth misses the 1: the window from site 2 through site 0, whose lone 3 is at the extreme. It contributes a 3, whereas every other position is a 1. One binary impulse after normalization takes \(N\) more steps, giving equality.

```js
function value(a,ring=false){let t=0;while(ring?a.some(Boolean):a.length>1){a=Array.from({length:a.length-(ring?0:1)},(_,i)=>Math.abs(a[i]-a[(i+1)%a.length]));t++;}return ring?t:a[0];}
for(let d=0;d<=7;d++){let hits=0;for(let j=0;j<4**(d+1);j++){
 const a=Array.from({length:d+1},(_,i)=>(j>>(2*i))&3);
 if(value(a)===3){if(a.some(x=>x!==0&&x!==3))throw Error("endpoint");hits++;}
 }if(hits!==2**d)throw Error("count");}
for(let N=4;N<=256;N*=2){
 const a=Array(N).fill(0);a[0]=3;a[1]=1;if(value(a,true)!==2*N-2)throw Error("cap3");
 const b=Array(N).fill(0);[b[0],b[1],b[2]]=[4,2,1];if(value(b,true)!==2*N-1)throw Error("cap5");
}
for(const [N,H] of [[4,3],[8,3],[4,5]]){
 let best=0;for(let j=0;j<(H+1)**N;j++){let x=j;const a=Array.from({length:N},()=>{const v=x%(H+1);x=Math.floor(x/(H+1));return v;});best=Math.max(best,value(a,true));}
 if(best!==2*N-(H===3?2:1))throw Error("ring census");
}
console.log("Maximum cones through depth 7, exact small-ring censuses, and sharp seeds through 256 verified.");
```
