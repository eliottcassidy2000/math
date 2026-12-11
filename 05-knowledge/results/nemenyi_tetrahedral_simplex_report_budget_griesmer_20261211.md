# The exact simplex report budget on three- and four-coordinate contact spaces

**Proved in the separated-report model.** On a binary simplex support of rank r=3 or 4, the least number of fixed reports (repetitions allowed) for report distance d is

    G_r(d)=∑_(i=0)^(r−1) ceil(d/2^i).

This is the classical binary code length bound, now attained by concrete physical contact pairs in this model. The dimension-five case already breaks the rule: distance three needs 9 reports rather than 8, and distance four needs 10 rather than 9. For every rank r there is an exact distance-three and distance-four formula below. This extends the [three-palette parity obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797017347732439), but does not imply nonadaptive or adaptive bounds for contact models whose reports do not separate the palette bits.

## Convert contacts back to code columns

Take one binary palette for each nonzero s∈F₂^r. Physical contacts are indexed by `x∈F₂^r`: the slot at palette s is the bit x·s. A report using a contact pair x,y reveals the relative-order bits in its nonmatching palettes, as in the separated quadratic read. Thus its mask is exactly `{s:(x+y)·s=1}`. Every nonzero mask label l=x+y is available by taking the marked pair 0,l; a repeated pair gives one more report subject to the same mask.

For two assignments of all the unknown palette orders, a report differs iff its mask meets the set of changed palettes. The worst distance is therefore the minimum number of reports containing any single palette: this gives an upper bound on distance by flipping a singleton, and a lower bound since every nonempty changed set contains a singleton. With column labels l₁,…,l_m, the singleton distances are exactly the nonzero weights of the binary linear code

    s → (s·l₁, …, s·l_m).

Positive distance makes it injective. Conversely any binary linear code of dimension r yields a report bank via its generator columns, after dropping any all-zero columns. The right combinatorial object is thus the set of differences of allowed contacts, not the fractional cover by physical contacts. This identification uses report Hamming distance, so a report that changes in multiple palettes still counts once.

The lower bound is [Griesmer's bound](https://doi.org/10.1147/rd.45.0532). A short elementary proof: choose a minimum-weight codeword c of weight d₀≥d and puncture all its support. The kernel is exactly the line of c: a different nonzero word supported there and its sum with c would have smaller weight. For a nonzero projected word, of the two lifts x and x+c, one has weight at most floor(d₀/2) on the removed support. Hence the residual distance is at least ceil(d₀/2). Induction on dimension gives the bound.

## Optimal nested banks from small seeds plus full simplex blocks

One full simplex block (every nonzero column once) has length 2^r−1 and adds exactly 2^(r−1) to every singleton distance. The Griesmer sum increases by exactly 2^r−1 when d increases by 2^(r−1). It therefore suffices to handle just the remainders.

For r=3 the remainder cases 1,2,3 use respectively the three basis columns, those columns plus their sum, and a full simplex with one deletion. The orders of their lengths are 3,4,6 and equal the respective lower bounds.

For r=4, remainders 1 and 2 use basis columns and then their sum. A rank-four distance-three seed comes from the kernel of the 3-by-7 array whose columns are all seven nonzero triples: the parity checks exclude weight one and two, and the kernel has dimension four. Append the parity bit for distance four. For 5 remove from the rank-four simplex a line of three columns `u,v,u+v`, plus any fourth column outside that line. A linear evaluation can meet the line in at most two columns, so the distance drops by at most three. For 6 remove only the line; for 7 remove a single column. These seeds have the optimal lengths 4,5,7,8,11,12,14. Concatenation here means adjoining more fixed reports, not assuming independence of palette masks.

At exact equality in the average-incidence lower bound m·2^(r−1)=(2^r−1)d, every palette must have degree exactly d. For r≥2 the incidence array B between nonzero s and l has `B B^T=2^(r−2)(I+J)`: two distinct rows have overlap 2^(r−2), and each has weight 2^(r−1). It is invertible, so the multiplicity of each column must be the same, namely d/2^(r−1). This shows precisely when uniform replication is forced, as opposed to the shorter remainder banks needing a particular set of deleted columns.

## Distance three and four at arbitrary rank

Let t be the least integer with `r+t≤2^t−1`. A length-m, dimension-r code with distance three has a parity-check array of rank m−r: its columns must be distinct and nonzero (otherwise there is a word of weight one or two), giving the inequality. Conversely pick r+t distinct nonzero t-bit columns containing the t coordinate vectors. Their kernel has exactly dimension r and distance at least three, giving the exact length r+t. Appending overall parity gives distance four with one more report; puncturing any one report in a distance-four code gives a distance-three code of the same dimension, so this is also exact. At r=5 the smallest t is 4. This proves the 9 and 10 report costs rather than treating the apparent Griesmer gap as merely a failure of one construction.

## Replay

9,704 exact singleton checks verify the report banks for r=3,4 through distance 256 and for distance 3 and 4 up to rank ten.

```js
function parity(x){let r=0;while(x){r^=1;x&=x-1}return r}
function makeH(r){
 let s=1;while(r+s>2**s-1)s++;
 const n=r+s,H=Array.from({length:n},(_,i)=>i+1);
 const free=H.filter(j=>(j&(j-1))!==0);
 const rows=free.map(j=>{let x=1<<(j-1);for(let k=0;k<s;k++)
  if(j&(1<<k))x^=1<<((1<<k)-1);return x});
 const cols=H.map((_,i)=>rows.reduce((v,x,k)=>v|(((x>>i)&1)<<k),0));
 return cols;
}
function data(r,d){
 const basis=Array.from({length:r},(_,i)=>1<<i);
 const Q=1<<(r-1),S=Array.from({length:2*Q-1},(_,i)=>i+1),k=d%Q;
 let x=[];
 if(k===1)x=basis;
 if(k===2)x=[...basis,2*Q-1];
 if(k===3)x=r===3?S.filter(j=>j!==1):makeH(r);
 if(k===4){x=makeH(r);x.push(x.reduce((a,b)=>a^b,0))}
 if(k===5)x=S.filter(j=>![1,2,3,4].includes(j));
 if(k===6)x=S.filter(j=>![1,2,3].includes(j));
 if(k===7)x=S.filter(j=>j!==1);
 return [...Array.from({length:Math.floor(d/Q)},()=>S).flat(),...x];
}
let tests=0;
function verify(r,C,d){
 if(C.some(x=>x<=0||x>=2**r))throw Error("invalid report");
 for(let s=1;s<2**r;s++){
  if(C.reduce((x,l)=>x+parity(l&s),0)<d)throw Error([r,d,s]);
  tests++;
 }
}
for(let r of [3,4])for(let d=1;d<=256;d++){
 const C=data(r,d),L=Array.from({length:r},(_,i)=>Math.ceil(d/2**i)).reduce((a,b)=>a+b);
 if(C.length!==L)throw Error("length");
 verify(r,C,d);
}
for(let r=1;r<=10;r++){
 const C=makeH(r);verify(r,C,3);
 verify(r,[...C,C.reduce((a,b)=>a^b,0)],4);
}
console.log({tests});
```
