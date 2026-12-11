# The backward Rule 30 seed has a spatial clock three times dyadic

**PROVED.** Let F be the triangular moving-frame Rule 30 map on
one-sided virtual coordinates i≥0, with coordinates below zero
fixed zero, and let e=(1,0,0,…) be the single seed. For every
k≥2 the virtual backward row F^(−k)e is eventually periodic in
the **address** i, with exact least tail period

    p_k = 3·2^(m_k),     m_(k+1)−m_k ∈ {0,1}.

The period at k=2 is 3. The backward rows are virtual snapshots
of the delayed tournament’s marked diagonal clocks: coordinate i
at time −k is the value at time −k modulo its pure forward
temporal period. This is not a claim that physical reverse Rule 30
on the full line is unique. It gives an odd factor in the address
direction even though every forward-time marked prefix clock
has dyadic period.

## Four states; a zero destroys the third state

Write y=Fx. The inverse solves x_i=y_i XOR (x_(i−1) OR x_(i−2))
in increasing i. Remember the last two solved bits (a,b) and
process one letter y. The transition is

    f_y(a,b) = (b, y XOR (a OR b)).

The image of f_0 is {00,01,11}. Both f_0 and f_1 identify
01 and 11. Therefore a zero followed by *either* symbol
makes the two-letter return have image of size at most two.
On an eventually periodic input of least tail period p≥2
that contains a zero, shift the cut so the period word begins
with a zero, then take the return map on the four states over one
lap. It has rank at most two. Its orbit becomes periodic with
period one or two, so the inverse output has tail period
dividing 2p. Its least period must also be a multiple of p:
applying the translation-invariant forward local rule to a
periodic output tail preserves that period on the input tail.
Thus the new least period is exactly p or 2p. The same rank-two
argument gives an optional preperiod bound: if the input tail
starts at address a, an eligible phase starts before a+p,
and at most two laps are needed to enter the state cycle,
so the output is periodic by a+3p.

For the seed, F^(−1)e is all ones, the precise phase Euclid
used in the [two-vertex relay proof](https://github.com/eliottcassidy2000/math/commit/af2b0b1fec77ce91c849330d08d59df9bce229cb).
Under f_1 the states 00,01,10 form a 3-cycle, so
F^(−2)e=(100)^∞. Every inverse after this has nonconstant tail
because its period is a multiple of the previous one. Induction
now applies the rank-two return at every later step. The same
argument shows that the vector of any initial stack of k
negative-time rows has exact common spatial tail period p_k:
every earlier tail period divides it and the last row attains it.

## Exact replay and what the odd factor does not show

Represent an entire row by a finite head and a cyclic tail. Return
states are tracked until their first repeat, then periods and
heads are minimized exactly. This proves, for example, that the
least tail period is 48 at every k=66,…,1024; the 1024th minimal
head length is 5,188. There are 5,308,642 forward reconstruction
checks, including enough of each periodic tail to check a whole
common cycle. This is not a proof that period 48 persists or that
the sequence of spatial periods is unbounded. Computing just a
long prefix and guessing a tail would not establish these plateaus.

[Wolfram’s original finite-language construction, §2](https://content.wolfram.com/sw-publications/2020/07/computation-theory-cellular-automata.pdf#page=10)
uses two overlapping bits as states when representing a local
rule’s image. Here the same amount of memory instead computes
its triangular inverse on a *periodic drive*, and one zero
shrinks the image of the return. [S135](../../00-navigation/S135.md)
keeps the actual state translation separate from the arithmetic
clock, as needed here: the forward-time dyadic period and the
backward snapshot’s spatial period are different operations.
An exact next test is whether the two-state return eventually
swaps again after the long period-48 plateau. The result does
not settle whether the far tail has directed diameter two,
since identifying two clocks requires every time, not just a
fixed finite stack of backward snapshots.

```js
function inv(head,cyc){
 const h=[];let a=0,b=0;
 const step=y=>{const x=y^(a|b);a=b;b=x;return x;};
 for(const y of head)h.push(step(y));
 const seen=new Map(),v=[];let R,pre;
 for(let q=0;;q++){
  const s=2*a+b;if(seen.has(s)){pre=seen.get(s);R=v.slice(pre*cyc.length);break;}
  seen.set(s,q);for(const y of cyc)v.push(step(y));
 }
 h.push(...v.slice(0,pre*cyc.length));
 for(let d=1;d<=R.length;d++)if(R.length%d===0&&R.every((x,j)=>x===R[j%d])){R=R.slice(0,d);break;}
 let rot=0;
 while(h.length&&h.at(-1)===R[(rot+R.length-1)%R.length]){
  h.pop();rot=(rot+R.length-1)%R.length;
 }
 R=R.slice(rot).concat(R.slice(0,rot));
 return [h,R];
}
const read=(h,c,i)=>i<0?0:i<h.length?h[i]:c[(i-h.length)%c.length];
let h=[1],c=[0],rise=[],checks=0;
for(let k=1;k<=1024;k++){
 const [d,e]=inv(h,c);
 for(let j=0;j<d.length+h.length+3*Math.max(c.length,e.length)+8;j++){
  const back=read(d,e,j)^ (read(d,e,j-1)|read(d,e,j-2));
  if(back!==read(h,c,j))throw Error("forward reconstruction");checks++;
 }
 if(e.length!==c.length){
  if(k===2?e.length!==3:(k<3||e.length!==2*c.length))throw Error("period multiplier");
  rise.push([k,e.length,d.length]);
 }
 [h,c]=[d,e];
}
console.log({rise,checks,last:[h.length,c.length]});
```
