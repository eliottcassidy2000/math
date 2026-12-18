# Sixty-three named isolated marks recover the optimal ten-cube board

The [eighty-center optimum is one isometry class](https://github.com/eliottcassidy2000/math/blob/2193413710014f91d2538ab2ea3ea871a89ebfc8/research/weil-split-witt-ten-cube-optimal-contact-orbit.md). Let U be that board and I its 64 isolated points. For x outside U, count the marks in I at distance at most two from x. The exact histogram is

```
number of marked blockers   2    3    4    5
outside addresses          96  256  400  192
```

For any supplied subset J of **63** of the 64 marks, define the distance-only readout
```
    J union {x : d(x,J) >= 3}.
```
It gives exactly U. Each outside address has at least two blockers, so at least one survives; every address of U either is read explicitly or is at distance at least three from the marked words. Thus one missing named mark can be corrected even without checking the contact matching or consulting the Best code table at decoding time. The minimum of two is sharp **for this filter**: outside address 25 has just the blockers 13 and 280; dropping both admits 25. This does not show that a different legal 80-center board realizes that ambiguity.

In particular the isolated set I alone determines its full board, another form of the unique-parent phenomenon in the [deletion-deck classification](https://github.com/eliottcassidy2000/math/blob/143d09d637470b0ce074f53f79b1b92c45b03f46/research/weil-ten-cube-optimal-deletion-deck-unique-completion.md). That classification gives exactly 18 of the 562 ordinary 72-code classes as saturating descendants; the mark-only filter instead works with some centers omitted from the input entirely. The comparison is local to the ten-cube, not a Frobenius or local-to-global gluing theorem.

```js
const A=[0,63,85,90,99,142,147,184,201,228,267,278,293,332,377,413,418,455,464,510,519,537,554,621,624,673,694,706,732,763,819,828,833,863,870,900,922,943,1000,1013],p=[8,0,3,6,1,5,7,2,4,9],t=847;
const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
const B=A.map(x=>p.reduce((y,j,i)=>y|((x>>i&1)<<j),0)^t);
const U=new Set([...A,...B]),contacts=new Set();
for(const a of A)for(const b of B)if(pc(a^b)===1){contacts.add(a);contacts.add(b);}
const I=[...U].filter(x=>!contacts.has(x)),h=[0,0,0,0,0,0];
if(U.size!==80||I.length!==64)throw Error("board");
for(let x=0;x<1024;x++)if(!U.has(x))h[I.filter(y=>pc(x^y)<=2).length]++;
if(h.join(",")!=="0,0,96,256,400,192")throw Error("blockers");
if(I.filter(y=>pc(25^y)<=2).sort((a,b)=>a-b).join(",")!=="13,280")throw Error("sharpness");
```
