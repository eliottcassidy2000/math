# A two-gap edit erased by the wheel, XOR, and later rows changes the prime-2 first hit

## Exact bounded model

Use the actual prime prefix 2,3,5,7,11,13,17,19,23. After 23 repeat the 256-gap word from [the 10/14 extension](https://github.com/eliottcassidy2000/math/blob/888e3c0f9e7709f8951bcd6b026e085d2dcaa026/research/gilbreath-wheel-minimal-gap-extensions-14-24-and-permanent-reset.md). We use only its verified two-letter extension, not the superseded 24 claim ([correct single-letter threshold 30](https://github.com/eliottcassidy2000/math/blob/5bd9917174365a8d6f59271a67b275dd078c985a/research/littlewood-gilbreath-wheel-single-added-gap-30-not-24.md)). Its first pair is (6,12), with values 23,29,41. Replace it once, at the entrance, by (14,4), giving 23,37,41 and the **same exact infinite continuation after 41**.

Both tapes have all their gaps at most 14. After 23 all their positions are units on the 3·5·7·11 wheel. The local endpoints 29,37,41 are themselves prime. All top positions are congruent coordinatewise modulo 8 (the only change in a position is at 29→37). The parity arrays of the half-gap interior are therefore identical at every depth by XOR. So are the unnormalized parity arrays. Nevertheless their leading columns differ: the reference has a 1 at every positive depth; the edit has 5 and 3 at depths 9 and 10, then returns to 1. The **entire integer arrays agree from depth 13 onward**. Thus neither a common future tail nor even a subsequent common exact row certifies that a first crossing never happened.

The gap cap 14 is sharp for this marked **two-entry** question: same exact starting prefix through 23, two different midpoints congruent mod 8, a common endpoint, and one tape still clean at both new depths. If all four positive even gaps are ≤14, the smaller first gap is 2,4,or 6. The first two give 25 and 27, which the wheel rejects. Thus the first gaps have to be 6 and 14. For a common endpoint the smaller-first-gap branch must then use 10,12,or 14 for its second gap. Endpoints 39,41,43 result. The wheel rejects 39; at 43 the smaller branch also fails (height 3 at depth 10). This leaves only 41. The strongest conclusion is about this named splice, not all possible start phases.

## A window search and infinitely many independent edits

Keeping the same reference tape, consider all 255 in-period (non-wrap) adjacent pairs in its first period. Replace the pair by distinct positive even values at most 14 with the same sum and with each gap unchanged mod 4; the new middle point must pass the same wheel. There are 123 edits. All die as exact array defects by 15 difference steps after the gap row, 122 without changing the wall at any depth. The entrance edit above is the only one that touches the wall. If congruence mod 8 is required, the counts become 43 and 42.

In particular phase 23 (zero based within the period) contains another (6,12)→(14,4) edit, but this one dies after exactly 13 steps from the gap row, before the wall can be touched. For each period independently one may perform or omit that interior edit. Up to extinction, its causal interval, which grows only to the left by one site per step, is disjoint from every other chosen interval. At time 13 all edits have disappeared, so every resulting infinite wheel tape has the reference wall. One can also include or omit the entrance edit independently: its cone dies at time 12, before the first interior cone can meet it. This produces two infinite families with identical residue and parity readouts but different first-hit histories. It does not claim primes follow any member of either family.

## Why arbitrary finite residue marking still misses the forward first hit

There is an elementary right-edge formula. Given a certified finite prefix with last value P, let e_0,…,e_(n−1) be its nonnegative right flank starting at the gap row and ending at the deepest cell (take n to be the prefix length minus one). Appending a new value P+g adds g to the right of the gap row. Repeatedly fold by x↦|x−e_j| on that flank. The new leading value is exactly the final fold. In particular for g≥H=Σe_j it is **g−H**, since each intermediate value dominates the next e_j.

Suppose the actual next prime q gives wall 1 at this depth, and q is coprime to a chosen modulus M (take M divisible by 4 as well as by any prescribed finite set of wheel prime powers). By [Dirichlet's theorem](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec18.pdf), there are arbitrarily large primes q'≡q mod M. Choose q'>P+H+1. These two continuations agree in every earlier wall entry by causality, have the same new top residue, and the larger has its first failure here. They can rejoin at the same subsequent prime larger than both and then use exactly the same consecutive-prime tail. Only the nonconsecutive entrance to that tail changes. Thus even honest primality of every surviving label, plus any fixed finite bank of prime-power marks and an arbitrarily long checked prefix beyond its bad primes, is not enough to enforce consecutiveness. No uniform bound on the large replacement gap is asserted in this general statement. A proof using a bounded interval with **no omitted prime** would have information these tests do not.

## Replay

The word below is written as half-gaps (single digits) and is exactly the cited wheel word. Time t=0 in the replay is the gap row, so the original prime-triangle depth is t+1. At time 256 all columns from 8 onward vanish by the cyclic calculation; only the first eight columns need checking. The first eight are then (1,0,0,0,0,0,0,2) and recur in eight steps, verifying the reference's global assertion.

```js
const W=[..."3633366363375673563753336333663633753373573563336366636337537533636633375366366753373563663373536636337533735636663633373563753373356366333633373563376573563663336337335633753375373563336636636373533736333563336333663736353373633356366333667336353373563675"].map(x=>2*Number(x));
const H=[1,2,2,4,2,4,2,4],ok=x=>[3,5,7,11].every(p=>x%p);
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
let x=23;for(const g of W){x+=g;if(!ok(x))throw Error("wheel");}
if(W.length!==256||x!==2333||W[0]!==6||W[1]!==12)throw Error("word");
let z=W;for(let t=0;t<256;t++)z=z.map((x,i)=>Math.abs(x-z[(i+1)%z.length]));
if(z.some(Boolean))throw Error("periodic collapse");
const rows=[[...H,...W,...W,...W]];
for(let t=0;t<264;t++)rows.push(D(rows[t]));
if(rows.some(a=>a[0]!==1)||rows[256].slice(0,8).join()!=="1,0,0,0,0,0,0,2"||
  rows[256].slice(0,8).join()!==rows[264].slice(0,8).join())throw Error("wall");
const census=[];
x=23;
for(let i=0;i<255;i++){
 for(let c=2;c<=14;c+=2){
  const b=W[i]+W[i+1]-c;
  if(c===W[i]||(c-W[i])%4||b<2||b>14||!ok(x+c))continue;
  let a=rows[0].slice(0,i+10),dead=null,hot=[];
  a[i+8]=c;a[i+9]=b;
  for(let t=0;t<=15;t++){
   if(a[0]!==rows[t][0])hot.push([t+1,a[0]]);
   if(a.every((n,j)=>n===rows[t][j])){dead=t;break;}
   a=a.map((v,j)=>Math.abs(v-(a[j+1]??rows[t][j+1])));
  }
  if(dead===null)throw Error("nonextinction");
  census.push({i,c,b,dead,hot});
 }
 x+=W[i];
}
const hit=census.filter(z=>z.hot.length),mod8=census.filter(z=>(z.c-W[z.i])%8===0);
if(census.length!==123||mod8.length!==43||hit.length!==1||
 JSON.stringify(hit[0])!==JSON.stringify({i:0,c:14,b:4,dead:12,hot:[[9,5],[10,3]]})||
 !census.some(z=>z.i===23&&z.c===14&&z.b===4&&z.dead===13&&!z.hot.length))
 throw Error("independent edit tests");
```
