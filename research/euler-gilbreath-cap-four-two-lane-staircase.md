# An exact cap-four staircase: odd rays reset or flip, even cones cool by division

[The cap-three staircase](https://github.com/eliottcassidy2000/math/blob/65e3c23cef3106d586916006c0933a63a802e39f/research/hadamard-gilbreath-dyadic-ancestry-and-cap-three-wall.md) follows a single named odd ray and an expanding even cone. Cap four is the first harder case where an odd hot entry can be *created from a cold odd parent*. The exact decoder survives, but the ray must keep a reset and a parity register.

Take a nonnegative integer input word bounded by 4, and form its absolute-difference triangle. All entries stay in 0,…,4 and their parity is the Rule 90 (Pascal XOR) triangle.

**Odd apex.** Follow its unique odd parent backward. On this path the even sibling 0 leaves the odd value unchanged; 2 resets it to 1; 4 interchanges 1 and 3. Stop at the newest sibling 2 encountered on the backward ray, if there is one. The apex is 3 iff the number of subsequent siblings 4 is odd. With no reset the apex high bit is instead that parity XOR the initial odd parent's high bit. Proof: these are the six values of |odd−even| for odd∈{1,3} and even∈{0,2,4}. The earlier no-positive-sibling condition is no longer right: even the two inputs (1,4) produce a hot 3.

**Even apex.** Trace its all-even ancestry backward as expanding intervals. At each step all parents have the same parity, since adjacent members agree in parity across every even child. Stop either at the all-even base or at the first all-odd cross-section. In the all-even case divide the entire base by two and run the cap-two decoder. In the all-odd case the cross-section lies in {1,3}; subtract one and divide by two, then take the Pascal XOR apex of this binary word. Multiply the resulting apex by two. The odd cross-section is at positive distance from the even apex, so subtracting its common one changes no later differences. In the all-even situation every row scales exactly. For the cap-two subproblem, an odd apex is simply 1; an even one expands backward in the same way, giving a Pascal parity on its binary divided base or zero when its first all-odd cross-section consists of ones. Thus the decoder needs no case of height greater than four.

The even siblings on the odd ray can be tested using the even decoder at their own marked positions; a sibling elsewhere with the same color or count cannot replace them. In particular if every opposite cone along a given odd ray contains an odd *base* half-gap, none of those siblings can be 4 (the maximum ancestry lemma rules it out). The odd apex is then hot iff its ancestry starts at a 3 and no sibling equals 2. An even sibling of height 2 need not have an all-even base: its named odd cross-section is the relevant test.

For leading Gilbreath from the primes, use the half-gap sequence starting at 3 as in [the shared-parent diamond bound](https://github.com/eliottcassidy2000/math/blob/dc6d97c5630a92123976802af48298b660e5770b/research/gauss-gilbreath-shared-parent-exact-two-row-staircase-bound.md). The decoder certifies a leading step if its half-gap apex is 0 or 1 and the earlier wall is 1. This is the first-hit rule, not a count of orange cells. The new mixed case is an XOR of marked 4s **after** the last 2; pooling all 4s or replacing the opposite cones by their total area is insufficient. This advances the bounded variant, not the claim that unrestricted prime gaps make the required cones cool.

Exhaustive replay (97,655 input words through length seven):
```js
let ct=0;
for(let w=1;w<=7;w++)for(let mask=0;mask<5**w;mask++){
  let a=Array.from({length:w},(_,i)=>Math.floor(mask/5**i)%5),T=[a];
  while(a.length>1){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));T.push(a)}
  const d=w-1;
  if(!(T[d][0]&1)){
    let s=d;
    while(s>0&&!T[s-1].some(x=>x&1))s--;
    let q=T[s].map(x=>x>>1);
    if(s>0&&T[s-1].some(x=>!(x&1)))throw Error("parity");
    while(q.length>1)q=q.slice(1).map((x,i)=>Math.abs(x-q[i]));
    if(2*q[0]!==T[d][0])throw Error("even");
  }else{
    let i=0,x=0,stop=false;
    for(let s=d-1;s>=0;s--){
      const j=i+ +(T[s][i]%2===0),e=T[s][2*i+1-j];
      if(e===2){stop=true;break}
      x^=+(e===4);i=j;
    }
    if(!stop)x^=+(T[0][i]===3);
    if(1+2*x!==T[d][0])throw Error("odd");
  }
  ct++;
}
if(ct!==97655)throw Error("count");
```
