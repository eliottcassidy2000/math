# Fourth-step Gilbreath failure can start at the smallest first gap

The [third-step theorem](https://github.com/eliottcassidy2000/math/blob/2314f9912912eb3946730558fbf133f21f873380/research/gilbreath-third-append-two-critical-first-gaps.md) confines possible failures to first gaps at the top of the old entrance interval, under its binary-tail and mass hypotheses. This does **not** extend to the fourth step, even with an entirely binary old edge of arbitrarily large weight. A fourth failure can begin at the smallest positive first half-gap, **1**, with every chosen gap below or equal to its own current ceiling and the first three appends all passing.

## A terminal trigger independent of the earlier drivers

Write F(a,x) for the new edge produced by successive absolute folds from x against a, and U(a)=1+Σa for the ceiling. Suppose a passing first append x produces b=F(a,x) ending in **1,0,1**. Then:

1. Put y=U(b). This is all subtraction and leaves c=F(b,y) ending in (3,2,2,1), with final value 1.
2. Put z=U(c)−1. Again all steps subtract, now leaving d=F(c,z) ending in (8,5,3,1,0), with final value 0.
3. Put w equal to the sum of d except its final three entries. Those three are (3,1,0), so w=U(d)−5 is positive and subceiling. Subtracting the earlier drivers leaves zero before the last three. Its orbit on them is 0→3→2→2. Thus the final apex is 2 and the actual prime-2-style leading read would be 3.

In particular the second and third hypothetical gaps are large: this does not produce a failure using four gaps capped by known actual prime gaps.

## An infinite explicit family

Take a to consist of 2k copies of 1, k≥1. Its old ceiling is 2k+1 and its binary suffix mass can be arbitrarily large. The choice x=1 gives b=(1,0,…,1), so b has the trigger. The second half-gap is y=k+2 and the third is z=(k+1)(k+3), the sum of the all-subtraction c-edge. The fourth is the w above. Thus the difference between the first gap and the ceiling grows without bound, although that gap is already as small as possible.

A broader sufficient condition is an old binary suffix ending in two ones, and a first fold orbit that reaches {0,1} by those two drivers and exits at 1. Then its last three values necessarily are 1,0,1. As long as the first gap itself is allowed, the same construction works regardless of the earlier integer drivers. This is a terminal synthetic obstruction and does not assert that genuine consecutive primes choose any of its later gaps.

### Replay

```js
const F=(a,x)=>{let b=[];for(const t of a){b.push(x);x=Math.abs(x-t);}return [...b,x];};
const U=a=>1+a.reduce((s,x)=>s+x,0);
for(let k=1;k<=200;k++){
 const a=Array(2*k).fill(1),b=F(a,1),y=U(b),c=F(b,y),z=U(c)-1,d=F(c,z);
 const w=U(d)-5;
 if(1>U(a)||y!==k+2||z!==(k+1)*(k+3)||w<1||
    [b.at(-1),c.at(-1),d.at(-1),F(d,w).at(-1)].join()!=="1,1,0,2")throw Error(k);
}
```
