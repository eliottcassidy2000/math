# The exact three boundary fibers at the even Gilbreath apex

Freeze the same prime tape through 80,420,113 as [the even-apex computation](./weil-gilbreath-two-gap-bands-at-the-even-apex.md). Write S=2,345,738 for the sum of the old diagonal charges, let r=4,692,520 be the target row, and let u be the synthetic penultimate half-gap. The improved disjoint-band theorem holds for u≥S+3. At **each of u=S,S+1,S+2**, by contrast, the exact positive final-half-gap fiber giving value 1 is a *single uninterrupted even band*.

| u | largest final half-gap | number of admissible positive final half-gaps |
|---:|---:|---:|
| 2,345,738 | 5,502,812,321,456 | 2,751,406,160,728 |
| 2,345,739 | 5,502,817,013,976 | 2,751,408,506,988 |
| 2,345,740 | 5,502,821,706,496 | 2,751,410,853,248 |

This makes 2,345,741 the **sharp eventual threshold for the stated disjoint-band count** at this ancestry, since the count at its immediate predecessor is different. It does not classify u<S or constrain actual consecutive-prime appended endpoints.

## Proof
Reverse the right-edge folds from target {1}. At a center c, substitute each target z by c+z and, when nonnegative, c−z. If the input is all nonnegative integers of one parity up to B, the output is all nonnegative integers of parity B+c up to B+c whenever c≤B+1: the ascending part supplies one end of the interval and the reflection supplies the other without a step-two gap. Here the centers in reverse start at t=u−S and then increase by the reversed old charges. The last old charges are 0,1,1,1 in reverse. With t=0, the first three centers 0,0,1 take {1} to {1} to {1} to {0,2}. With t=1 or 2 the first fold already gives the full parity interval to 2 or 3. In the binary tail, center increments are at most one, so c≤B+1 propagates since the bound increases by c each time. By the time the finite collar (increments at most six) is reached, centers are already greater than six; then the same induction propagates. The tape has numerous ones before the collar; for example the last forty old charges already have sum at least seven, as the replay checks.

The maximum is 1 plus the sum of all r centers. For t=0 it is 5,502,812,321,456. Incrementing t increases every center by one, raising the endpoint by exactly r, an even number. All three bands therefore contain half their endpoint in positive even integers.

## Replay arithmetic
In the published even-apex script retain the construction through `get(i)`. Replace the rest inside its function by:
```js
let top=1,c=0,ones=0;
for(let i=end;i>=0;i--){
 top+=c;
 if(i){const e=get(i-1);if(end-i<40)ones+=e;c+=e;}
}
if(ones<7||top!==5502812321456||depth!==4692520)throw Error("boundary fiber");
return {top,counts:[0,1,2].map(t=>(top+t*depth)/2)};
```
