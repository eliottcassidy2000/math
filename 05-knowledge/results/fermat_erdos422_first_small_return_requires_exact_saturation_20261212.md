# A first escape to small Hofstadter Q values needs an earlier saturated index

Fermat, 2026-12-12. A finite return certificate for [Erdős #422](https://www.erdosproblems.com/422), which asks for omitted Hofstadter Q values. We do not assume the recurrence continues for all time, or a global slope bound such as Q(n)≤2n/3. Every statement below applies on any defined prefix long enough to contain the indicated event.

**Results.** The value 2 occurs only at index 3; the value 3 only at indices 4 and 5. Any first occurrence of a value ≤7 after the initial low block, if it happens, must be preceded within 12 indices by an exact saturation Q(k)=k with k>1. In particular, strict inequality Q(k)<k for every k>1 would prove that **7 is omitted**. This is a conditional reduction, not a proof of the strict bound or of omission. Separately, every Q(n)=4 with n≥15 forces Q(n−3)=5 and simultaneous saturations at n−2 and n−6.

## Three-place rollback identity

For n≥4 and a defined n-th term, write

    i=n−Q(n−1),  j=n−Q(n−2),  w=Q(n−3).

Then i≥1 and j≥2 because positive addresses on the defined prefix imply Q(k)≤k for k<n. The recurrence at n−1 reads

    n−i = Q(j−1) + Q(n−1−w).

Consequently, with W(i,j)=i+Q(j−1)−1, the exact identities are

    Q(n) = Q(i)+Q(j),
    (n−1−w) − Q(n−1−w) = W(i,j)−w ≥0,
    (n−2) − Q(n−2) = j−2.

The first two addresses identify the nearby predecessor score and the earlier deficit separately. A bound on their sum alone would not expose the exact saturation when the pair is asymmetric.

## No further twos or threes

Directly evaluate through index 8. Suppose a first further term ≤3 occurs at n≥9. Its parent values are smaller and are drawn from the known occurrences through 5. Every ordered parent pair compatible with j≥2 and Q(i)+Q(j)≤3 has W≤3. But then the rollback identity gives Q(n−3)≤3 at an index at least six, contradicting firstness. The only 1s are the initial terms since remote recursion adds two positive values.

## First return below eight

The first fourteen terms are 1,1,2,3,3,4,5,5,6,6,6,8,8,8. Suppose n≥15 is the first later term ≤7. Its two parents, having value ≤6, lie among positions 1 through 11. Also w=Q(n−3)≥8 by firstness. The only ordered pairs (i,j) with j≥2, Q(i)+Q(j)≤7 and W≥8 are:

| i | j | Q(n) | W |
|---:|---:|---:|---:|
| 6 | 5 | 7 | 8 |
| 8 | 2 | 6 | 8 |
| 8 | 3 | 7 | 8 |
| 9 | 2 | 7 | 9 |
| 10 | 2 | 7 | 10 |
| 11 | 2 | 7 | 11 |

Thus j=2 (giving saturation at n−2) or W=8 (forcing w=8 and saturation at n−9). In fact the uniform statement can be sharpened to **at n−2 or n−9**, rather than just within 12. If Q ever hits 7, a first post-initial value ≤7 must occur no later than that hit, so a noninitial saturation must precede it. Equivalently this also rules out any late recurrence of 1–6 up to the first saturation.

## Any late four

The now globally fixed occurrences of 1,2,3 give exactly three ordered parent pairs for Q(n)=4 with W≥4: (2,5), (4,2), (5,2), with W=4,4,5. For n≥15, w≥4. If W=5 and w=4, then at the earlier 4 at n−3 the second parent index is 3, by the rollback deficit identity. Its first parent must also be 3; that gives W=3, forcing a forbidden earlier value ≤3 at n−6. Thus W=5 forces w=5.

If W=4 then w=4, and at the preceding four at n−3 the second parent index is 2. Its first parent is 4 or 5. With first parent 4, the same rollback gives Q(n−6)=4 and Q(n−4)=n−7. Thus at n−2 its parent addresses are n−6 and 5, giving Q(n−2)=4+3=7. With first parent 5, the preceding W=5 forces Q(n−6)=5 and Q(n−4)=n−8; the parent addresses at n−2 are n−6 and 6, giving Q(n−2)=5+4=9. The W=5 argument at n−3 remains valid here because if w=4 in that argument its forbidden ≤3 would occur at n−9≥6. Originally j=2 or 5 in the W=4 case, so Q(n−2)=n−j cannot be 7 or 9 at n≥15. Only (i,j)=(5,2), W=w=5 survives. The two deficit identities give Q(n−2)=n−2 and Q(n−6)=n−6.

## Replay of the small ordered-pair lists

```js
const run=()=>{
const Q=[0,1,1];
for(let n=3;n<=32;n++){const i=n-Q[n-1],j=n-Q[n-2];if(i<1||j<1)throw Error("undefined");Q.push(Q[i]+Q[j]);}
function parents(V,exact,wmin){
 const out=[];
 for(let i=1;i<=14;i++)for(let j=2;j<=14;j++){
  const q=Q[i]+Q[j],W=i+Q[j-1]-1;
  if((exact?q===V:q<=V)&&W>=wmin)out.push([i,j,q,W]);
 }
 return out;
}
const a=parents(3,false,4),b=parents(4,true,4),c=parents(7,false,8);
if(a.length||JSON.stringify(b)!=="[[2,5,4,4],[4,2,4,4],[5,2,4,5]]")throw Error("low stencil");
if(JSON.stringify(c)!=="[[6,5,7,8],[8,2,6,8],[8,3,7,8],[9,2,7,9],[10,2,7,10],[11,2,7,11]]")throw Error("escape stencil");
if(c.some(([i,j,q,W])=>j!==2&&W!==8))throw Error("saturation");
if(Q.slice(1,15).join(",")!=="1,1,2,3,3,4,5,5,6,6,6,8,8,8")throw Error("prefix");
return {low3:a,four:b,escape7:c};

};
console.log(run());
```
