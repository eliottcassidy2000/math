# One appended gap: exact terminal tolerance at the row-238 shock

Fix the **actual ancestry** ending at prime 191,912,783, just before the 124 half-gap that first breaks row 174. For the next input alone, vary the half-gap g over all positive integers, without requiring that the resulting endpoint be prime. The new rightmost row-238 cell is binary **if and only if g≤130**. This does not control later descendants, edited ancestors, or all prefixes in the wheel. In particular it is compatible with [Littlewood's later failure of the hypothetical 126 tape](https://github.com/eliottcassidy2000/math/blob/1d79e2d5ad3d95c980a47b7b39a0e9a7a51cd91e/research/littlewood-row238-eight-jumps-one-source-and-band-gate.md): at the time it first arrives, 126 cools by row 228, but later appends can expose new nonbinary cells.

## General two-phase cutoff

Let c_r be the old right edge at row r. With a new input x_0=g its right edge obeys x_(r+1)=|x_r−c_r|. Suppose c_r is binary on R≤r<D. Put S equal to the sum of c_r before R, M equal to their maximum, and T equal to the sum on R≤r<D.

* If g≥S, there is no strict reflection in the first phase, so x_R=g−S.
* If g<S, the first strict reflection occurs by R. After it x_r≤M and remains so through R, since |u−v|≤M on [0,M]².
* In the binary phase x stays binary after first reaching {0,1}. Before that it spends a unit exactly where c_r=1. Thus x_D is binary iff x_R≤1+T.

In particular, if M≤1+T, the new terminal cell is binary **exactly when g≤S+T+1**. This conclusion is independent of the fine early shape once the sum and maximum have been fixed. The full prefix is still essential because it determines c.

Here (R,D)=(174,238), (S,M,T)=(97,8,32). The first 26 unit tolls in the binary phase are paid by row 223. Therefore g=124 gives x_174=27 and first reaches the binary lane at 223; g=126 gives x_174=29 and first enters at 228; g=130 first enters at 238, and g=131 gives x_238=2. The actual eight-prime panel rejects 126 immediately for this fixed predecessor, since its proposed endpoint ends in 5. The exact inequality is a local append result, not a maximum gap theorem.

```js
function replay() {
const small=[];for(let p=2;p<=18000;p++)if(!small.some(q=>q*q<=p&&p%q===0))small.push(p);
const prime=n=>n>1&&!small.some(q=>q*q<=n&&n%q===0);
function collar(end,length){
 if(!prime(end))throw Error(end);
 const a=[];let prev=end;
 for(let p=end-2;a.length<length;p-=2)if(prime(p)){a.push((prev-p)/2);prev=p;}
 return a.reverse();
}
function at(row,r){
 row=row.slice(-r-1);
 for(let j=0;j<r;j++)for(let k=0;k<r-j;k++)row[k]=Math.abs(row[k+1]-row[k]);
 return row[0];
}

const a=collar(191912783,239), C=Array.from({length:239},(_,i)=>at(a,i));
const prev=C.slice(0,174), tail=C.slice(174,238);
return [prev.reduce((s,x)=>s+x,0),Math.max(...prev),tail.reduce((s,x)=>s+x,0),tail.every(x=>x<=1)];
}
if(replay().join()!=="97,8,32,true")throw Error("literal collar");
```

This isolates the exact distinction between a single appended gap's tolerance and the uniform deadline for all later appends.
