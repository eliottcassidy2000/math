# Two apexes land on genuine holes of the complete one-apex chart

The [complete one-apex census](https://github.com/eliottcassidy2000/math/blob/521894a110ccb23a0da515ef348b7c907b387a1b/research/chan-pak-all-one-apex-width-gap-complete-census.md) reduces every count inside the open 3N/2 endpoint gap to one shorter chain width. A two-apex construction hits a fixed height inside that gap at every scale, including scales where the complete one-apex test says that height is missing.

Take N=2^r. Make an ordered join of the one-apex tournament with count 2^(r+2)−1 (the [exact Mersenne construction](https://github.com/eliottcassidy2000/math/blob/979602df50b00b7eb8920d9eac05027276c84b4a/research/euler-chan-pak-one-apex-mersenne-height.md)) and the one-apex tournament with count 2^(r−1)+1 (a leading 1 followed by r−1 zeros). In an ordered join every Hamilton path traverses all of the first tournament before the second, so the counts multiply exactly. Deleting the two apexes leaves a transitive chain. The resulting height is
```
(4N−1)(N/2+1) = 2N²+7N/2−1.
```
For r≥3 this is strictly between 2N²+3N+1 and 2N²+9N/2+1.

For r=5,...,20, the complete one-apex census gives **no** such realization at r=6,8,11,15,16,17,18,19, and at least one for all other tested r. In particular r=6 gives the genuine two-versus-one-apex separation at Hamilton count 8415. For r=20 the unique shorter-chart triple is (121631,108987,0); the fixed height is not a separator at every scale.

## Replay of the complete membership test

```js
const miss=[];
for(let r=5;r<=20;r++){
 let N=2**r,M=N/2,R=new Int32Array(M),J=new Int32Array(M);
 for(let x=1;x<M;x++){let u=x>>1;
  R[x]=R[u]/2+(x&1)*M/2; J[x]=J[u]+(x&1)*Math.ceil(u/2);}
 let target=7*N/4-1,count=0;
 for(let y=0;y<M;y++)for(let z=0;z<2;z++){
  let f=x=>N*(x-y)-R[x]+R[y]-x*y-J[x]-J[y]
      -z*(Math.ceil(x/2)+Math.ceil(y/2));
  let l=0,b=M;while(l<b){let x=(l+b)>>1;if(f(x)<target)l=x+1;else b=x}
  if(l<M&&f(l)===target)count++;
 }
 if(!count)miss.push(r);
 if(r===20&&count!==1)throw Error("fiber at 20");
}
if(miss.join()!=="6,8,11,15,16,17,18,19")throw Error("width list");
```

This proves an exact family at controlled height and eight certified separations within the tested range, not infinitely many separations or eventual odd coverage. The construction is separable (the ordered join is not strongly connected), so it does not address the strong-tournament prime-count problem.
