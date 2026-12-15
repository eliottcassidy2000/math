# Two genuine prime omissions can interact and appear late

The [one-omission census](https://github.com/eliottcassidy2000/each-problem/blob/167936066e077a245f7d854d2d91215666a40f3e/gilbreath/right-edge-complete-gap-basin-single-prime-omission.md) compares the true next prime with skipping that one prime. Here all retained labels are still genuine primes, and the **entire actual suffix** is used after two omissions.

Index the primes from p₀=2. Omit each of the 990 pairs of distinct primes with indices 1 through 45, and read the apex at every subsequent endpoint through p₇₆₈, not just immediately after the second omission. Across 729,960 reads:
```
apex   1        3    5   7
count  729922   28   7   3
```
Exactly 20 omission pairs give any nonunit apex after their second omission. Two pairs are initially invisible and first appear at the **second** endpoint after the later omission: (23,41) at 47 and (59,67) at 73. The latter is a genuine interaction: both single omissions separately leave the early apices at 1, while the double omission gives 3 at 73,79,97. The most conspicuous pair is (47,53): its affected endpoints and apices are (59,7),(67,5),(73,3),(83,3),(97,3). Each of those single deletions alone passes all tested early endpoints. Other endpoints can return to 1 between these exceptions. Thus neither an immediate terminal probe nor treating single-omission effects independently detects all two-omission effects.

As a longer control, for each of the first 180 single omissions follow the actual primes through p₂₀₄₈. The only nonunit apices in that test are still caused by deleting 3,5,7,11,23. Deleting 5 or 7 gives two consecutive apices of 3, and each other affected singleton gives just one. This is finite exact computation; it proves no upper bound on when a deletion can matter indefinitely, and says nothing negative about the unaltered prime sequence.

## Replay

Using the current difference triangle's right edge, appending a new gap x replaces each right-edge value by x in sequence, with x updated to the absolute difference from the old value. This is equivalent to a literal triangle fold by induction on the output row. The replay uses exact integer arithmetic. A separate direct triangle construction checks the named pair witnesses and their single-omission controls.

```js
function two(N,S){
 const p=[],comp=new Uint8Array(16*N+500);
 for(let i=2;i<comp.length&&p.length<=N;i++)if(!comp[i]){p.push(i);if(i*i<=comp.length)for(let j=i*i;j<comp.length;j+=i)comp[j]=1;}
 const hist={}, records=[], delayed=[];let total=0,positive=0;
 for(let u=1;u<=S;u++)for(let v=u+1;v<=S;v++){
  let j=0,old=p[0],cnt=0,first=null,last=null,hi=0;const r=new Int32Array(N+1);
  for(let i=1;i<=N;i++){if(i===u||i===v)continue;let x=p[i]-old;old=p[i];for(let k=0;k<j;k++){let z=r[k];r[k]=x;x=Math.abs(x-z);}r[j++]=x;
   if(i<=v)continue;total++;hist[x]=(hist[x]??0)+1;if(x!==1){if(first===null)first=i;last=i;hi=Math.max(hi,x);cnt++;}
  }
  if(cnt){positive++;records.push([p[u],p[v],first,last,hi,cnt]); if(first>v+1)delayed.push([p[u],p[v],first-v,p[first],hi]);}
 }
 return{total,positive,hist,records,delayed};
}
const r=two(768,45);
if(r.total!==729960||r.positive!==20||String(Object.values(r.hist))!=="729922,28,7,3"||
   String(r.delayed)!=="23,41,2,47,3,59,67,2,73,3")throw Error(JSON.stringify(r));
const p=[];
for(let n=2;n<=130;n++)if(!p.some(q=>q*q<=n&&n%q===0))p.push(n);
function literal(skip){
 let g=[],x=2,out=[];
 for(const y of p.slice(1)){if(skip.includes(y))continue;g.push(y-x);x=y;let a=g.slice();while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));if(a[0]!==1)out.push([y,a[0]]);}
 return out;
}
for(const [skip,want] of [
 [[47],""],[[53],""],[[47,53],"59,7,67,5,73,3,83,3,97,3"],
 [[59],""],[[67],""],[[59,67],"73,3,79,3,97,3"]
])if(String(literal(skip))!==want)throw Error(skip);
```
The longer single-omission control is the same right-edge algorithm with just one suppressed label; its results are provided as a comparison, not as part of the two-omission census.
