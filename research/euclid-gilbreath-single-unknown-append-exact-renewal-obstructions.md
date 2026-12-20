# When one coarse append changes the sharp binary deadline

This is the last-append-only companion to [Hadamard's toll ledger](https://github.com/eliottcassidy2000/math/blob/1ba7534781d43c96ffa67ba1a99a3c7f721f032c/research/hadamard-gilbreath-moving-deadline-single-append-toll-ledger.md) and [Shannon's joint nine-test streaming certificate](https://github.com/eliottcassidy2000/math/blob/84a84b3705543626cb8f8a0f6fed2fbccd4742ce/research/shannon-gilbreath-streaming-nine-wheel-renewal-million-gaps-158.md). Give the whole true prefix except the newest half-gap. Give that half-gap's usual band/parity: 1 and 2 are exact, all other pairs differ by two. Do not give the newest prime or assume that a compatible alternative is the next prime, only that it passes the chosen divisibility tests.

Through **4,194,304** appended half-gaps (actual final prime **71,378,621**), there are exactly **12** appends at which the alternate height delays the earliest entire binary row. The last is append 29039. Even testing primality of the candidate endpoint cannot remove four of them, because 41, 83, 131 and 40697 are prime. The three optimal panels for removing all *composite-endpoint* delays are {3,13,q}, q in {23,61,241}; the sharp minimum ceiling is 23. Indeed the rejection lists for 33, 57 and 603 share only 3 (and have disjoint non-3 alternatives); 611 and 923 share only 13; and 338123 needs a test from {23,61,241}, disjoint from both groups. The remaining composite cases are covered by 3. Here primes used as tests do not reject themselves.

| Append | Old prime | True target | Alternative | True row | Alternative row |
|---:|---:|---:|---:|---:|---:|
| 8 | 23 | 29 | 33 | 1 | 7 |
| 10 | 31 | 37 | 41 | 2 | 3 |
| 14 | 47 | 53 | 57 | 2 | 5 |
| 20 | 73 | 79 | 83 | 4 | 6 |
| 29 | 113 | 127 | 131 | 8 | 10 |
| 107 | 593 | 599 | 603 | 10 | 11 |
| 109 | 601 | 607 | 611 | 12 | 13 |
| 155 | 911 | 919 | 923 | 14 | 16 |
| 486 | 3469 | 3491 | 3495 | 22 | 24 |
| 889 | 6917 | 6947 | 6951 | 23 | 25 |
| 4259 | 40639 | 40693 | 40697 | 56 | 60 |
| 29039 | 338033 | 338119 | 338123 | 68 | 69 |

For example, after 40639, half-gaps 27 and 29 lie in the same band and give genuine primes 40693 and 40697. The second skips 40693 and delays the reset from 56 to 60. This isolates the missing information: endpoint primality does not imply prime adjacency. For the late gap between rows 146 and 158 in Shannon's million-gap certificate, a rival completion cannot reproduce this gap by changing only the newest half-gap of an otherwise true prefix.

## Replay and exact update

Index cells by their right endpoint. At depth d the true cell at i is the fold of the previous true cells at i-1 and i; the rival uses the true cell at i-1 and the rival at i. All other cells of that prefix are identical. In particular the rival and true right heights differ by either 2 or 0, since they start two apart, absolute differences are nonexpansive, and parity is preserved. Before coalescence the next fold kills the difference exactly when the unchanged sibling is the midpoint of the two heights. Coalescence is permanent. The first true hot cell marks the longest binary prefix at that depth; earlier true binary prefixes remain binary at all later nonempty rows. Starting at the true deadline, record the first depth where the alternative right cell is binary: this is the deadline for guaranteeing both choices, whether or not the alternative alone could have cooled earlier.

```js
function scan(N=1048576,limit=170){const lim=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+1))+100,C=new Uint8Array((lim>>1)+1),p=new Int32Array(N+1);let k=0;for(let i=3;i<lim&&k<=N;i+=2)if(!C[i>>1]){p[k++]=i;if(i*i<lim)for(let j=i*i;j<lim;j+=2*i)C[j>>1]=1;} if(k!==N+1)throw Error("sieve");
let a=new Uint8Array(N),b=a.slice(),last=new Int16Array(N),altEnd=new Int16Array(N),bad=[],profile=[];altEnd.fill(-1);last.fill(-1);
for(let i=0;i<N;i++){const h=(p[i+1]-p[i])/2,l=h<3?h:3+4*Math.floor((h-3)/4)+((h-3)&1);a[i]=h;b[i]=h<3?h:2*l+2-h;}
let first=0,filled=0;
for(let d=0;d<=limit;d++){
 while(first<N&& (first<d||a[first]<=1))first++;
 if(first>filled){for(let j=filled;j<first;j++)last[j]=d;filled=first;profile.push([d,first]);}
 for(let i=d;i<N;i++)if(last[i]>=0&&altEnd[i]<0&&b[i]<=1)altEnd[i]=d;
 if(filled===N&&altEnd[N-1]>=0&&!altEnd.includes(-1))break;
 for(let i=N-1;i>d;i--){b[i]=Math.abs(b[i]-a[i-1]);a[i]=Math.abs(a[i]-a[i-1]);}
 // The first hot at previous row may now have become cold; earlier sites stay cold at the next row.
}
for(let i=0;i<N;i++)if(altEnd[i]>last[i]||altEnd[i]===-1){let h=(p[i+1]-p[i])/2,l=h<3?h:3+4*Math.floor((h-3)/4)+((h-3)&1),v=p[i]+2*(2*l+2-h);bad.push([i+1,p[i],p[i+1],v,last[i],altEnd[i]]);}
return {N,p:p[N],profile,bad};}

const R=scan(4194304,180);
if(R.p!==71378621||R.profile.at(-1)[0]!==161||R.bad.length!==12||R.bad.at(-1)[0]!==29039)throw Error("replay");
console.log(R.bad);
```

This is a finite result with an exact prior prefix at every append. It neither claims that all earlier gaps can simultaneously remain coarse nor bounds Gilbreath at arbitrary height.
