# The sharp actual binary deadline reaches 174 at eight million half-gaps

Continuing [the four-million actual tape](https://github.com/eliottcassidy2000/math/blob/f633eeda741f85f4e7e1b52f2dd4b88dc93372c0/research/nemenyi-gilbreath-four-million-actual-sharp-row161.md), the first **8,388,608** consecutive odd-prime half-gaps end at prime **148,948,157**. The first all-binary row is **174**. The sharp deadline remains 161 through append 5,418,136 (prime 93,688,163). It increases on six successive named occasions, all within fourteen appends, then never increases again in this fixture. This is exact for the actual prime tape, not yet a seven-test certificate for the second doubling.

The [one-append toll ledger](https://github.com/eliottcassidy2000/math/blob/1ba7534781d43c96ffa67ba1a99a3c7f721f032c/research/hadamard-gilbreath-moving-deadline-single-append-toll-ledger.md) replays the jumps locally. At the old binary deadline, the unfolded rightmost height pays one unit for every 1 on the old binary boundary, and waits at each 0. Notice that a raw half-gap of **1** is enough to force the 162→164 jump.
```text
append       true prime  old new  raw gap/2  height at old  old boundary
5418137 93688193 161 162 15 2 1
5418139 93688213 162 164 1 2 01
5418145 93688339 164 167 3 3 011
5418146 93688367 167 168 14 2 1
5418149 93688447 168 173 9 4 01101
5418150 93688457 173 174 5 2 1
```
For the global scan, maintain the true row and advance the first hot position from the previous binary prefix fence; the row's first hot position plus depth marks the longest binary prefix. The local toll replay is independent of that scan after taking the named jumps.

```js
function scan(N=8388608,D=215){const L=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+1))+100,C=new Uint8Array((L>>1)+1),p=new Int32Array(N+1);let k=0;for(let i=3;i<L&&k<=N;i+=2)if(!C[i>>1]){p[k++]=i;if(i*i<L)for(let j=i*i;j<L;j+=2*i)C[j>>1]=1;}if(k!==N+1)throw Error("sieve");const A=Uint8Array.from({length:N},(_,i)=>(p[i+1]-p[i])/2),out=[];let prev=0;
for(let t=0;t<=D;t++){let i=Math.max(0,prev-t);while(i<N-t&&A[i]<=1)i++;let r=i+t;if(r>prev)out.push([prev+1,r,t,p[prev+1],p[r]]);if(A[0]>1)throw Error("wall");prev=r;if(r===N)break;for(let j=0;j<N-t-1;j++)A[j]=Math.abs(A[j]-A[j+1]);}
return {N,end:p[N],out};}
const V=scan();
if(V.end!==148948157||V.out.at(-1)[2]!==174||V.out.at(-1)[0]!==5418150)throw Error("replay");
console.log(V.out.slice(-7));
```

No claim here that the chosen linked wheel can attain 174, or that the deadline is bounded indefinitely.
