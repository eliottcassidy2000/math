# At 16,777,216 actual half-gaps the sharp binary row is 238

This is the **actual consecutive-prime tape**, starting at 3 with inputs (p[i+1]−p[i])/2. It ends at **310,248,343**. It is not yet a coarse-band certificate at the new cutoff. The [8,388,608-gap eight-prime certificate](https://github.com/eliottcassidy2000/math/blob/8f1104324e219c1c00a11b5f28012a0d5bfa43cf/research/erdos-gilbreath-eight-optimal-primes-zero-delay-row174.md) remains a separate result.

The uniform binary depth stays 174 until the half-gap count 10,655,461, when the prime 191,913,031 arrives after a half-gap of 124. The rightmost row-174 entry is **27**, and the new depth is **223**: the rightmost entries at rows 222 and 223 are 2 and 1. Seven further depth jumps end at count 10,655,498 and prime 191,913,703; its rightmost entry at row 237 is **2**, and at row 238 it is **1**. All subsequent right-end cells through count 16,777,216 are binary at row 238. There is no assumption about how prime gaps behave beyond the explicit sieve.

## Replay invariant

The prefix's smallest wholly binary row is d. On append, only a right-ending cell can be new at each depth. If its value at depth d is >1, increase d while needed. At the first new depth use the saved old diagonal value at depth d; farther up the previous prefix's binary lane is exactly the Pascal parity of the old gaps, since difference and XOR agree on {0,1}. Earlier cells at every newly entered depth are already binary by the previous prefix's invariant. A depth change never needs to be undone because the rejected row still contains its earlier hot cell. The witness for depth 238 rules out any smaller binary row, since a binary row has only binary descendants.

```
count      final prime   depth
8388608    148948157     174
9437184    168752531     174
10485760   188672279     174
11534336   208714799     238
12582912   228851893     238
13631488   249075833     238
14680064   269387291     238
15728640   289785047     238
16777216   310248343     238
```

```js
function run() {
const N=16777216,limit=350000000, S=new Uint8Array((limit>>1)+1);
for(let p=3;p*p<limit;p+=2)if(!S[p>>1])for(let k=p*p;k<limit;k+=2*p)S[k>>1]=1;
const tape=new Uint8Array(N),D=new Uint16Array(1024);let n=0,prev=3,d=0,mx=0,changes=[],checks=[],w;
const parity=(j,r)=>{let v=0;for(let b=r;;b=(b-1)&r){v^=tape[j-b]&1;if(!b)return v}};
for(let p=5;n<N&&p<limit;p+=2)if(!S[p>>1]){
 const x=(p-prev)/2;if(x>255)throw Error(x);mx=Math.max(mx,x);tape[n]=x;
 let old=D[0];D[0]=x;for(let r=1;r<=d;r++){const save=D[r];D[r]=Math.abs(old-D[r-1]);old=save;}
 if(D[d]>1&&d<n){
  const was=d,hot=D[d];
  while(D[d]>1&&d<n){
   D[d+1]=Math.abs(old-D[d]);
   d++;
   if(D[d]>1&&d<n)old=parity(n-1,d);
  }
  changes.push([n+1,p,was,d,hot]);
 }
 if(d>n||D[d]>1)throw Error([n,p,d,D[d]]);
 if(n>=8388608&&d>174&&(!w||w[0]!==d))w=[d,n+1,p,D[d-1]];
 n++;prev=p;
 if(n%1048576===0)checks.push([n,p,d,mx]);
}
if(n!==N)throw Error(n);return {checks,changes,latestWitness:w};
}
const x=run(), last=x.checks.at(-1);
if(last.join()!=="16777216,310248343,238,124"||x.latestWitness.join()!=="238,10655498,191913703,2") throw Error(JSON.stringify(x));
```

The two hot collars can also be checked without the rolling parity shortcut or the large sieve. Trial division on the local primes and a literal triangular calculation gives:
```js
function literalWitness() {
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
const w1=collar(191913031,224),w2=collar(191913703,239);
return {first:[174,222,223].map(r=>at(w1,r)),last:[237,238].map(r=>at(w2,r)),firstLastGaps:w1.slice(-10),lastLastGaps:w2.slice(-10)};
}
const y=literalWitness();
if(y.first.join()!=="27,2,1"||y.last.join()!=="2,1")throw Error(JSON.stringify(y));
```

The next arithmetic test is the coarse eight-prime wheel at the 10,655,461 jump, and whether any additional prime test is forced by a named same-span alternative.
