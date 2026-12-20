# The two newest coarse gaps: sharp renewal barriers through a million appends

Keep the entire earlier prefix exact but give only the standard band and parity of its last two half-gaps. No endpoint is supplied. The one-gap result is [here](https://github.com/eliottcassidy2000/math/blob/c849dbf715c91ad869c8082f1399d8ba6f6c4fe9/research/euclid-gilbreath-single-unknown-append-exact-renewal-obstructions.md). With two coarse gaps there are **25** delayed prefix deadlines among the first 1,048,576 appends (last true prime 16,290,089), with 13 not delayed in the single-newest-gap model. The last two new cases are append **271742** (125→127) and **523608** (134→142). Thus the original nine-test million-gap cost 146→158 does not arise from uncertainty confined to just the last two gaps with all the prior gaps fixed to truth.

At append 523608 the true last three primes are 7743223, 7743233, 7743371. Both coarse gap pairs allow subtracting two from their true half-gaps. Editing only the penultimate half-gap gives height 6 at the actual row-134 rightmost cell; editing both gives height 4 there. Each alternative visits 7743229=13·223·2671 instead of the middle prime, so test 13 removes both. These are alternative tapes, not consecutive-prime triples.

Testing {3,5,13,23} removes all delays other than the four already witnessed with truly prime alternative endpoints (appends 10,20,29,4259). These are precisely the all-primality survivors in this model. Four tests are necessary to remove the rest: the one-gap witness groups require at least three distinct tests, drawn from the disjoint collections for 33/57/603, 611/923, and 338123. The new append-271742 penultimate-only witness requires a test in {5,509,7517,765203}, disjoint from all three groups. The observed necessity of at least one of {23,61,241} makes 23 the sharp largest-prime ceiling. Treat a prime equal to its tested modulus as allowed.

## Replay

At each depth, write a,b,c,f for the true right-ending heights, the last-only edit, the penultimate-only edit, and both edits. The four updates at column i pair respectively with a[i−1], a[i−1], b[i−1], b[i−1] from the preceding depth. All cells left of the two final cells agree with the true row. The penultimate cell, *when present*, is tested by b[i−1]. Therefore test exactly these four heights and the one penultimate height at every depth from the true reset. This is deterministic joint checking: the two independent input choices do not become independent cell values under the fold.

```text
append  start  real-middle  real-end  halfgap-deltas  true/one/two deadlines
8 19 23 29 0 2 1 7 7
9 23 29 31 2 0 2 2 7
10 29 31 37 0 2 2 3 3
11 31 37 41 2 0 2 2 3
14 43 47 53 0 2 2 5 5
15 47 53 59 2 2 2 2 5
20 71 73 79 0 2 4 6 6
21 73 79 83 2 0 4 4 6
29 109 113 127 0 2 8 10 10
30 113 127 131 2 0 8 8 10
67 331 337 347 2 -2 9 9 15
107 587 593 599 2 2 10 11 11
109 599 601 607 0 2 12 13 13
155 907 911 919 0 2 14 16 16
156 911 919 929 2 -2 14 14 17
486 3467 3469 3491 0 2 22 24 24
487 3469 3491 3499 2 2 22 22 24
889 6911 6917 6947 2 2 23 25 25
890 6917 6947 6949 2 0 23 23 26
4259 40637 40639 40693 0 2 56 60 60
4260 40639 40693 40697 2 0 56 56 60
29039 338027 338033 338119 2 2 68 69 69
29040 338033 338119 338137 2 -2 68 68 70
271742 3826007 3826019 3826157 -2 -2 125 125 127
523608 7743223 7743233 7743371 -2 -2 134 134 142
```

```js
function scan(N=1048576,limit=170){const lim=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+1))+100,C=new Uint8Array((lim>>1)+1),p=new Int32Array(N+1);let k=0;for(let i=3;i<lim&&k<=N;i+=2)if(!C[i>>1]){p[k++]=i;if(i*i<lim)for(let j=i*i;j<lim;j+=2*i)C[j>>1]=1;} if(k!==N+1)throw Error("sieve");

let a=new Uint8Array(N),b=a.slice(),c=a.slice(),f=a.slice(), a0=a.slice(),last=new Int16Array(N),one=new Int16Array(N),two=new Int16Array(N),bad=[];last.fill(-1);one.fill(-1);two.fill(-1);
for(let i=0;i<N;i++){const h=(p[i+1]-p[i])/2,l=h<3?h:3+4*Math.floor((h-3)/4)+((h-3)&1);a[i]=h;c[i]=h;b[i]=h<3?h:2*l+2-h;f[i]=b[i];a0[i]=b[i];}
let first=0,filled=0;
for(let d=0;d<=limit;d++){
 while(first<N&&(first<d||a[first]<=1))first++;
 while(filled<first)last[filled++]=d;
 for(let i=d;i<N;i++){
   if(last[i]>=0&&one[i]<0&&b[i]<=1)one[i]=d;
   if(i>0&&last[i]>=0&&two[i]<0&&b[i]<=1&&c[i]<=1&&f[i]<=1&&(i===d||b[i-1]<=1))two[i]=d;
 }
 for(let i=N-1;i>d;i--){const l=b[i-1]; f[i]=Math.abs(f[i]-l);c[i]=Math.abs(c[i]-l);b[i]=Math.abs(b[i]-a[i-1]);a[i]=Math.abs(a[i]-a[i-1]);}
}
for(let i=1;i<N;i++)if(two[i]>last[i]||two[i]<0){
 const r=(p[i]-p[i-1])/2, h=(p[i+1]-p[i])/2;
 bad.push([i+1,p[i-1],p[i],p[i+1],a0[i-1]-r,a0[i]-h,last[i],one[i],two[i]]);
}
return {N,p:p[N],bad};}
const R=scan(1048576,180);
if(R.bad.length!==25||R.bad.at(-1)[0]!==523608||R.bad.at(-1).at(-1)!==142||R.p!==16290089) throw Error("replay");
```

Direct local refolds at the true deadlines give the complete moved-endpoint rejection lists (index 1 edits the penultimate gap, 2 the latest, 3 both; unchanged primes omitted, and prime endpoints have empty rejection sets):
```text
8 2 3,11
9 1 3,11,5,7
10 2 
11 1 3,5
14 2 3,19
15 1 3,19,7
15 3 3,19
20 2 
21 1 3,29
29 2 
30 1 3,5
67 1 11,31,3,13
107 2 3,67
107 3 3,199
109 2 13,47
155 2 13,71
156 1 13,71,3,311
156 3 13,71
486 2 3,5,233
487 1 3,5,233,31,113
487 3 3,5,233,7,167
889 2 3,7,331
890 1 3,7,331,17,409
4259 2 
4260 1 3,13567
29039 2 23,61,241
29040 1 23,61,241
29040 3 23,61,241
271742 1 5,765203,509,7517
523608 1 13,223,2671,101,76667
523608 3 13,223,2671,3,2581121
```

The selector edit-transfer bound instead concerns fixed-quota sampling of arbitrary pairs; it does not identify these named consecutive pairs. Neither statement proves infinite renewal or prime adjacency from residue tests.
