# Local last-hot deadlines certify 3,615 Gilbreath deletions

[Fermat’s million-prime deletion census](https://github.com/eliottcassidy2000/math/blob/50eb29519d1b59d6b45d306bda5289ad1f72a6d3/research/fermat-gilbreath-million-prime-wall-sparse-deletion-cone-certificate.md) uses a uniform gap so cone overlaps happen only after global cooling. Instead let d(e) be one plus the last hot depth **inside** the single-deletion cone for e (zero if none). Exclude deletions that individually heat the left wall. Consecutive chosen indices need gap only max(d(e),d(f))+2.

A cell seeing zero edits is original up to index alignment; one edit gives exactly the corresponding single-deletion cell. For a cell seeing multiple edits, both parents see at least one, since their two dependency intervals drop opposite endpoints. A parent seeing just e is already cold: the child sees some other f at modified distance at least d(e)+1, by adding the consecutive modified spacings (original spacing minus one). Thus parent depth is at least d(e). A parent seeing multiple edits is binary by induction. Therefore multi-edit cells are binary; there is no need for the unedited tape to have cooled outside the cones. Every wall cell is safe by the zero-, one-, or many-edit cases.

The exact longest chain under this sufficient condition has **3,615 deletions** through 999,983, beginning with 13, 29, 59 and ending with 999,331, 999,613, 999,931. Its deadlines range from 1 to 64. Direct full-tape recomputation on its 74,882 surviving odd primes gives first globally binary row at depth 64 and binary wall at all preceding depths. This is the maximum for the stated separation test, not the maximum over all possible cold deletions. No implication for indefinite Gilbreath cooling.

The replay scans individual cones until the entire single-edit tape is binary, remembering their last local hot depths. Then a longest-chain computation uses the best earlier prefix for each possible deadline type. For each class, the allowed predecessor indices form an initial segment that can be found by binary search.

```js
function census(X,limit=256){
const sieve=new Uint8Array((X>>1)+1),P=[];for(let p=3;p*p<=X;p+=2)if(!sieve[p>>1])for(let j=p*p;j<=X;j+=2*p)sieve[j>>1]=1;for(let p=3;p<=X;p+=2)if(!sieve[p>>1])P.push(p);
const g=Uint16Array.from(P.slice(1),(p,i)=>(p-P[i])/2),R=[g];let D=-1,maxs=[];
for(let d=0;d<=limit;d++){let a=R[d],M=0;for(let x of a)M=Math.max(M,x);maxs.push(M);if(a[0]>1)throw Error('original left half-gap wall');if(M<=1&&D<0)D=d;if(d===limit)break;const b=new Uint16Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i+1]-a[i]);R.push(b);}
if(D<0)throw Error("ordinary rail not cooled");let hist={},bad=[],hot=[],zeroOnly=[],unsafe=[],maxDelay=0,ex=null,records=[];
let A=new Uint16Array(limit+2),B=new Uint16Array(limit+2);
for(let k=0;k<g.length-1;k++){
 // merge gaps g[k],g[k+1] -> remove prime P[k+1]
 let j0=k,j1=k,A0=A,B0=B;A0[0]=g[k]+g[k+1];let cooled=-1,first=-1,lastHot=-1;
 for(let d=0;d<=limit;d++){
  let M=0,N=g.length-1-d;
  for(let j=0;j<=j1-j0;j++)if(A0[j]>M)M=A0[j];
  if(j0===0&&A0[0]>1&&first<0)first=d;
  if(M>1)lastHot=d;if(d>=D&&M<=1){cooled=d;break}
  if(d===limit||N<=1)break;
  let a=Math.max(0,j0-1),b=Math.min(j1,N-2);
  for(let j=a;j<=b;j++){let x=j<j0?R[d][j]:A0[j-j0],y=j+1>j1?R[d][j+2]:A0[j+1-j0];B0[j-a]=Math.abs(x-y)}
  [A0,B0]=[B0,A0];j0=a;j1=b;
 }
 records.push([P[k+1],k+1,lastHot+1,first]); if(first>=0)hot.push([P[k+1],first,cooled]);
 if(cooled<0)bad.push([P[k+1],first]);
 else {hist[cooled]=(hist[cooled]||0)+1;if(cooled>maxDelay){maxDelay=cooled;ex=[P[k+1],k]}}
 if(first<0&&cooled<0)unsafe.push(P[k+1]);
}
return{X,primes:P.length,D,maxs:maxs.slice(0,D+3),hist,bad,hot,unsafe,maxDelay,ex,records}
}

function packing(records){const b=records.filter(r=>r[3]<0),C=[...new Set(b.map(r=>r[2]))],list=new Map(C.map(x=>[x,[]])),len=new Int32Array(b.length),prev=len.slice(); let best=0;for(let i=0;i<b.length;i++){let [p,j,d]=b[i],went=-1;for(const e of C){const a=list.get(e);let L=0,R=a.length,T=j-Math.max(d,e)-2;while(L<R){const mid=(L+R)>>1;if(b[a[mid][0]][1]<=T)L=mid+1;else R=mid}if(L&& (went<0||len[a[L-1][1]]>len[went]))went=a[L-1][1];}len[i]=went<0?1:len[went]+1;prev[i]=went;const a=list.get(d);a.push([i,a.length&&len[a.at(-1)[1]]>=len[i]?a.at(-1)[1]:i]);if(len[i]>len[best])best=i;}const p=[];let i=best;while(i>=0){p.push(b[i]);i=prev[i]}p.reverse();const freq={};for(const [,,d] of p)freq[d]=(freq[d]??0)+1;return {long:p.length,first:p.slice(0,3),last:p.slice(-3),maxD:Math.max(...p.map(x=>x[2])),freq,chosen:p.map(x=>x[1])};}
const data=census(1000000,114);
if(data.bad.length || JSON.stringify(data.hot)!=="[[5,0,94],[7,1,94],[11,2,94],[23,6,94]]")throw Error("census");
const pp=packing(data.records);
if(pp.long!==3615||pp.maxD!==64)throw Error("packing");
const pick=new Set(pp.chosen),N=1000000,S=new Uint8Array(N+1),P=[];
for(let i=2;i<=N;i++)if(!S[i]){if(i>2)P.push(i);for(let j=i*i;j<=N;j+=i)S[j]=1;}
const Q=P.filter((_,i)=>!pick.has(i));let aa=Uint16Array.from(Q.slice(1),(p,i)=>(p-Q[i])/2);
let depth=0;
for(;;depth++){
 if(aa[0]>1)throw Error("hot wall");
 if(aa.every(x=>x<=1))break;
 const bb=new Uint16Array(aa.length-1);
 for(let i=0;i<bb.length;i++)bb[i]=Math.abs(aa[i+1]-aa[i]);
 aa=bb;
}
if(depth!==64||Q.length!==74882)throw Error("literal replay");
console.log(pp.long,depth,Q.length);
```
