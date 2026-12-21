# Cap-six arithmetic crown beyond one trillion: a seventh accepted tape

I extended [Gauss's full twenty-tape phase scan](https://github.com/eliottcassidy2000/math/blob/df613ffc25d47f7320f801fc9351b7a1a14112f8/research/gauss-gilbreath-cap-six-full-phase-torsion-and-prime-scan.md) from 110 million through 440 million roots, using its exact progression sieve. In [Littlewood's partial-board calculation](https://github.com/eliottcassidy2000/math/blob/bbc279acbfbf71659177b2200967bf6541fd2df4/research/littlewood-gilbreath-actual-crown-board-two-missing-torsion-tapes.md) there were six distinct accepted consecutive-prime tapes through 200 million roots, with exactly one pair of remaining words that could complete the torsion. There is now a seventh distinct accepted tape and two different shortest completions.

The last tested root is 1,016,399,997,961 in the phase 271 mod 2310. The five exact hits after Gauss's cutoff are below; the first three recover Littlewood's shared range.

```
root             half-gaps   fourth row
328201591681     5423435436  111111
333129091951     5423615436  111111
342251757811     3245633436  111111
580478809951     5423633436  111111
729865468141     3245615436  131111
```

The new accepted root 580,478,809,951 supplies prefix 5423 with suffix 633436 and label 2. The late rejected root repeats the known rejected word, rather than giving a new accepted edge. Direct trial division over every integer of each listed interval confirms that these are consecutive primes and not just primes at prescribed positions.

Two more roots hit prescribed-site tests but not adjacency. At 634,428,515,761 the full fourth row is 1010011, and at 750,609,051,001 it is 1012231. Each has all sites of two shorter templates, with different choices of deleting one of +36 and +40. Their actual prime words are respectively 32454233436 and 32454215436, neither in the twenty-tape parity phase.

## Exact integral completion at the new frontier

The seven distinct accepted edges form a spanning tree on the four prefix and four suffix names. Regard labels 1 and 2 as the two surviving generators after quotienting the shared translate and label zero. Up to sign the cycle relations added by the remaining edges are

```
3263453436    (1,1)
3263615436    (−1,2)
3245453436    (−1,2)
3245435436    (0,0)
3623615436    (0,0).
```

These relations are obtained by subtracting the signed label count on the existing tree path from the added edge label. The tree pivots are all units. A single added edge therefore cannot introduce torsion. The determinant of the two distinct nonzero vectors is 3 and each vector is primitive. So order-three torsion is present in a completion **exactly** when it includes 3263453436 and at least one of 3263615436 and 3245453436. Even-order torsion cannot be produced by any completion retaining the seven verified edges. This does not realize either completion among consecutive primes.

## Standalone replay

The first table gives the start index, last root, and count of roots surviving the six shared prime positions in each added batch:
```
110000000 317624997961 967
137500000 381149997961 859
165000000 444674997961 860
192500000 508199997961 775
220000000 571724997961 752
247500000 635249997961 773
275000000 698774997961 726
302500000 762299997961 700
330000000 825824997961 738
357500000 889349997961 703
385000000 952874997961 679
412500000 1016399997961 689
```

The progression sieve below is adapted from Gauss's cited source. All indices and modular arithmetic stay in the exact integer range of JavaScript Numbers. The literal interval audit is independent of the masks and tests every integer, then computes the fourth row by absolute differences. The final check recomputes the cycle vectors and completion data.

```js
function sweep(start,N){
const B=271,M=2310,A=[[0,6,10,22,28],[0,6,10,18,28],[0,6,18,22,28]],C=[[28,36,46,52,60,66,78],[28,40,42,52,60,66,78],[28,40,46,52,60,66,78]];
const W=[0,6,10,12,18,22,28,36,40,42,46,52,60,66,76,78],keys=["0,6,10,18,28,36,42,52,60,66,78","0,6,10,22,28,36,42,52,60,66,78","0,6,18,22,28,36,42,52,60,66,78","0,10,18,22,28,36,42,52,60,66,78","0,6,10,18,28,40,42,52,60,66,78","0,6,10,22,28,40,42,52,60,66,78","0,6,18,22,28,40,42,52,60,66,78","0,10,18,22,28,40,42,52,60,66,78","0,6,10,18,28,36,46,52,60,66,78","0,6,10,22,28,36,46,52,60,66,78","0,6,18,22,28,36,46,52,60,66,78","0,10,18,22,28,36,46,52,60,66,78","0,6,10,18,28,40,46,52,60,66,78","0,6,10,22,28,40,46,52,60,66,78","0,6,18,22,28,40,46,52,60,66,78","0,10,18,22,28,40,46,52,60,66,78","0,6,12,18,28,36,40,52,60,66,76,78","0,10,12,18,28,36,40,52,60,66,76,78","0,6,12,22,28,36,40,52,60,66,76,78","0,10,12,22,28,36,40,52,60,66,76,78"],common=[0,28,52,60,66,78];
const X=B+M*(start+N-1),cap=Math.floor(Math.sqrt(X+78)),mark=new Uint8Array(cap+1),mask=new Uint8Array(N),pr=[],hits=[],r=Array(20).fill(0),u=r.slice();
function inv(a,b){let r=a,s=b,x=1,z=0;while(s){let q=Math.floor(r/s);[r,s]=[s,r-q*s];[x,z]=[z,x-q*z]}return (x%b+b)%b}
for(let p=2;p<=cap;p++)if(!mark[p]){
 if(p*p<=cap)for(let z=p*p;z<=cap;z+=p)mark[z]=1;
 pr.push(p);if(M%p===0)continue;const z=inv(M,p),st=start%p;
 for(const w of common){let j=((p-(B+w)%p)*z)%p-st;if(j<0)j+=p;if((start+j)*M+B+w===p)j+=p;for(;j<N;j+=p)mask[j]=1;}
}
let survivors=0;
function prime(n){for(const p of pr){if(p*p>n)return true;if(n%p===0)return n===p;}return true}
for(let j=0;j<N;j++)if(!mask[j]){
 survivors++;const root=B+M*(start+j),live=W.filter(w=>common.includes(w)||prime(root+w)),key=live.join(',');
 for(let i=0;i<20;i++){const k=keys[i];if(k===key){r[i]++;u[i]++;hits.push([i,root,[]]);}else if(live.length>k.split(',').length&&k.split(',').every(w=>live.includes(+w))){u[i]++;hits.push([i,root,live.filter(w=>!k.split(',').includes(w+''))]);}}
}
return {start,N,X,survivors,r,u,hits};
}
const thisScan=[[110000000,317624997961,967],[137500000,381149997961,859],[165000000,444674997961,860],[192500000,508199997961,775],[220000000,571724997961,752],[247500000,635249997961,773],[275000000,698774997961,726],[302500000,762299997961,700],[330000000,825824997961,738],[357500000,889349997961,703],[385000000,952874997961,679],[412500000,1016399997961,689]];
const exact=[[3,328201591681],[7,333129091951],[12,342251757811],[15,580478809951],[4,729865468141]];
let actual=[];
for(const [start,X,n] of thisScan){
 const a=sweep(start,27500000);
 if(a.X!==X||a.survivors!==n)throw Error("sieve mismatch");
 for(const [i,r,missing] of a.hits)if(!missing.length)actual.push([i,r]);
}
if(JSON.stringify(actual)!==JSON.stringify(exact))throw Error("new hits");
const keys=["0,6,10,18,28,36,42,52,60,66,78","0,6,10,22,28,36,42,52,60,66,78","0,6,18,22,28,36,42,52,60,66,78","0,10,18,22,28,36,42,52,60,66,78","0,6,10,18,28,40,42,52,60,66,78","0,6,10,22,28,40,42,52,60,66,78","0,6,18,22,28,40,42,52,60,66,78","0,10,18,22,28,40,42,52,60,66,78","0,6,10,18,28,36,46,52,60,66,78","0,6,10,22,28,36,46,52,60,66,78","0,6,18,22,28,36,46,52,60,66,78","0,10,18,22,28,36,46,52,60,66,78","0,6,10,18,28,40,46,52,60,66,78","0,6,10,22,28,40,46,52,60,66,78","0,6,18,22,28,40,46,52,60,66,78","0,10,18,22,28,40,46,52,60,66,78","0,6,12,18,28,36,40,52,60,66,76,78","0,10,12,18,28,36,40,52,60,66,76,78","0,6,12,22,28,36,40,52,60,66,76,78","0,10,12,22,28,36,40,52,60,66,76,78"];
const old=[[14,2420506051],[11,93181304641],[7,93592581661],[17,94315057261],[1,118168431421],[1,128844941881],[4,224845326361]];
function audit(hit){
const max=Math.floor(Math.sqrt(Math.max(...hit.map(([,r])=>r))+78)),p=[],flag=new Uint8Array(max+1);
for(let a=2;a<=max;a++)if(!flag[a]){p.push(a);for(let j=a*a;j<=max;j+=a)flag[j]=1;}
const isPrime=n=>{for(let d of p){if(d*d>n)break;if(n%d===0)return n===d;}return n>=2;};
function fourth(w){let a=[...w].map(Number);for(let i=0;i<4;i++)a=a.slice(1).map((v,j)=>Math.abs(v-a[j]));return a.join("");}
return hit.map(([i,r])=>{let a=[];for(let j=0;j<=78;j++)if(isPrime(r+j))a.push(j);if(a.join()!=keys[i]||r%2310!==271)throw Error([i,r,a]);let w=a.slice(1).map((v,j)=>(v-a[j])/2).join("");return [i,r,w,fourth(w)];});
}
const rowsChecked=audit([...old,...exact]);
const table=[[1,2,-1,0],[2,-1,1,1],[-1,1,2,-1],[0,1,2,2]];
const rows=["3263","3245","3623","5423"],cols=["453436","615436","633436","435436"];
const accepted=table.flatMap((R,i)=>R.flatMap((z,j)=>z<0?[]:[{i,j,z,word:rows[i]+cols[j],index:[8,4,12,0][j]+[1,0,2,3][i]}]));
function seam(L){
 let A=Array.from({length:8},()=>[]);for(let {i,j,z} of L){let v=[+(z===1),+(z===2)];A[i].push([j+4,v]);A[j+4].push([i,v.map(a=>-a)]);}
 let V=Array(8).fill(null),C=[];for(let v=0;v<8;v++)if(V[v]===null){V[v]=[0,0];let Q=[v];for(let a of Q)for(let [b,w] of A[a]){
 let z=V[a].map((x,j)=>x+w[j]);if(V[b]===null){V[b]=z;Q.push(b);}else{let y=z.map((x,j)=>x-V[b][j]);if(y.some(Boolean))C.push(y);}
 }}
 const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);let g=0,D=0;
 for(let [a,b] of C){g=gcd(g,a);g=gcd(g,b);for(let [x,y] of C)D=gcd(D,a*y-b*x);}
 return {rank:D?2:g?1:0,torsion:D?(g===1?[D]:[g,D/g]):g?[g]:[],C};
}

function gapReport(indices){
 const A=accepted.filter(x=>indices.includes(x.index)),B=accepted.filter(x=>!indices.includes(x.index));
 let need={};
 for(let m=0;m<1<<B.length;m++){
  let J=B.filter((_,i)=>m>>i&1),out=seam([...A,...J]);
  let d=out.torsion.reduce((a,b)=>a*b,1);if(d<2)continue;
  if(!need[d]||need[d][0]>J.length)need[d]=[J.length,[]];
  if(need[d][0]===J.length)need[d][1].push(J.map(x=>x.word));
 }
 return {present:A.map(x=>x.word),missing:B.map(x=>x.word),smith:seam(A),need};
}
const I=rowsChecked.filter(x=>x[3]==="111111").map(x=>x[0]);
const report=gapReport(I);
if(report.present.length!==7||report.smith.torsion.length||JSON.stringify(report.need)!==
  '{"3":[2,[["3263453436","3263615436"],["3263453436","3245453436"]]]}')throw Error("completion");
console.log(rowsChecked,report);
```
