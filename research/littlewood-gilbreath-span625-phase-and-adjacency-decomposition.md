# Same-phase sieving versus adjacency in the actual-prime span-625 frontier

Follow-up to the [actual frontier](https://github.com/eliottcassidy2000/math/blob/2e9cbb8a84fc00a4bd6a8361825837d65e52d946/research/littlewood-gilbreath-span625-actual-prime-frontier-to-billion.md) and [four-prime admissible carrier](https://github.com/eliottcassidy2000/math/blob/6083c767538dc6df63aff29329c0595e446c03e5/research/shannon-gilbreath-all-cap-shortest-carrier-four-prime-core.md). Fix each actual root x≡527 (mod 1155) with prime endpoints x and x+1250, both ≤10^9. Let g be the block's actual maximum half-gap. Compare three quantities at exactly that cap:

- b: shortest carrier using odd sites that survive 3,5,7,11,13,17,19,23 in the **actual root phase**;
- s: shortest carrier using only actual prime sites, allowing omission;
- n: length of the entire consecutive-prime block, with neither omissions nor invented sites.

Then b≤s≤n. The exact decomposition is n−b=(s−b)+(n−s): extra sieve removals versus requiring adjacency. This does not compare two different phase choices.

## Finite results

* Replaying all 25,292 blocks, the minimum of n−b is still 27, exactly twice. At x=498553967 the lengths are (b,s,n)=(18,23,45). At x=723843647 they are (22,27,49). Thus at both closest witnesses even perfect primality information costs only five extra sites, while adjacency costs 22.
* The smallest n−s across all blocks is 22, on three blocks. One is x=236380517, with (b,s,n)=(30,36,58) and g=24. Thus no block is already a shortest carrier even after filtering to actual primes.
* On 291 blocks, s=b: complete prime filtering does not raise the optimal cardinality at all. For x=575717 one still needs 98 sites for the true block, even though either sieve yields a 16-site optimum at its cap g=45. Equal cardinalities do not imply identical carriers.
* By root decade, minimum adjacency costs are 97,65,52,27,27,22 for decades 10^3,…,10^8 (sample sizes 2,8,55,365,2817,22045).

The ordered-reach analogy is a shortest path in the line graph of sites, with an edge for any forward jump of at most g. Advancing to the farthest eligible next site always minimizes jumps: its i-th endpoint is at least as far as any competing i-th endpoint by induction (reaching the finish early is allowed). We independently check witness lengths by dynamic programming over **all** allowable incoming edges and direct trial division. The observed quantitative gap is finite. This only rules out confusing the minimized reach statistic with consecutive-prime adjacency; it neither asserts a uniform defect nor bounds the first-column absolute differences.

## Replay

```js
function scan(N){

const small=new Uint8Array(1+Math.floor(Math.sqrt(N)));
let ps=[];
for(let p=3;p<small.length;p+=2)if(!small[p]){ps.push(p);for(let j=p*p;j<small.length;j+=2*p)small[j]=1;}
const hist=new Map();let tot=0;
function greedy(B,g){let n=1,i=0;while(i<B.length-1){let j=i;while(j+1<B.length&&B[j+1]-B[i]<=g)j++;if(i===j)return Infinity;i=j;n++;}return n;}
const best={phase:null,full:null,wheel:null},decades={}, counts={};
const core=[3,5,7,11,13,17,19,23];
function improve(name,key,row){if(!best[name]||key<best[name][0])best[name]=[key,1,row];else if(key===best[name][0])best[name][1]++;}
function add(g,n,q,P){
 const B=Array.from({length:626},(_,i)=>i).filter(i=>core.every(p=>(q+2*i)%p!==0||q+2*i===p));
 let b=greedy(B,g),s=greedy(P,g);
 let d=Math.floor(Math.log10(q));let R=decades[d]??={count:0,minPhase:Infinity,minFull:Infinity,maxPhaseLift:0,maxSavings:0};
 R.count++;R.minPhase=Math.min(R.minPhase,n-b);R.minFull=Math.min(R.minFull,n-s);R.maxPhaseLift=Math.max(R.maxPhaseLift,b);R.maxSavings=Math.max(R.maxSavings,n-s);
 improve("phase",n-b,[q,g,n,b,s]);improve("full",n-s,[q,g,n,b,s]);improve("wheel",s-b,[q,g,n,b,s]);counts[n-s]=(counts[n-s]??0)+1;
}
const span=8000000;
for(let lo=1;lo<=N;lo+=span){
 let last=Math.min(lo+span-1,N-1250),hi=Math.min(N,last+1250);
 if(last<lo)break;
 let a=new Uint8Array(((hi-lo)>>1)+1);
 for(let p of ps){if(p*p>hi)break;let start=Math.max(p*p,Math.ceil(lo/p)*p);if(!(start&1))start+=p;for(let j=(start-lo)>>1;j<a.length;j+=p)a[j]=1;}
 let q=527+Math.max(0,Math.ceil((lo-527)/2310))*2310;
 for(;q<=last;q+=2310){const x=(q-lo)>>1,y=x+625;if(a[x]||a[y])continue;
  let t=x,n=1,g=0,P=[0];for(let j=x+1;j<=y;j++)if(!a[j]){g=Math.max(g,j-t);t=j;n++;P.push(j-x);}
  tot++;add(g,n,q,P);
 }
}
return {N,tot,best,decades,counts};
}

const r=scan(1000000000);
if(r.tot!==25292||JSON.stringify(r.best)!=="{\"phase\":[27,2,[498553967,39,45,18,23]],\"full\":[22,3,[236380517,24,58,30,36]],\"wheel\":[0,291,[575717,45,98,16,16]]}")throw Error("census");
const independently=q=>{const C=[3,5,7,11,13,17,19,23],A=Array.from({length:626},(_,i)=>q+2*i),p=A.filter(x=>{for(let j=3;j*j<=x;j+=2)if(x%j===0)return false;return true}),g=Math.max(...p.slice(1).map((x,j)=>(x-p[j])/2)),d=a=>{let D=a.map(()=>1e6);D[0]=1;for(let i=1;i<a.length;i++)for(let j=i-1;j>=0&&a[i]-a[j]<=2*g;j--)D[i]=Math.min(D[i],D[j]+1);return D.at(-1)};return [q,g,p.length,d(A.filter(x=>C.every(j=>x%j||x===j))),d(p)]};
const fixtures=[[498553967,39,45,18,23],[723843647,32,49,22,27],[236380517,24,58,30,36],[575717,45,98,16,16],[5147,16,149,45,46]];
for(const row of fixtures)if(JSON.stringify(independently(row[0]))!==JSON.stringify(row))throw Error("witness");
```
