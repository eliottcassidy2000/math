# Exact Rule-90 prefix obstruction on optimal prime carriers

The [same-phase adjacency census](https://github.com/eliottcassidy2000/math/blob/b6066082c044b76e3db3f795e33febe5dd629684/research/littlewood-gilbreath-span625-phase-and-adjacency-decomposition.md) found 291 blocks where restricting a cap-optimal small-prime-wheel carrier to actual primes costs no extra sites. Here we retain **every** length-minimizing actual-prime path, not one greedy choice. In only **4 of 291 blocks** can any such path reproduce even the shared-depth parity prefix of the full consecutive tape's leading edge under iterated absolute differences of half-gaps. The four have respectively 2,6,6,146 matching paths; overall it is **160 matches among 51,200 optimal paths**. This is not a random model; the scan ranges over the same fixed root class and endpoint cutoff as the linked census.

| Prime root | Actual half-gap cap | Full sites | Minimum sites | Optimal paths | Same left-edge parity |
|---:|---:|---:|---:|---:|---:|
| 191390957 | 69 | 77 | 11 | 102 | 2 |
| 617112407 | 78 | 61 | 10 | 72 | 6 |
| 962452787 | 63 | 55 | 12 | 96 | 6 |
| 975190127 | 103 | 48 | 8 | 1251 | 146 |

The deepest failed alignment is the smallest root, 575717. There are 3480 optimal paths, 28 agreeing through the first ten left-edge entries, and zero agreeing at entry eleven. In 76 blocks not even the first entry can match on any minimum path.

## Exact reduction

At absolute-difference depth k (starting at depth 0 on the half-gap row), the leftmost value mod 2 is the Pascal weighted sum of the first k+1 half-gap parities. The coefficient of entry k is 1. The first d leading parities therefore match if and only if the first d half-gap parities match, by triangular inversion. They are also equivalent to matching the first d visited prime residues mod 4 along the two tapes, since both start at the same root. This equivalence does not recover the actual half-gap sizes or show that an omitted prime is composite.

On the DAG of actual prime sites, put an edge wherever the cap permits the jump. Compute distance d_i and optimal continuation multiplicity W_i to the terminal site. Keep arcs i→j with d_i=d_j+1. Propagate a forward integer count along those arcs only when the current half-gap parity matches that step's prescribed true parity. After each layer, summing forward count at i times W_i counts all optimal paths that read that whole prefix. A zero at one depth stays zero at every deeper depth. Independent checks on both failure examples and all four positives directly enumerate all length-minimal paths and build their integer absolute-difference arrays, reducing only the final answers mod 2.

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
let cases=[],histogram={},sums=[0n,0n];
function check(P,g){
 const n=P.length,dist=Array(n).fill(n),ways=Array(n).fill(0n);dist[n-1]=0;ways[n-1]=1n;
 for(let i=n-2;i>=0;i--)for(let j=i+1;j<n&&P[j]-P[i]<=g;j++){let d=dist[j]+1;if(d<dist[i]){dist[i]=d;ways[i]=0n;}if(d===dist[i])ways[i]+=ways[j];}
 let memo=new Map([[0,1n]]),longest=0,trail=[ways[0].toString()];
 for(let k=0;k<dist[0];k++){let z=new Map(),weight=0n,bit=(P[k+1]-P[k])&1;
 for(let [i,a] of memo)for(let j=i+1;j<n&&P[j]-P[i]<=g;j++)if(dist[j]+1===dist[i]&&((P[j]-P[i])&1)===bit){z.set(j,(z.get(j)??0n)+a);weight+=a*ways[j];}
 trail.push(weight.toString());memo=z;if(z.size)longest=k+1;else break;
 }
 return [dist[0],longest,ways[0],memo.get(n-1)??0n,trail];
}
function add(g,n,q,P){
 const B=Array.from({length:626},(_,i)=>i).filter(i=>core.every(p=>(q+2*i)%p!==0||q+2*i===p));
 const b=greedy(B,g),s=greedy(P,g);if(b!==s)return;
 const [d,l,a,c,trail]=check(P,g);if(d+1!==s)throw Error("DAG");
 const k=c?"match":l;
 histogram[k]=(histogram[k]??0)+1;sums[0]+=a;sums[1]+=c;
 cases.push([q,g,n,s,l,a.toString(),c.toString(),trail]);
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
return {N,tot,histogram,sums:sums.map(String),cases};
}

const r=scan(1000000000);
if(r.tot!==25292||r.cases.length!==291||r.sums.join()!=="51200,160"||JSON.stringify(r.histogram)!=="{\"0\":76,\"1\":73,\"2\":49,\"3\":32,\"4\":17,\"5\":15,\"6\":12,\"7\":6,\"8\":3,\"9\":3,\"10\":1,\"match\":4}")throw Error("census");
const independent=(root,g,n0)=>{function isP(x){for(let k=3;k*k<=x;k+=2)if(x%k===0)return false;return true}let P=Array.from({length:626},(_,j)=>root+2*j).filter(isP);function edge(X){let A=X.slice(1).map((x,j)=>(x-X[j])/2),e=[];while(A.length){e.push(A[0]&1);A=A.slice(1).map((x,j)=>Math.abs(x-A[j]));}return e}let ref=edge(P),cnt=0,match=0,long=0;function walk(i,L){if(L.length===n0){if(i!==P.length-1)return;const v=edge(L);let j=0;while(j<v.length&&v[j]===ref[j])j++;long=Math.max(long,j);cnt++;match+=+(j===v.length);return}if(P.at(-1)-P[i]>2*g*(n0-L.length))return;for(let j=i+1;j<P.length&&P[j]-P[i]<=2*g;j++)walk(j,L.concat(P[j]));}walk(0,[root]);return [cnt,match,long]};
for(const [root,cap,n,record] of [[575717,45,16,[3480,0,10]],[24650537,53,14,[18,0,0]],[191390957,69,11,[102,2,10]],[617112407,78,10,[72,6,9]],[962452787,63,12,[96,6,11]],[975190127,103,8,[1251,146,7]]])if(independent(root,cap,n).join()!==record.join())throw Error("independent replay");
```
