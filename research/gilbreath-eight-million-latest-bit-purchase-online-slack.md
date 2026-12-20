# Exact online purchase times for the two row-174 bits

[Euler's online eight-million certificate](https://github.com/eliottcassidy2000/math/blob/ffc491b4196fcd44b8b59ea109d3217eee9e98d1/research/euler-eight-million-online-row174-seven-tests-two-arriving-bits.md) acquires both interval bits when their right endpoints first arrive. They can be held back until the exact first affected output arrives, with no future bands and no weakening of the deadline.

| Bit's controlling cut | First prefix needing that bit | Slack after the cut arrives | First bad cell and possible height |
|---:|---:|---:|---|
| 5,417,988 | **5,418,153** | 165 arrivals | 5,417,978: 5 |
| 6,957,867 | **6,957,875** | 8 arrivals | 6,957,700: 2 |

The cut and output indices are zero-based; a prefix length is its number of supplied raw half-gaps. The second first-need time is with the first bit already acquired.

## Exact comparison of open prefix languages

The two pinned windows have forced left cuts 5415500 and 6956000, reached from the initial prime by the original seven-test wheel. In the first the filtered layer lies in the singleton-delimited block [5417987,5417989); its relative-position layers are [0], [−1,0], [0]. In the second the block is [6957865,6957868); its layers are [0], [0,1], [−1,0], [0]. The layer filter changes no path choices outside its own block; if the prefix ends within the block, older blocks are still independent of it. In particular a row cell that can change upon removing a filter has its raw window intersecting that block.

Hold back the relevant filter and replay **each open prefix separately**, not just the backward-pruned full window. A row-174 cell uses 175 raw half-gaps. For the first segment restart at the forced layer 5417809, and for the second at 6957692. These are early enough to cover every row-174 cell whose cone intersects the edited block from the moment the bit could first be asked. The replay includes every endpoint reachable at that exact prefix and no future paths. No row-174 cell in these local windows becomes nonbinary before the two times displayed. All cells outside the block's influence already agree by the online certificate with the filter included. Thus the two retrospective queries can be made at their first-need times instead of at their cut times.

The pure bad swaps realize the displayed first bad cells, with exactly the same coarse tape and prior answers. Before its controlling cut arrives, an interval cannot distinguish either swap: that swap changes the cumulative sum only at that one cut, while a query observes sums ending no later than the current append. This allows a timing bound sharper than a mere final-prefix bit count.

## At most one check per append: sharp fault capacity

Suppose an online observer may make at most **one distinct interval query per arriving band** and must maintain the common binary row at depth at most 174 after each append (after that append's query, if any). With t silently wrong reports and e announced erasures in the full stream, the same two-cut strategy works **iff \(2t+e+1\le9\)**. An interval may use any already arrived endpoints.

For sufficiency, query each controlling cut against distinct previously forced neutral cuts, one check per append, until it has \(2t+e+1\) redundant checks (one may decide as soon as the transcript permits). They are repetitions of the same displacement comparison, but not repetitions of a physical interval. The first block supplies 166 query slots from arrival through deadline, the second just nine. The seven-band initial exact prefix plus additional forced early layers supplies enough neutral endpoints. The cuts' distinct windows do not contend for any slot. The delayed no-query replay keeps row 174 certified before the checks are needed. For necessity choose the true tape and the second pure bad swap. All probes before arrival 6957867 give the same true answers on them, even if the observer receives full exact interval sums. There are only nine distinguishing-attempt slots by the required prefix 6957875. If \(2t+e+1>9\), an adversary can erase up to e distinguishing reports and allocate the remaining conflicts between the two tapes, giving a common transcript despite one row being wrong. The causality condition is essential: without the one-query-per-append constraint the final-prefix fault budgets are different.

## Replay

The initial primes in the script are actual fixture data only to generate the bands and index the relative shifts; both restart positions are first verified to be singleton in the linked forward scan. The already established seven-test scan from 3 forces the two initial window cuts. The local restart uses an inferred position, not an extra observation.

```js
const audit = ()=>{
const q=[3,5,7,11,13,61,151],lim=124000000,P=new Int32Array(6959501),S=new Uint8Array((lim>>1)+1);let j=0;
for(let p=3;p<lim&&j<P.length;p+=2)if(!S[p>>1]){P[j++]=p;if(p*p<lim)for(let v=p*p;v<lim;v+=2*p)S[v>>1]=1;}
if(j!==P.length)throw Error("sieve");
const bound=x=>x<3?x:3+4*((x-3)>>2)+((x-3)&1);
function graph(a,b){
 let L=[[0]],raw=[],gaps=[];
 for(let k=a;k<b;k++){let h=(P[k+1]-P[k])/2,l=bound(h),u=h<3?l:l+2;raw.push(h);gaps.push(l===u?[l]:[l,u]);
  let nxt=new Set;for(const v of L.at(-1))for(const z of gaps.at(-1)){let w=v+(z-h)/2,p=P[k+1]+4*w;if(q.every(x=>x===p||p%x))nxt.add(w);}L.push([...nxt].sort((a,b)=>a-b));}
 return {L,raw,gaps};
}
function evalDepth(A,raw,gaps,D){
const n=raw.length;A=A.map(z=>z.slice());for(let i=n-1;i>=0;i--)A[i]=A[i].filter(v=>gaps[i].some(t=>A[i+1].includes(v+(t-raw[i])/2)));
const L=[],x=raw.slice();for(let j=0,i=1;i<=n;i++)if(i===n||A[i].length===1){let paths=[];function walk(k,v,w){if(k===i){paths.push(w);return;}for(const t of gaps[k]){const h=v+(t-raw[k])/2;if(A[k+1].includes(h))walk(k+1,h,w.concat(t));}}walk(j,A[j][0],[]);L.push({j,i,paths});j=i;}
const dd=[],map=new Map(),memo=new Map();
function mk(v,c){if(c.every(x=>x===c[0]))return c[0];let s=v+":"+c.join();if(!map.has(s)){map.set(s,256+dd.length);dd.push([v,c,Math.max(...c.map(h=>h<256?h:dd[h-256][2]))]);}return map.get(s);}
function op(x,y){if(x===y)return 0;if(x>y)[x,y]=[y,x];if(y<256)return y-x;const key=x*4294967296+y;if(memo.has(key))return memo.get(key);const X=dd[x-256],Y=dd[y-256],v=Math.min(X?.[0]??Infinity,Y?.[0]??Infinity);const z=mk(v,L[v].paths.map((_,p)=>op(X?.[0]===v?X[1][p]:x,Y?.[0]===v?Y[1][p]:y)));memo.set(key,z);return z;}
for(let v=0;v<L.length;v++){let z=L[v];for(let i=z.j;i<z.i;i++)x[i]=mk(v,z.paths.map(w=>w[i-z.j]));}
for(let t=1;t<=D;t++){memo.clear();for(let j=0;j<n-t;j++)x[j]=op(x[j],x[j+1]);}
let hot=[];for(let j=0;j<n-D;j++){const h=x[j]<256?x[j]:dd[x[j]-256][2];if(h>1)hot.push([j,h]);}
return hot;
}
const out=[];
for(const [aa,B] of [[5415500,5417988],[6956000,6957867]]){
 let p=graph(aa,B+230),j=B-175-aa;while(p.L[j].length!==1)j--;
 let a=aa+j,A=p.L.slice(j),raw=p.raw.slice(j),gaps=p.gaps.slice(j);
 let u=B-a-1;while(A[u].length!==1)u--; let v=B-a+1;while(A[v].length!==1)v++;
 let vals=[];for(let n=B-a;n<=B-a+210;n++){let h=evalDepth(A.slice(0,n+1),raw.slice(0,n),gaps.slice(0,n),174);if(h.length){vals.push([a+n,h.map(([i,v])=>[a+i,v]),A[n]]);break;}}
 out.push({a,B,block:[a+u,a+v],local:A.slice(u,v+1),vals});
}
return out;
};
const out=audit();if(String(out.map(x=>x.vals[0][0]))!=='5418153,6957875'||String(out.map(x=>x.a))!=='5417809,6957692')throw Error(JSON.stringify(out));
```

The [two-cut final-prefix fault laws](https://github.com/eliottcassidy2000/math/blob/97294f511f25bb83acfd662c76a9eb69159b8cd4/research/gilbreath-eight-million-two-seam-sharp-adaptive-noise-law.md) are complementary: they price total checks but do not account for when the information first becomes available. This remains a finite statement about the actual tape.
