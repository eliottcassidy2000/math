# Exact row 110 with zero raw magnitude queries

This finishes the finite coarse-seed target using [Weil's linked prefix wheel](https://github.com/eliottcassidy2000/math/blob/e83a18ddb1dc84b61c150000f76bcb3f9fc60d10/research/weil-gilbreath-row110-wheel-prefix-2497-online-reads.md) and retains the exact local path correlations all the way to the seed. The only supplied measurements are the standard four-wide half-gap bands and parities for the first 262,144 gaps, and the starting prime 3. No internal or final prime position is supplied, no raw magnitude query is made, and no promise that the alternative paths are consecutive primes is used. The finite divisibility panel is all odd test primes through 1021 plus **1223**.

Every compatible wheel path gives the identical entire row 110, the earlier leading wall, parity-lane caps (2,1), and a fully binary row by 112. This is a finite certificate, not a proof of indefinite renewal. Full arithmetic sieve is not used by the candidate verifier; the sieve in fixture() constructs the given coarse observation record from the actual prime data.

## Decompose the linked path space at its forced positions

Use Weil's k_t register, where candidate position at layer t is b_t+4k_t with b_t determined by the lower gaps. Forward and backward reachability give exact surviving positions. Every singleton layer separates choices on its left and right, so all paths factor into independent finite blocks between singleton layers. Recover each block's entire path list (on the actual wheel through 1021, 853 blocks have two choices and 15 have three). Fixed raw gaps outside them are uniquely inferred, not read.

Each ambiguous block of raw indices [a,b) may affect only seed output indices [a−110,b−1], clipped to the valid row range. Merge overlapping intervals into clusters. Output rows of distinct clusters do not depend on each other's choices, even if the raw tapes share correlated positions *within* a block. Enumerate the Cartesian product of all block paths in each cluster and fold the corresponding finite input window exactly to row 110. This is exact output projection, not an independent-box bound. With 1021 panel the biggest cluster has 768 paths and the total across clusters is only 4,322; no cap or omitted cluster was necessary.

The first ambiguous block starts at raw index 87,656, so the first 110 earlier rooted wall cones contain only forced exact raw values. Verify these directly from the canonical wheel path. A cluster with a singleton set of output words fixes all its seed cells. If a cluster has several output words, one may use a query chosen from its explicit path list to distinguish them.

## The single extra arithmetic test

With just odd primes through 1,021 there are 868 independent blocks and 478 seed clusters, and **exactly one cluster has nonconstant output**. It comprises two raw blocks:
- indices 224658–224659: possible gaps (3,5) or (5,3), starting at inferred prime 3,117,421;
- indices 224745–224746: possible gaps (3,6) or (5,4), starting at inferred prime 3,118,561.

One query at index 224658 gives 5 and certifies the entire seed, irrespective of the second block. It is necessary if keeping only the 1021 panel: the (3,5) branch genuinely survives the wheel and gives a different row110 output. But that branch requires the midpoint
    3,117,421 + 2*3 = 3,117,427 = 1223 * 2549.
Add the single modulus 1223 instead of querying the height. This is an arithmetic test chosen from the candidate path itself, not an observation of a true internal prime. After recomputing the whole linked graph there are 854 ambiguous blocks, 475 clusters, 4,088 total cluster paths, and **all 475 output sets are singletons** with no query. The biggest cluster still has 768 paths. The alternative raw tape is not fully recovered, but its entire row110 is.

The last two difference rows are folded from the common seed and checked binary. The reference actual prime last endpoint is 3,681,151; the graph infers a unique terminal state without being given that endpoint.

## Exact replay

```js
function fixture(N=262144){
 const T=new Uint8Array(3700000),P=[];
 for(let p=2;p<T.length&&P.length<N+2;p++)if(!T[p]){P.push(p);for(let k=p*p;k<T.length;k+=p)T[k]=1;}
 P.shift();if(P.at(-1)!==3681151)throw Error('sieve');
 const raw=Uint8Array.from({length:N},(_,i)=>(P[i+1]-P[i])/2);
 const lo=raw.map(x=>x<3?x:x-(((x-3)&2)?2:0)),hi=lo.map(x=>x<3?x:x+2);
 return {P,raw,lo,hi};
}


function exactWheel(Q,mode='query'){
 const {raw,lo,hi}=fixture(),N=raw.length,d=110,M=new Uint8Array(3+2*hi.reduce((a,b)=>a+b,0)+1).fill(1);for(let p of Q)for(let k=2*p;k<M.length;k+=p)M[k]=0;
 let base=3,L=[Int32Array.of(0)],pos=[3];for(let t=0;t<N;t++){base+=2*lo[t];pos.push(base);let u=hi[t]>lo[t],a=[];for(let k of L[t]){if(a.at(-1)!==k&&M[base+4*k])a.push(k);if(u&&M[base+4*(k+1)])a.push(k+1)}L.push(Int32Array.from(a))}
 let live=new Set(L[N]),A=lo.slice(),B=hi.slice();for(let t=N-1;t>=0;t--){let next=new Set,u=hi[t]>lo[t],a=false,b=false;for(let k of L[t]){if(live.has(k)){next.add(k);a=true}if(u&&live.has(k+1)){next.add(k);b=true}}if(u&&(!a||!b)){if(a)B[t]=A[t];else A[t]=B[t]}L[t]=Int32Array.from(next);live=next}
 let blocks=[],last=0,canonical=A.slice();for(let t=1;t<=N;t++)if(L[t].length===1){if(t-last>1){let opts=[],x=new Uint8Array(t-last);function dfs(i,k){if(i===t){opts.push(x.slice());return}if(L[i+1].includes(k)){x[i-last]=lo[i];dfs(i+1,k)}if(hi[i]>lo[i]&&L[i+1].includes(k+1)){x[i-last]=hi[i];dfs(i+1,k+1)}}dfs(last,L[last][0]);if(opts.length>1){blocks.push({a:last,b:t,opts,pos:pos[last]+4*L[last][0]});canonical.set(opts[0],last)}}last=t}
 if(last!==N||blocks[0].a<=d)throw Error("boundaries");
 let clusters=[];for(let p of blocks){let a=Math.max(0,p.a-d),b=Math.min(N-d-1,p.b-1),q=clusters.at(-1);if(q&&a<=q.b){q.b=Math.max(q.b,b);q.blocks.push(p)}else clusters.push({a,b,blocks:[p]})}
 function fold(x,t=d){let y=new Uint8Array(x.length),n=x.length;for(let i=0;i<t;i++){if(x[0]>1&&x.length===N)throw Error("wall");for(let j=0;j<n-1;j++)y[j]=Math.abs(x[j]-x[j+1]);[x,y]=[y,x];n--}return x.subarray(0,n)}
 let ref=fold(canonical.slice()),query=[],bad=[],max=0,paths=0;
 for(let c of clusters){let size=c.blocks.reduce((v,b)=>v*b.opts.length,1);max=Math.max(max,size);if(size>8192)throw Error("cluster");
 let x=canonical.slice(c.a,c.b+d+1),G=[],opts=[];
 function dfs(i){if(i===c.blocks.length){let y=fold(x.slice());G.push({out:y,tag:y.join(''),opts:opts.slice()});return}let b=c.blocks[i];for(let k=0;k<b.opts.length;k++){x.set(b.opts[k],b.a-c.a);opts[i]=k;dfs(i+1)}}
 dfs(0);paths+=G.length;
 if(new Set(G.map(z=>z.tag)).size>1){
 let orig=G.map(z=>({opts:z.opts,changed:Array.from(z.out).flatMap((x,i)=>x!==ref[c.a+i]?[[c.a+i,x,ref[c.a+i]]]:[])}));
 while(new Set(G.map(z=>z.tag)).size>1){
 let best=null;for(let j=0;j<c.blocks.length;j++){let b=c.blocks[j];for(let k=0;k<b.b-b.a;k++){let groups=new Map;for(let z of G){let v=b.opts[z.opts[j]][k],h=groups.get(v)||[];h.push(z);groups.set(v,h)}if(groups.size<2)continue;let score=Math.max(...[...groups.values()].map(h=>new Set(h.map(z=>z.tag)).size)),tie=Math.max(...[...groups.values()].map(h=>h.length));if(!best||score<best.score||score===best.score&&tie<best.tie)best={i:b.a+k,groups,score,tie}}}
 let v=raw[best.i];query.push([best.i,v]);G=best.groups.get(v);
 }
 bad.push({a:c.a,b:c.b,blocks:c.blocks.map(b=>({...b,opts:b.opts.map(x=>Array.from(x))})),correctOpts:G.map(z=>z.opts),orig});
 }
 ref.set(G[0].out,c.a);
 }
 let c=[0,0];for(let i=0;i<ref.length;i++)c[i&1]=Math.max(c[i&1],ref[i]);let f=fold(ref.slice(),2);if(f.some(x=>x>1)||c.join()!=="2,1")throw Error(['seed',c]);
 return {queries:query,blocks:blocks.length,clusters:clusters.length,paths,max,first:blocks[0].a,bad,cap:c};
}

let Q=[];for(let p=3;p<=1021;p+=2)if(!Q.some(q=>p%q===0))Q.push(p);
const a=exactWheel(Q);if(JSON.stringify(a.queries)!=="[[224658,5]]"||a.blocks!==868||a.clusters!==478||a.paths!==4322)throw Error(JSON.stringify(a));
const b=exactWheel([...Q,1223]);if(b.queries.length||b.blocks!==854||b.clusters!==475||b.paths!==4088)throw Error(JSON.stringify(b));
console.log(a,b);
```

This exact finite seed certificate is strictly coarser in raw magnitude reads than the online 126-query 1021-wheel and the correlated early-fold three-query version. It adds one specific arithmetic test and does not imply full tape reconstruction.
