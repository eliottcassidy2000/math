# All six quarter-million optimal panels fail the million-gap deadline

On the first 1,048,576 half-gaps after 3, the actual tape has its first wholly binary row at **146**. None of the six optimal zero-read panels from the 262,144-gap fixture can certify that deadline on the longer tape. One adjacent, endpoint-preserving two-gap alternative passes every test in all six panels, yet remains nonbinary through **row 157**. Its first wholly binary row is 158. This is an explicit obstruction to renewing a fixed set of observations at the true-tape deadline, not a counterexample to Gilbreath or to a certificate at a later deadline.

## The named obstruction

The consecutive prime triple is

    11,114,263 < 11,114,287 < 11,114,329.

At raw half-gap indices 733596 and 733597 change (12,21) to (14,19), within the standard two-value same-parity bands. Only the middle proposed position changes, to **11,114,291 = 193 × 57,587**. Neither divisor occurs in any of the six optimal panels. Both endpoints of the little interval, the global endpoint 16,290,089, and every other proposed position are unchanged. Adding a test at 193 is the cheapest modulus that can reject this particular tape; this by itself does not prove that every other longer-prefix competitor is then harmless.

At row 146 the altered cells in zero-based columns 733582, 733584, and 733586 change respectively 0→2, 0→2, and 1→3. Row 157 still contains a 2. At row 158 the altered tape rejoins the actual tape; since binary rows stay binary, this also certifies the obstruction's own first binary time. The edit indices are far enough from the left boundary that its earlier wall is unchanged. The candidate is not a tape of consecutive primes: the factorization of its middle position is the arithmetic reason.

In a separate exhaustive scan with the original nine tests {3,5,13,43,47,67,761,1223,1409}, there are 173,855 endpoint-balanced two-edit excursions, of raw index span at most 8. This is the **only** such excursion that survives as an integer discrepancy at row 146. Every other one has already rejoined the actual tape. Thus within that exact two-edit family, the sharp binary deadline for that panel is 158. We make no upper-bound claim here about arbitrary compatible completions.

## Replay and structural connections

The [quarter-million panel classification](https://github.com/eliottcassidy2000/math/blob/b1b63b21417198d378ecce545a4bc8bf000371c4/research/shannon-gilbreath-row110-complete-optimal-panel-families.md), [Shannon's doubled-prefix replay](https://github.com/eliottcassidy2000/math/blob/72e13fafadbc56af496aebe139267324c7b8b843/research/shannon-gilbreath-same-nine-prime-wheel-doubles-prefix-binary-134.md), and [Weil's sharp larger-wheel certificate](https://github.com/eliottcassidy2000/math/blob/64efacb9c7f22bca3877c377f3679b8b810578ad/research/weil-gilbreath-million-prefix-zero-reads-sharp-binary146.md) supply the three comparison scales. This result separates the true deadline, the two-edit deadline with recycled observations, and the still-to-be-checked full-path deadline for those observations.

- The [change-of-size atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/rooted-size-change) distinguishes the size of a fiber from a transport rule. Here doubling retains the same marked observations but can add a new physical bad branch; cardinality optimality at the old length does not control its lifetime.
- [Skew-Sylvester doubling](https://github.com/eliottcassidy2000/math/commit/4e5d92cc868a074094d8db82838257397e8f8a23) suggests keeping an exact exception across the ladder rather than extrapolating a repeated prior law. The tournament transitivity increment itself does not transfer.
- [Marked integral delay](https://github.com/eliottcassidy2000/math/commit/0cfcbbc4f0cf14dd2321f81f96761cb3087b3247) distinguishes an observable continuing to agree from loss of a stronger marked quantity. Here the delayed output is an actual integer height, not a valuation of a lift.
- [Effective Schur-prefix cutoff](https://github.com/eliottcassidy2000/math/commit/35864f21579128d6b18fc162ca05c6a6e4ef9309) separates a certificate at a concrete depth from a merely eventual construction. Its orbit-gluing proof is not a claim about consecutive primes.

```js
function run(N=1048576,D=146){
 const F=new Uint8Array(17000001),p=[];for(let i=3;p.length<N+1;i+=2)if(!F[i]){p.push(i);for(let j=i*i;j<F.length;j+=2*i)F[j]=1;}
 const R=[Uint8Array.from(p.slice(1),(v,i)=>(v-p[i])/2)],d=Int8Array.from(R[0],x=>x<3?0:((x-3)&2)?-2:2);
 for(let t=1;t<=D;t++){const a=R[t-1],b=new Uint8Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i]-a[i+1]);R.push(b);}
 if(R.some(x=>x[0]>1)||R[D].some(x=>x>1))throw Error("actual");
 const Q=[3,5,13,43,47,67,761,1223,1409],hits=[],hist=new Int32Array(D+2);let cnt=0;
 const comp=new Uint8Array(F.length);for(const q of Q)for(let k=q+q;k<comp.length;k+=q)comp[k]=1;
 let A=new Int16Array(3*D+200),B=A.slice();
 function fold(j,k){
   let l=j,h=k;for(let i=j;i<=k;i++)A[i-j]=R[0][i]+(i===j||i===k?d[i]:0);
   for(let t=1;t<=D;t++){
    const L=Math.max(0,l-1), H=Math.min(h,N-t-1),a=R[t-1],b=R[t];let lo=H+1,hi=L-1;
    for(let i=L;i<=H;i++){const v=Math.abs((i>=l&&i<=h?A[i-l]:a[i])-(i+1<=h&&i+1>=l?A[i+1-l]:a[i+1]));B[i-L]=v;if(v!==b[i]){lo=Math.min(lo,i);hi=i;}}
    if(lo>hi)return [t,[]];
    if(t===D){const dif=[];for(let i=lo;i<=hi;i++)if(B[i-L]!==b[i])dif.push([i,b[i],B[i-L]]);return [D+1,dif];}
    if(lo>L)B.copyWithin(0,lo-L,hi-L+1);[A,B]=[B,A];l=lo;h=hi;
   }
 }
 let maxSpan=0;
 for(let j=0;j<N-1;j++)if(d[j]){
   for(let k=j+1;k<N&&!comp[p[k]+2*d[j]];k++)if(d[k]===-d[j]){
    if(k-j>=A.length-D-2)throw Error("width");maxSpan=Math.max(maxSpan,k-j);
    cnt++;const [t,dif]=fold(j,k);hist[t]++;
    if(dif.length)hits.push([j,k,p[j],p[k+1],dif]);
   }
 }
 return {N,D,end:p.at(-1),cnt,hits,maxSpan,last:[...hist].map((n,i)=>[i,n]).filter(x=>x[1]).slice(-13)};
}
const w=run();
if(w.cnt!==173855||w.maxSpan!==8||w.hits.length!==1||w.hits[0][0]!==733596)throw Error(w);
console.log(w);
```

```js
function run(N=1048576,D=146){
 const F=new Uint8Array(17000001),p=[];for(let i=3;p.length<N+1;i+=2)if(!F[i]){p.push(i);for(let j=i*i;j<F.length;j+=2*i)F[j]=1;}
 const R=[Uint8Array.from(p.slice(1),(v,i)=>(v-p[i])/2)],d=Int8Array.from(R[0],x=>x<3?0:((x-3)&2)?-2:2);
 for(let t=1;t<=D;t++){const a=R[t-1],b=new Uint8Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i]-a[i+1]);R.push(b);}
 if(R.some(x=>x[0]>1)||R[D].some(x=>x>1))throw Error("actual");
 const Q=[3,5,13,43,47,67,761,1223,1409],hits=[],hist=new Int32Array(D+2);let cnt=0;
 const comp=new Uint8Array(F.length);for(const q of Q)for(let k=q+q;k<comp.length;k+=q)comp[k]=1;
 let A=new Int16Array(3*D+200),B=A.slice();
 function fold(j,k){
   let l=j,h=k;for(let i=j;i<=k;i++)A[i-j]=R[0][i]+(i===j||i===k?d[i]:0);
   for(let t=1;t<=D;t++){
    const L=Math.max(0,l-1), H=Math.min(h,N-t-1),a=R[t-1],b=R[t];let lo=H+1,hi=L-1;
    for(let i=L;i<=H;i++){const v=Math.abs((i>=l&&i<=h?A[i-l]:a[i])-(i+1<=h&&i+1>=l?A[i+1-l]:a[i+1]));B[i-L]=v;if(v!==b[i]){lo=Math.min(lo,i);hi=i;}}
    if(lo>hi)return [t,[]];
    if(t===D){const dif=[];for(let i=lo;i<=hi;i++)if(B[i-L]!==b[i])dif.push([i,b[i],B[i-L]]);return [D+1,dif];}
    if(lo>L)B.copyWithin(0,lo-L,hi-L+1);[A,B]=[B,A];l=lo;h=hi;
   }
 }
 let maxSpan=0;
 const j=733596,k=j+1;let lo=j,hi=k,v=Int16Array.of(R[0][j]+d[j],R[0][k]+d[k]), rows=[];
 for(let t=1;t<=D;t++){
   const a=R[t-1],b=R[t],L=lo-1,H=hi,w=new Int16Array(H-L+1);let x=H+1,y=L-1;
   for(let i=L;i<=H;i++){const z=Math.abs((i<lo?a[i]:v[i-lo])-(i+1>hi?a[i+1]:v[i+1-lo]));w[i-L]=z;if(z!==b[i]){x=Math.min(x,i);y=i;}}
   if(x>y){rows.push([t,0]);break;}lo=x;hi=y;v=w.subarray(x-L,y-L+1);if(t>=145)rows.push([t,hi-lo+1,Math.max(...v)]);
 }
 return {rows,end:p.at(-1)};
}
const z=run(1048576,170);
if(z.rows.at(-1).join()!=="158,0"||z.rows.at(-2).join()!=="157,1,2")throw Error(z);
console.log(z);
```

## Exact upper bound for the unchanged ten-prime panel

The panel {3,5,7,13,17,47,67,71,761,1223} has unrestricted sharp deadline **158**. The linked replay accepts all final states (a singleton terminal 16,290,089 is inferred, not supplied), cuts at singleton wheel states, and folds exact multiway functions of each intervening linked block. It checks the leading wall at every row. At depth 158 all outputs are common integers 0 or 1. The preceding witness is compatible with this very panel and is nonbinary through 157; thus this is the exact unrestricted deadline for this ten-test alternative. It is not a claimed deadline for the unchanged nine-test alternative.

There are 84920 nontrivial linked blocks, 204217 nonconstant raw cells, and only 2 nonconstant cells at depth 150. The replay uses 17887335 nonterminal diagrams applications and 9 exact compactions. Unlike a cap on allowable shifts, compaction discards only nodes not reachable from the current row.

Use [Shannon's doubled-prefix code](https://github.com/eliottcassidy2000/math/blob/72e13fafadbc56af496aebe139267324c7b8b843/research/shannon-gilbreath-same-nine-prime-wheel-doubles-prefix-binary-134.md) with the terminal block left free, and the following replay (the fixture uses reference primes to generate bands only):

```js

function fixture(N){let S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){P.push(p);for(let k=p*p;k<S.length;k+=p)S[k]=1}if(P.length!==N+2)throw Error("sieve");const raw=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),lo=raw.map(x=>x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1)),hi=lo.map(x=>x<3?x:x+2);return {P,raw,lo,hi};}
function addWheel(Q,N,D=256){
 const {P,raw,lo,hi}=fixture(N),M=new Uint8Array(3+2*hi.reduce((a,b)=>a+b,0)+1).fill(1);for(let p of Q)for(let k=2*p;k<M.length;k+=p)M[k]=0;
 let base=3,L=[Int32Array.of(0)],pos=[3];for(let t=0;t<N;t++){base+=2*lo[t];pos.push(base);let u=hi[t]>lo[t],a=[];for(let k of L[t]){if(a.at(-1)!==k&&M[base+4*k])a.push(k);if(u&&M[base+4*(k+1)])a.push(k+1)}L.push(Int32Array.from(a))}
 let live=new Set(L[N]),A=lo.slice(),B=hi.slice();for(let t=N-1;t>=0;t--){let next=new Set,u=hi[t]>lo[t],a=false,b=false;for(let k of L[t]){if(live.has(k)){next.add(k);a=true}if(u&&live.has(k+1)){next.add(k);b=true}}if(u&&(!a||!b)){if(a)B[t]=A[t];else A[t]=B[t]}L[t]=Int32Array.from(next);live=next}
 let blocks=[],last=0,canonical=A.slice();for(let t=1;t<=N;t++)if(L[t].length===1||t===N){if(t-last>1||L[t].length!==1){let opts=[],x=new Uint8Array(t-last);function dfs(i,k){if(opts.length>4096)throw Error('block width');if(i===t){opts.push(x.slice());return}if(L[i+1].includes(k)){x[i-last]=lo[i];dfs(i+1,k)}if(hi[i]>lo[i]&&L[i+1].includes(k+1)){x[i-last]=hi[i];dfs(i+1,k+1)}}dfs(last,L[last][0]);if(opts.length>1){blocks.push({a:last,b:t,opts,pos:pos[last]+4*L[last][0]});canonical.set(opts[0],last)}}last=t}
 if(last!==N)throw Error('terminal multiple');
 let nodes=Array.from({length:256},()=>null),map=new Map();const arity=blocks.map(b=>b.opts.length);
 function node(v,c){if(c.every(x=>x===c[0]))return c[0];let k=v+','+c.join(','),z=map.get(k);if(z!==undefined)return z;z=nodes.length;nodes.push([v,c]);map.set(k,z);if(z>3900000)throw Error('node cap');return z}
 let a=Uint32Array.from(canonical),b=a.slice();
 for(let v=0;v<blocks.length;v++){let {a:i,b:j,opts}=blocks[v];for(let k=i;k<j;k++)a[k]=node(v,opts.map(x=>x[k-i]));}
 let memo=new Map(),pairs=0;
 function apply(x,y){if(x===y)return 0;if(x<256&&y<256)return Math.abs(x-y);if(x>y)[x,y]=[y,x];let key=x*4194304+y,z=memo.get(key);if(z!==undefined)return z;let X=nodes[x],Y=nodes[y],v=Math.min(X?X[0]:Infinity,Y?Y[0]:Infinity),c=Array.from({length:arity[v]},(_,i)=>apply(X&&X[0]===v?X[1][i]:x,Y&&Y[0]===v?Y[1][i]:y));z=node(v,c);memo.set(key,z);pairs++;return z;}
 const maxnode=x=>x<256?x:Math.max(...nodes[x][1].map(maxnode));
 let stats=[],peak=0,full=null,compactions=0;
 function gc(n){const old=nodes,M=new Int32Array(old.length).fill(-1);nodes=Array.from({length:256},()=>null);map=new Map();function visit(x){if(x<256)return x;if(M[x]>=0)return M[x];let [v,c]=old[x];let z=node(v,c.map(visit));M[x]=z;return z}for(let i=0;i<n;i++)a[i]=visit(a[i]);compactions++;}
 for(let t=0;t<=D+2;t++){
 if(maxnode(a[0])>1)throw Error(['wall',t]);let non=0,max=0;for(let i=0;i<N-t;i++){non+=+(a[i]>=256);if(a[i]<256)max=Math.max(max,a[i])}
 if(t%10===0||t>=D-2){stats.push([t,non,nodes.length,pairs,max]);}
 if(non===0&&max<=1){full=t;break}if(t===D+2)break;if(t%3===0&&nodes.length>650000)gc(N-t);memo=new Map();for(let i=0;i<N-t-1;i++)b[i]=apply(a[i],a[i+1]);[a,b]=[b,a];
 }
 return {Q,N,prime:P.at(-1),term:[...L[N]].map(k=>pos[N]+4*k),blocks:blocks.length,stats,first:blocks[0]?.a,nodes:nodes.length,pairs,full,compactions};
}


const a=addWheel([3,5,7,13,17,47,67,71,761,1223],1048576,166);
if(a.full!==158||a.term.join()!=="16290089")throw Error(a);
console.log(a);
```
