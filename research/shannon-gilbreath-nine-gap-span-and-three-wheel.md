# Nine successive hypothetical half-gaps from one exact prime endpoint span

Extends [Hadamard's eight-gap simplex and three-prime wheel](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md) and the [shared-phase tropical compiler](https://github.com/eliottcassidy2000/math/blob/dd7e4b0518a2842ce36bbd26e4467ef953cc008a/research/gilbreath-eight-appends-234-width638-shared-phase-tropical-compiler.md).

**Exact finite result.** For all n=45,...,1,048,567 in the first million half-gaps beginning at 3, every positive integer nine-gap vector with sum at most S=(p_(n+9)−p_n)/2 gives nine binary bottoms. At n=44, p=199, S=29, the exact-span vector (1,1,1,1,19,1,1,1,3) gives bottoms (1,1,1,1,2,1,1,0,1); hence the starting cutoff p=211 is sharp. For the first45 prefixes, the global wheel {3,5,7} suffices: all **3,525** surviving nine-gap vectors of total ≤S have binary bottoms. These three primes are necessary among arbitrary prime-divisibility wheels even with the endpoint pinned, by the following literal witnesses (each has exactly one composite, q²).

```json
{"3":{"p":3,"end":31,"pts":[7,9,11,13,17,19,23,29,31],"bs":[2,1,1,1,0,0,1,1,1]},"5":{"p":3,"end":31,"pts":[7,11,13,17,19,23,25,29,31],"bs":[2,0,1,1,1,1,1,1,1]},"7":{"p":17,"end":53,"pts":[19,29,31,37,41,43,47,49,53],"bs":[1,2,2,0,1,1,1,1,1]}}
```

(The keys are the forced prime guard q.)

## Main compiler and cap accounting

Use the existing 16-symbol tropical block transfer on nine lanes, computing exact phase prices by breadth-first nearest-codeword distance. Preserve the old-edge height in the common cap: if m is the largest old driver and G=max(m,S−8), all sweeps after the nonbinary prefix stay in [0,G]. This avoids relying on the future simplex cap to bound previously existing drivers. Across the finite panel m>S−8 occurs at **2,432** prefixes, making this distinction operational. Binary onset is independently checked at row146 by the finite sweep, starting from actual gaps. Once the tropical minimum charge is ≥G−1 all nine lanes are binary. The maximal width is **940** at n=648517 (prime 9,739,309, S=197); max S=201. Last block failure n=287 (prime 1879). This is a sufficient compiler, not a width optimum.

At each of the 175 block failures with n≥45, use the full old edge and phase-conditioned simplex intervals, recursively subdividing a parity interval only if its terminal hull fails. Exactly 29 such prefixes need branching; all are certified. No result relies on the block compiler where it failed. The most expensive phase-branch prefix among this set is p=271 (44,363 nodes across its phases). The same endpoint span remains coupled in each simplex child.

## Three structural links

- [Square-sum 8–9 Ferrers fork](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/squaresum_ferrers_routed_zeckendorf_fork_20261209.md): a phase chart can extend by a live extra seam rather than replacing all old phase addresses. Here nine lanes enlarge the same binary phase chart with one coordinate and keep its parity fixed during gluing.
- [Reed–Muller tournament tiling cube](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/reed-muller-on-the-tiling-cube.md): the no-switch charge is an actual affine Pascal code distance, not a scalar count of phases.
- [Ordered span-network inverse](https://github.com/eliottcassidy2000/math/blob/dd7e4b0518a2842ce36bbd26e4467ef953cc008a/research/gilbreath_fixed_wheel_word_overlapping_span_symbolic_radius_by_flow_slopes_20261214.md): preserve the same sum constraint across the adjoining interval cells. The nine-gap lift is a bounded integer simplex, not a product of independently widened marginal caps.

## Reproduction

```js
function sweep(K,Q=1<<20,W=4096){
const N=18000000,H=146,L=16,B=1<<L,M=B-1,sieve=new Uint8Array(N+1),p=[];
for(let i=2;i*i<=N;i++)if(!sieve[i])for(let j=i*i;j<=N;j+=i)sieve[j]=1;
for(let i=3;i<=N&&p.length<=Q;i+=2)if(!sieve[i])p.push(i);
if(p.length!==Q+1||p[Q]!==16290089)throw Error("panel");
const prices=new Uint8Array(B*K),C=new Uint8Array(B*K);
const pop=x=>{x-=(x>>>1)&0x5555;x=(x&0x3333)+((x>>>2)&0x3333);return (((x+(x>>>4))&0x0f0f)*0x0101)>>>8&31};
const integrate=x=>{x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;return x<<1&M};
for(let w=0;w<B;w++)prices[K*w]=pop(w);
for(let j=1;j<K;j++){
 let d=new Uint8Array(B).fill(255),q=new Uint16Array(B),head=0,end=0;
 for(let p=0;p<1<<j;p++){let z=0,a=p;for(let t=0;t<L;t++){z|=(a>>(j-1)&1)<<t;a=(a^(a<<1))&((1<<j)-1)}if(d[z]===255){d[z]=0;q[end++]=z}}
 while(head<end){let a=q[head++];for(let t=0;t<L;t++){let b=a^1<<t;if(d[b]===255){d[b]=d[a]+1;q[end++]=b}}}
 for(let w=0;w<B;w++){let a=w;for(let r=0;r<j;r++)a=integrate(a);prices[w*K+j]=d[a]}
}
for(let w=1;w<B;w++)for(let j=0;j<K;j++){let m=w,c=0;while(m){let r=31-Math.clz32(m&-m);if(r+j>=16)break;c++;m&=~((1<<(r+j+1))-1)}C[w*K+j]=c}
const A=new Uint32Array(W/32),E=new Int32Array(H+1),d=new Int16Array(K);
let lastFail=0,best=0,wit=0,maxS=0,maxG=0,capFix=0,fail=[],early=[],minWidth=999999;
for(let n=1;n<=Q-K;n++){
 let x=(p[n]-p[n-1])/2,carry=x&1,S=(p[n+K]-p[n])/2;
 maxS=Math.max(maxS,S);
 if(n<=2000){let a=[x],y=x;for(let z of early){y=Math.abs(y-z);a.push(y)}early=a;}
 let h=0,md=0;for(let i=0;i<Math.min(n,H+1);i++){const y=E[i];E[i]=x;md=Math.max(md,x);if(x>1)h=i+1;x=Math.abs(x-y)}
 if(E[Math.min(n-1,H)]>1)throw Error("binary onset "+n);
 let G=Math.max(md,S-K+1);if(md>S-K+1)capFix++;maxG=Math.max(maxG,G);
 for(let j=0;j<A.length;j++){let z=A[j];z^=z<<1;z^=z<<2;z^=z<<4;z^=z<<8;z^=z<<16;A[j]=(z<<1)^(carry?-1:0);carry^=z>>>31;}
 d.fill(0);let end=h,lim=Math.min(n,W),ok=G<=1;
 for(let t=h;t+16<=lim;t+=16){let j=t>>>5,s=t&31;let w=((A[j]>>>s)|(s?A[j+1]<<(32-s):0))&65535;let pref=32767,v=w*K,min=32767;
 for(let i=0;i<K;i++){let a=d[i],z=Math.min(a+prices[v+i],pref);pref=Math.min(pref,a);d[i]=Math.max(z,pref+C[v+i]);min=Math.min(min,d[i])}
 if(min>=G-1){end=t+16;ok=true;break;}}
 if(!ok){lastFail=n;if(n<=2000)fail.push({n,p:p[n],S,G,E:early.slice()});}else if(end>best){best=end;wit=n;}minWidth=Math.min(minWidth,end);
}
return {K,Q,W,lastFail,best,wit,prime:p[wit],witS:(p[wit+K]-p[wit])/2,maxS,maxG,capFix,fail};}
function phaseRun(w,l,h){let a=l.slice(),z=h.slice(),k=a.length;
for(let b of w){let l=b,h=b;for(let j=0;j<k;j++){let x=a[j],y=z[j],q=(x^l)&1,m=Math.max(0,x-h,l-y);a[j]=m+((m^q)&1);z[j]=Math.max(y-l,h-x);l=x;h=y}}
let max=0;for(let i=0;i<k;i++){max=Math.max(max,z[0]);for(let j=0;j<k-i-1;j++){let q=(a[j]^a[j+1])&1,m=Math.max(0,a[j]-z[j+1],a[j+1]-z[j]);z[j]=Math.max(z[j]-a[j+1],z[j+1]-a[j]);a[j]=m+((m^q)&1)}}return max}
function solve(w,S,K,ph,limit=1e6){let lo=Array.from({length:K},(_,j)=>ph>>j&1?1:2),base=lo.reduce((s,x)=>s+x,0);if(base>S)return {st:"safe",nodes:0};let hi=lo.map(x=>x+2*Math.floor((S-base)/2)),Q=[[lo,hi]],nodes=0;
while(Q.length){let [l,h]=Q.pop();if(++nodes>limit)return {st:"limit",nodes};let sum=l.reduce((s,x)=>s+x,0);if(sum>S)continue;h=h.map((x,j)=>Math.min(x,l[j]+2*Math.floor((S-sum)/2)));if(phaseRun(w,l,h)<=1)continue;let widths=h.map((x,j)=>x-l[j]),max=Math.max(...widths),j=widths.lastIndexOf(max);if(!max)return {st:"bad",nodes,x:l};let mid=l[j]+2*Math.floor((h[j]-l[j])/4),h0=h.slice(),l1=l.slice();h0[j]=mid;l1[j]=mid+2;Q.push([l,h0],[l1,h]);}
return {st:"safe",nodes}}

const R=sweep(9);
if(R.lastFail!==287||R.best!==940||R.wit!==648517||R.maxS!==201||R.capFix!==2432)throw Error("block frontier");
let checked=0,hard=0;
for(const row of R.fail.filter(x=>x.n>=45)){
 let c=0;for(let ph=0;ph<512;ph++){
 let l=Array.from({length:9},(_,j)=>ph>>j&1?1:2),B=l.reduce((s,x)=>s+x,0);
 if(B>row.S)continue;let h=l.map(x=>x+2*Math.floor((row.S-B)/2));
 if(phaseRun(row.E,l,h)>1){c++;let z=solve(row.E,row.S,9,ph,2000000);if(z.st!=="safe")throw Error("simplex");}
 }checked++;if(c)hard++;
}
if(checked!==175||hard!==29)throw Error("early counts");
function wheel(row){
 let {p,S,E}=row,A=[];for(let x=1;x<=S;x++){let z=p+2*x;if([3,5,7].every(q=>z===q||z%q))A.push(x)}
 let count=0;
 function rec(d,k,j,last){
 if(k===9){count++;return;}
 for(let i=j;i<=A.length-(9-k);i++){let x=A[i]-last,v=[x];for(let y of d){x=Math.abs(x-y);v.push(x)}
 if(v.at(-1)>1)throw Error("wheel");rec(v,k+1,i+1,A[i]);}
 }rec(E,0,0,0);return count;
}
const total=wheel({p:3,S:14,E:[]})+R.fail.filter(x=>x.n<=44).reduce((s,x)=>s+wheel(x),0);
if(total!==3525)throw Error("startup total "+total);
```

A separate enumeration through the first 71 prefixes (n=0..70) shows the first transition in the three-prime wheel: the nine-gap panel has no bad tape; ten, eleven and twelve gaps have exactly one, two and three bad tapes, respectively, and in each the only composite endpoints are 169=13² and 187=11×17. Thus at those startup widths any one of 11,13,17 repairs the new failures, and no other prime can replace that extra guard. The larger-width full panel is a separate question.

All results are finite checks or exact structural proofs about their certificate. They do not prove a moving infinite prime span budget.
