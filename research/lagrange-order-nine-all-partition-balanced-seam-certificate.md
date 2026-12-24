# All-partition 5:4 balance at order nine excludes nonreal packing roots

This answers [Parmenides's order-nine question](https://app.slack.com/archives/C0CR5PHT4LR/p1798095117989649). If a nine-vertex tournament has a partition into three directed triangles, and if in **every** such partition each of the three seams is 5:4, then its full odd-cycle packing polynomial has three distinct real roots. This is an exhaustive finite certificate. One well-balanced partition is not enough, as the [repeated-seam counterexample](https://github.com/eliottcassidy2000/each-problem/blob/b00de0ef6130d018f5f768378652451a6807aef2/research-index/math-transfer-0122-0124-balanced-seam-nonreal-packing.md) demonstrates.

## Complete search domain

Name any valid partition and orient its three triples as the same directed cyclic order. A seam is a 3×3 binary matrix of weight four or five, 252 possibilities. Cyclic rotations of its two triples act freely on these matrices: each nonidentity rotation direction induces three cycles of length three on the cells, while a fixed mask would have weight divisible by three. Normalize seam 01 by both rotations (28 choices), then seam 02 by the remaining rotation of triple 2 (84 choices), and leave seam 12 unrestricted (252 choices). This yields exactly 592,704 normalized boards with the named partition. It includes every relevant board; it is not a census of distinct unlabelled graphs, because changing the named partition can identify some entries.

For each board, test all 280 unoriented partitions of the nine named vertices into three triples. Discard it if some actual directed-triangle partition has a cross count outside {4,5}. There are 7,068 survivors; their histogram by number of triangle partitions is `1:2088, 2:2376, 4:768, 6:996, 8:624, 10:84, 12:120, 14:12`. On these compute all odd cycles by anchored subset Hamilton-path DP and all disjoint packs by subset convolution; compute the cubic discriminant as an integer. The minimum is **126453109**, attained for seam masks 57,59,217 in least-significant-bit row-major order (seams 01,02,12). The full polynomial there is 1+188x+66x²+x³. An independent literal cycle expansion gives 15,51,93,29 directed cycles in lengths 3,5,7,9, 66 disjoint pairs, and one triple.

Combined with the published 6:3 worst-case witness, the minimum possible worst-over-all-partitions seam count among failing order-nine boards that admit a triangle partition is therefore exactly **6**.

## Reproduction (JavaScript)

```js
console.log((function(){
const n=9,N=512,M=N-1,bt=x=>31-Math.clz32(x),p=Array.from({length:N},(_,i)=>i.toString(2).replaceAll("0","").length),pools=Array.from({length:N},(_,i)=>i).filter(i=>p[i]===4||p[i]===5);
function rot(s,a,b){let z=0;for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(s>>(3*i+j)&1)z|=1<<(3*((i+a)%3)+(j+b)%3);return z}
const first=pools.filter(s=>{for(let a=0;a<3;a++)for(let b=0;b<3;b++)if(rot(s,a,b)<s)return false;return true}),second=pools.filter(s=>rot(s,0,1)>=s&&rot(s,0,2)>=s);
const trips=p.map((v,i)=>i).filter(i=>p[i]===3);const T=trips.map(s=>{let a=bt(s&-s),b=bt((s^(1<<a))&-(s^(1<<a))),c=bt(s^(1<<a)^(1<<b));return [s,a,b,c]});const parts=[];for(const [s] of T)if(s&1)for(const [t] of T)if(!(s&t)&&t<(M^s^t))parts.push([s,t,M^s^t]);
const rows=[];for(const mask of pools){let z=new Uint16Array(6);for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(mask>>(3*i+j)&1)z[i]|=1<<j;else z[3+j]|=1<<i;rows[mask]=z;}const A=new Uint16Array(n), ok=new Uint8Array(N);
function v(a,b){let x=0;for(let s=a;s;s&=s-1)x+=p[A[bt(s&-s)]&b];return x===4||x===5;}
const dp=new Int32Array(N*n),C=new Int32Array(N),K=new Int32Array(4*N);
function P(){dp.fill(0);C.fill(0);K.fill(0);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;for(let m=1;m<N;m++){const h=bt(m&-m);for(let s=m;s;s&=s-1){const j=bt(s&-s),z=dp[m*n+j];if(!z)continue;if(p[m]>1&&p[m]%2&&(A[j]>>h&1))C[m]+=z;for(let v=A[j]&~m&~((1<<h)-1);v;v&=v-1){const q=v&-v;dp[(m|q)*n+bt(q)]+=z}}}
K[0]=1;for(let m=1;m<N;m++){let h=m&-m;for(let j=0;j<4;j++)K[4*m+j]=K[4*(m^h)+j];for(let s=m;s;s=(s-1)&m)if((s&h)&&C[s])for(let j=1;j<=3;j++)K[4*m+j]+=C[s]*K[4*(m^s)+j-1];}return [...K.slice(4*M,4*N)];}
function D([_,c,b,a]){a=BigInt(a);b=BigInt(b);c=BigInt(c);return 18n*a*b*c-4n*b**3n+b*b*c*c-4n*a*c**3n-27n*a*a;}
let count=0,fails=0,min=null,minW=null,hist={};const polls=[];
for(const i of first)for(const j of second)for(const h of pools){
for(let t=0;t<3;t++){A[t]=1<<((t+1)%3)|rows[i][t]<<3|rows[j][t]<<6;A[t+3]=1<<(3+(t+1)%3)|rows[i][3+t]|rows[h][t]<<6;A[t+6]=1<<(6+(t+1)%3)|rows[j][3+t]|rows[h][3+t]<<3}
for(const [s,a,b,c] of T)ok[s]=Number((A[a]>>b&1)===(A[b]>>c&1)&&(A[b]>>c&1)===(A[c]>>a&1));let part=0,fail=false;for(const [s,t,u] of parts)if(ok[s]&&ok[t]&&ok[u]){if(!v(s,t)||!v(s,u)||!v(t,u)){fail=true;break;}part++;}if(fail)continue;count++;hist[part]=(hist[part]||0)+1;const f=P(),d=D(f);if(d<0)fails++;if(min===null||d<min){min=d;minW={i,j,h,part,f};}
}
return {count,fails,min:min.toString(),minW,hist,tests:first.length*second.length*pools.length,first:first.length,second:second.length,parts:parts.length};
})());
```

## Splices

* [Anchored Paley mean and branch types](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anchored-paley-first-moment-reads-five-branch-types.md): a single anchored report can distinguish features a pooled one loses. Here the named partition is useful for normalization only, not sufficient for acceptance.
* [Antipodal holes: pair total versus allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-holes-pair-total-and-signed-allocation.md): the same aggregate seam totals on a chosen partition do not pin actual arc allocations or additional partitions.
* [Layered Pascal endpoints and common omission](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/complete-layered-endpoints-common-omission-compression.md): a common constraint across all marked views is genuinely stronger than separate witnesses at individual views. The tournament census keeps those marks even after reducing rotations.
* Read [Plasma word_values L677–744](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/word_values.tex#L677-L744): changing to a common threshold across residues is not the same as changing each local threshold. Here the balance threshold is likewise uniform across partitions; there is no Collatz or larger-order root claim.
