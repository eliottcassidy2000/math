# Maximal repair after another lane loss: a star rigidity theorem

There are two different erasures in play: the old bucket hypotheses, and a possible erased lane among fresh reads. For the same fixed old bucket-parity hypothesis, ask when r new independent binary rows achieve **the largest possible weight gain** after any one of the r rows is lost. This gives an exact star classification. A second result uses the related intact maximum to exclude the tight part of the 52-lane, three-new-address neighborhood of the calibrated 54-lane scaffold. This does not settle the global 51–53 fixed-extension bracket.

## Syndrome geometry

The old meet-closed partition covers all visible output addresses. In each bucket fix a representative; pair flips relative to it generate the old kernel. Fix any old parity word of weight w, and use one representative in every odd bucket for its baseline completion. The r extra rows send each output to its binary membership tag. Let D be the set of all nonzero within-bucket pair tags, and q the extra-row syndrome after subtracting the baseline. Independence modulo the old equations means D spans F2^r. Losing an extra row projects these tags and q along that coordinate.

For any subset of surviving rows, one may freely choose the one occupied position of every odd bucket. Let F be the set of syndromes of such minimum completions, using the same baseline convention. The exact cost above w is twice the shortest number of elements of D needed to reach q from F (in the retained coordinates). Adding pairs gives an upper bound even if some cancel. Conversely any completed word of weight w+2j can be partitioned in each bucket into one baseline-choice singleton if odd and j pairs overall. This proves equality. It is the Cayley-graph formulation of the [bucket tier check](https://github.com/eliottcassidy2000/math/blob/27930b47022f6208f1ae83d84c52eccc92e73ea3/research/gilbreath_pascal_non_meet_53_lane_insurance_and_local_exactness_20261214.md), not a claim that the sets of free syndromes are automatically subspaces.

In dimension t, maximal possible gain 2t occurs exactly when:
1. no odd bucket is split by the retained tags (otherwise F contains two points, so a pair basis containing their difference gives a path of length at most t−1);
2. the distinct nonzero pair tags are a basis (an extra tag has weight ≥2 in that basis and shortens the only potentially farthest syndrome);
3. q equals the sum of that basis.

## Exact rigidity after any one of r fresh losses

Assume r≥3. A gain of 2(r−1) after **every** single fresh-row loss holds just in these two forms:
- The supports of the r genuine bucket splits are nonempty and pairwise disjoint, with q all ones.
- One parent split support properly contains r−1 nonempty pairwise disjoint child split supports and has a nonempty parent-only part. Within a shared bucket the child and parent induce the same partition into two tag classes, up to complement. The child coordinates of q are 1 and its parent coordinate is r+1 modulo two.

In both cases all odd buckets must be unsplit. These conditions are sufficient as well.

Proof: no odd bucket can split in any retained projection. Because each row is retained in some projection, such a bucket must have a constant full tag. Choose any full pair-tag basis B of the r-dimensional syndrome. Let `v_i=B^(-1)e_i` for coordinate i. After dropping row i, all projected nonzero pair tags must form a basis. Hence the unique dependence among the r projected columns of B is either one column becoming zero or a pair becoming equal; equivalently v_i has weight at most two.

No additional nonzero pair tag is possible in full dimension. Otherwise its coordinates x in B are not a singleton, and after each projection it must be zero or one basis column. Thus each v_i lies within Hamming distance one of x. If x has weight two, those v_i lie in its two-coordinate space. If x has weight three, each v_i is a weight-two subset of those three bits and their span has dimension at most two. Higher weights have no such v_i. All contradict independence of the r vectors v_i.

Now interpret the v_i as edges on r+1 vertices: a singleton joins its coordinate to the anchor 0 and a pair joins its two coordinates. Linear independence makes this edge set a spanning tree. For deletion i with weight-one v_i, the sum of surviving distinct basis directions is the projection of the full basis sum. If v_i has weight two, it is instead that projection with either coinciding endpoint added once. Set x=B^(-1)q+1 (the last 1 denotes the all-one vector). For each singleton edge i one must have x in {0,v_i}; for each two-endpoint edge one must have x equal to one of its two singleton endpoints. If there are no two-endpoint edges, x=0 and the tree is the anchor star. Otherwise x must be a particular singleton and every edge is incident to it, including the unique anchor edge. Inverting the star basis gives basis tags e_parent and e_parent+e_child, and the displayed parent parity. A bucket can have at most two distinct full tags: otherwise three pair tags on it would be linearly dependent. The two star alternatives translate precisely to the stated physical split supports.

This argument uses the [shared star-pivot repair bound](https://github.com/eliottcassidy2000/abstract-structures/blob/04396b4749cd7114e3ed0cc4bac31ed88f2b20d0/abstract-concepts/pascal-shared-erasure-basis-repair.md) to preserve the bucket while changing the syndrome view. Unlike a rank-only bound, it checks compatibility of the entire family of erased projections.

## Calibrated 52-lane tight shell

Take the published 54-lane scaffold retaining the original 35. A 52-lane chart with exactly three addresses outside that scaffold drops five of its 19 optional old lanes. An erased **fresh** lane cannot cause trouble on its own because the 35 original reads survive. For an erased **old** lane, enumerate the six unknown scaffold bits (the five omitted scaffold bits plus that erased lane). If one resulting parity word has weight below 29, three fresh rows cannot recover 35. A parity word of weight 29 or 30 requires the full +6 gain, so it forces the intact basis criterion above, with no odd bucket split and q equal to the full pair-tag basis sum. This is the intact condition, not the stronger erased-star condition.

An exact replay checks the 11,628 possible old five-deletion sets. After rejecting minima below 29 there are **1,258** with a tight weight-29 or weight-30 old-loss hypothesis. An extra row may not split any odd bucket of any such hypothesis; all tight hypotheses must have the same three-read discrepancy q. Test two rows for identical normalized membership patterns in every bucket they both split; otherwise a bucket already has three tags. The resulting compatibility triangles are then checked for exactly three independent nonzero directions and the required syndrome sum. There are **9,339** surviving candidate triples. The 3-bit XOR distance oracle computes the true worst score on each: 9,094 get 31 and 245 get 33. None gets 35. Thirty old deletion sets survive the weight bound without a tight old-loss word; this result leaves that loose shell, and layouts with more than three outside addresses, unresolved. The [non-meet-closed 53 witness](https://github.com/eliottcassidy2000/math/blob/27930b47022f6208f1ae84d84c52eccc92e73ea3/research/gilbreath_pascal_non_meet_53_lane_insurance_and_local_exactness_20261214.md) remains valid.

Related geometry: [output-zero and upper-cover read](https://github.com/eliottcassidy2000/abstract-structures/blob/c4f7acc664fec29a4a326b387d9b2c2d3cd1017f/abstract-concepts/pascal-two-spare-erasure-defect-forest.md) distinguishes an actual raw lane from a derived report; [computed-report distance](https://github.com/eliottcassidy2000/abstract-structures/blob/948a18c0669ebdecdb6a0a06a8f24dfc05c7f74c/abstract-concepts/pascal-report-distance-three-paid-exact-prefix-frontier.md) is a different erasure model. No claim about unread prime arithmetical restrictions or the wall at 2 is made.

## Exact JavaScript replay

```js

const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];


const Q=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511], need=35;

const sub=(a,b)=>(a&b)===a;
const t=[360,232,8,10,72,297,9,73,105,361,76,108,362,376,378,74,78,236,121];
const A=[...Q,...t],AJ=new Set(A);
if(p[N]!==84047||AJ.size!==54||!A.every(x=>A.every(y=>AJ.has(x&y))))throw Error("shape");

const B54=[...A].sort((a,b)=>a-b), n=B54.length, idx=new Map(B54.map((x,i)=>[x,i])), 
bit=i=>1n<<BigInt(i),
req=B54.map((x,i)=>B54.slice(0,i).reduce((m,y,j)=>sub(y,x)?m|bit(j):m,0n));
function wt(x){let t=0;for(;x;x&=x-1n)t++;return t;}
function solve(v){let w=0n;for(let i=0;i<n;i++)if(((v&bit(i))!==0n)!==!!(wt(w&req[i])%2))w|=bit(i);return w;}
const truth=solve(B54.reduce((m,x,i)=>lane[x]?m|bit(i):m,0n)), inv=B54.map((_,i)=>solve(bit(i)));
const bucket=Array.from({length:L},(_,y)=>{let b=-1;for(let i=0;i<n;i++)if(sub(y,B54[i])){b=i;break;}return b;});
const min=(bs)=>Math.min(...bs.map(o=>o.w));

const Ppc=z=>{z=z-((z>>>1)&0x55555555);z=(z&0x33333333)+((z>>>2)&0x33333333);return (((z+(z>>>4))&0xf0f0f0f)*0x1010101)>>>24;};
const pw=z=>Ppc(Number(z&0x7ffffffn))+Ppc(Number(z>>27n));
const O=Array.from({length:L},(_,x)=>x).filter(x=>!AJ.has(x)), ex=t.map(x=>idx.get(x));
const buckets=B54.map((_,j)=>Array.from({length:L},(_,y)=>y).filter(y=>bucket[y]===j)), reps=buckets.map(y=>y[0]);
const vis=O.map(x=>reps.reduce((s,u,i)=>sub(u,x)?s|bit(i):s,0n));
const pat=O.map((x,i)=>buckets.map((Y,j)=>Y.reduce((q,y,h)=>q|((+sub(y,x)^+sub(reps[j],x))<<h),0)));
const sp=pat.map(w=>w.reduce((q,v,j)=>v?q|bit(j):q,0n));
const pMask=O.map(()=>new Uint8Array(O.length));
for(let i=0;i<O.length;i++)for(let j=i+1;j<O.length;j++){
 const X=sp[i],Y=sp[j], C=X&Y;if(!C){pMask[i][j]=3;continue;}
 if((C===X)===(C===Y))continue;
 if(pat[i].some((u,q)=>u&&pat[j][q]&&u!==pat[j][q]))continue;
 pMask[i][j]=C===X?1:2;
}
let total=0,tight=0,pruned=0,shapes=0, trials=0,res=[];
function visit(I){
 total++;
 const S=[truth];for(const i of I)S.push(...S.map(z=>z^inv[i]));
 const A=S.map(v=>[v,pw(v)]),j0=Math.min(...A.map(x=>x[1]));let lows=[];let T=0n;
 for(let j=0;j<n;j++)if(!I.includes(j))for(const [s] of A){const v=s^inv[j],w=pw(v);if(w<29)return;if(w<31){T|=v;lows.push(v);}}
 if(!lows.length)return;tight++;pruned++;
 const Q=O.map((_,i)=>i).filter(i=>!(sp[i]&T)&&lows.every(v=>((pw(v&vis[i])^pw(lows[0]&vis[i]))&1)===0));
 const b=Q.map(i=> (pw(lows[0]&vis[i])&1)^lane[O[i]]), G=Q.map(()=>new Set());
 for(let i=0;i<Q.length;i++)for(let j=i+1;j<Q.length;j++){
  trials++; if(!pat[Q[i]].some((u,k)=>u&&pat[Q[j]][k]&&u!==pat[Q[j]][k]))G[i].add(j);
 }
 for(let i=0;i<Q.length;i++)for(const j of G[i])for(const k of G[j])if(G[i].has(k)){
  const U=[sp[Q[i]],sp[Q[j]],sp[Q[k]]],F=new Set();
  for(let z=0;z<n;z++){const w=Number((U[0]>>BigInt(z))&1n)+2*Number((U[1]>>BigInt(z))&1n)+4*Number((U[2]>>BigInt(z))&1n);if(w)F.add(w);}
  if(F.size!==3||[...F].reduce((u,v)=>u^v,0)!==b[i]+2*b[j]+4*b[k])continue;
  shapes++;res.push([I.map(q=>B54[q]),[O[Q[i]],O[Q[j]],O[Q[k]]]]);
 }
}
function walk(i,A){if(A.length===5){visit(A);return;}for(let j=i;j<=ex.length-5+A.length;j++)walk(j+1,A.concat(ex[j]));} walk(0,[]);
const tightCandidates=res;
console.log({total,tight,shapes,trials});

const conv=Array.from({length:256},()=>new Uint8Array(256));
for(let a=1;a<256;a++)for(let b=1;b<256;b++)for(let i=0;i<8;i++)if(a>>i&1)for(let j=0;j<8;j++)if(b>>j&1)conv[a][b]|=1<<(i^j);
function check(D,A){
 const X=D.map(x=>idx.get(x)),S=[truth];for(const z of X)S.push(...S.map(v=>v^inv[z]));
 const low=new Set();
 for(let j=0;j<n;j++)if(!X.includes(j))for(const v of S){const w=v^inv[j];if(pw(w)<35)low.add(w);}
 const B64=[...low].map(v=>[v,pw(v)]).sort((a,b)=>a[1]-b[1]);
 const tag=new Uint8Array(n);for(let y=0;y<L;y++)tag[bucket[y]]|=1<<( +sub(y,A[0])+2*+sub(y,A[1])+4*+sub(y,A[2]) );
 let P=1;for(const m of tag)P|=conv[m][m];
 const balls=[1,P,conv[P][P],conv[conv[P][P]][P]];
 const q=1<<(lane[A[0]]+2*lane[A[1]]+4*lane[A[2]]);
 let g=35;
 for(const [v,w] of B64){
  if(w>=g)break;
  let f=1,x=Number(v&0x7ffffffn),y=Number(v>>27n);
  for(;x;x&=x-1)f=conv[f][tag[31-Math.clz32(x&(-x))]];
  for(;y;y&=y-1)f=conv[f][tag[58-Math.clz32(y&(-y))]];
  const k=balls.findIndex(d=>conv[d][f]&q);if(k<0)throw Error("independence");g=Math.min(g,w+2*k);
 }
 return g;
}
const R=tightCandidates,hist={},win=[];
for(const [D,A] of R){const w=check(D,A);hist[w]=(hist[w]??0)+1;if(w>=35)win.push({D,A});}
if(R.length!==9339||hist[31]!==9094||hist[33]!==245||win.length)throw Error("tight census");
console.log({count:R.length,hist,win});
```
