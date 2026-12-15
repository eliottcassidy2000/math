# Covered low Pascal digits force odd cells before fifteen rear collar blocks

The [physical radix lanes](https://github.com/eliottcassidy2000/math/blob/d88feee3169a9bec3360a1da257b10b63dd268eb/research/gilbreath-pure-radix-lanes-multiply-physical-ribbon-mass.md) and [two-motif residue test](https://github.com/eliottcassidy2000/math/blob/72f0fb22059d56551a36ccf16f7c949537298994/research/gilbreath-mixed-collar-every-residue-two-motif-certificate.md) can be combined without a large anchor rank requirement. We replace the motifs by a small block-transform test when the ambiguity consists of several final Newton degrees.

**Actual-prime result.** Any hypothetical first Gilbreath failure of either parity at depth d≥28,770,336 requires, in each terminal row e=0,1,2,4,8,16,32, an actual odd cell in **each of 65,536 named residue slots**, strictly before the final fifteen width-65,536 blocks. Each such cell is at least **917,505 columns** left of the corrected endpoint in its own row. The seven rows therefore contain at least 458,752 distinct odd cells outside that rear collar. No endpoint correction is counted. This does not provide an upper bound or settle the integer wall.

## A small transform tests the whole trailing interval

Use the [last-black collar](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md). Let s be the last earlier wall 1 and c=d−s its terminal start column. The Newton polynomial B of degree s agrees with the top half-gap parity before d; at d there can be a single endpoint change. For row e, D_e=Δ^e B agrees with the actual parity in the terminal window 0≤x≤s−e, where x=i−c, except possibly at its last cell. If e>s then D_e is identically zero, ruled out by the certificate below.

Fix a dyadic width Q, a residue u mod Q, and consider f(t)=D_e(Qt+u) in the terminal coordinate. Its Newton degree is at most J=floor((s−e)/Q) by Lucas factoring, including at signed t. Keep the rows t=0,…,J−m, where m≥1; this discards exactly the last m potential blocks, including the ragged one. If no actual odd cell is retained in residue u, then f vanishes at those retained t. Triangular interpolation puts all its coefficients in the consecutive degrees J−m+1,…,J. If J<m, the same conclusion holds with the negative degrees omitted, since f already has degree ≤J.

Now choose a dyadic H with m<H. On any aligned block t=Hv+j (0≤j<H), Lucas factors
```
binom(Hv+j, Ha+b) = binom(v,a) binom(j,b) mod 2.
```
For negative high address this follows from the formal power series factorization (1+z)^(Hv+j)=(1+z^H)^v(1+z)^j. Therefore the low H-point Newton transform of the observed block is supported in the **same** circular arc of m low degree indices, in every aligned block. It suffices that the union of observed coefficient supports is not contained in any such arc. We check the stronger condition that all H indices occur.

The anchored data must pass for all Q starting residues and for all H alignments of the sampled progression into H-blocks: the unknown c fixes a residue and an integer shift of t, hence one of these alignments. For indices before d the parity values of Δ^e B are observed exactly from genuine consecutive-prime half-gaps. In an anchored block of H high indices the Newton coefficients are the Boolean subset XOR transform (the Pascal matrix is its own inverse). All H seen contradict a proper low-degree arc. Taking m=H−1 proves the location claim. When s−e=JQ+r, the latest retained site is at most (J−m+1)Q−1, so the physical distance from the endpoint is at least (m−1)Q+r+1.

This is the one-column analogue of the [Pascal selector proof for full ribbon rank](https://github.com/eliottcassidy2000/math/blob/921e074993d7806e27ef64d5d336aabd8eb06001/research/gilbreath-pascal-two-views-strip-all-ragged-defects.md). That proof can force many independent rows in each ribbon. Here we force only one actual odd cell per residue, but at much wider addresses and with many rear blocks removed.

## Exact receipts

Use Q=65,536, H=16, m=15. The replay sieved 41,943,072 odd-prime half-gaps, ending at prime 816,337,801. The following are sufficient raw prefix lengths D (each full block read and its row-e increment is included):
```
0  393  26804224
1  413  28114945
2  366  25034754
4  368  25165828
8  394  26869768
16  401  27328528
32  423  28770336
```
For e a nonzero power of two the observed row parity is b_i XOR b_(i+e). There is no assumed distribution of prime parity.

```js
function pbits(N){
 const cap=Math.ceil((N+2)*(Math.log(N+2)+Math.log(Math.log(N+2))+2));
 const small=new Uint8Array(Math.floor(Math.sqrt(cap))+1),ps=[];
 for(let p=3;p<small.length;p+=2)if(!small[p]){ps.push(p);for(let j=p*p;j<small.length;j+=2*p)small[j]=1;}
 const b=new Uint32Array(Math.ceil(N/32)+1),seg=new Uint8Array(1<<20);
 let i=0,last=3;
 for(let a=5;i<N&&a<=cap;a+=2*seg.length){
  seg.fill(0);const hi=Math.min(cap+1,a+2*seg.length);
  for(const p of ps){if(p*p>=hi)break;let u=Math.max(p*p,Math.ceil(a/p)*p);if(u%2===0)u+=p;for(let j=(u-a)/2;j<seg.length;j+=p)seg[j]=1;}
  for(let j=0,q=a;i<N&&q<hi;j++,q+=2)if(!seg[j]){if(((q-last)/2)%2)b[i>>>5]|=1<<(i&31);i++;last=q;}
 }
 if(i!==N)throw ["short",i,N];return {b,last};
}
function cover(b,Q,H,R,e){
 const W=Q/32, rr=new Uint32Array(R*W);
 for(let j=0;j<rr.length;j++)rr[j]=e===0?b[j]:b[j]^(e===32?b[j+1]:(b[j]>>>e)|(b[j+1]<<(32-e)));
 const seen=new Uint32Array(H*H*W),todo=new Uint16Array(H*W).fill(32*H),left=new Int32Array(H).fill(Q*H);
 const pc=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return (Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24);};
 const t=new Uint32Array(H);let remaining=H,lastT=-1;
 for(let j=0;j+H<=R;j++){
  let a=j%H;if(!left[a])continue;
  for(let w=0;w<W;w++){
   const K=a*W+w;if(!todo[K])continue;
   for(let u=0;u<H;u++)t[u]=rr[(j+u)*W+w];
   for(let m=1;m<H;m*=2)for(let u=0;u<H;u++)if(u&m)t[u]^=t[u^m];
   let hits=0;for(let u=0;u<H;u++){let idx=K*H+u,newbits=t[u]&~seen[idx];if(newbits){hits+=pc(newbits);seen[idx]|=newbits;}}
   todo[K]-=hits;left[a]-=hits;
  }
  if(!left[a]){remaining--;lastT=j;}
  if(!remaining)return {Q,H,R,e,lastT,D:(lastT+H)*Q+e};
 }
 return {Q,H,R,e,remaining,left:[...left]};
}
const Q=65536,H=16,R=640,{b,last}=pbits(Q*R+32);
if(last!==816337801)throw Error("prime receipt");
for(const [e,D] of [[0,26804224],[1,28114945],[2,25034754],[4,25165828],[8,26869768],[16,27328528],[32,28770336]]){
 const z=cover(b,Q,H,R,e);if(z.D!==D)throw z;
}
```


## Four high ages give a disjoint addition to the two physical lanes

The same test at e=8192,16384,32768,65536 gives these additional cutoffs (e, last starting high block, D):
```
8192  375  25632768
16384  379  25903104
32768  410  27951104
65536  393  26869760
```
Each of these rows has 65,536 actual odd cells paid before the same fifteen rear blocks. Their ages do not overlap the [width-8192 rank tiling](https://github.com/eliottcassidy2000/math/blob/39649bcfa9288ab9876c6e80122f4b1448aae7b2/research/gilbreath-two-selector-8192-physical-collar-mass.md), which uses only ages 0,…,8191. Applying [the pure radix-two physical-lane theorem](https://github.com/eliottcassidy2000/math/blob/d88feee3169a9bec3360a1da257b10b63dd268eb/research/gilbreath-pure-radix-lanes-multiply-physical-ribbon-mass.md) at that width and its verified pure cutoff 134,482,470 gives 515,790,424 odd cells at those low ages. Indeed the count is twice the sum of the rank-(w−1) triangle charges over the tiling. Thus at any first failure beyond that cutoff the full physical collar must contain at least **516,052,568** odd cells altogether. The 262,144 new cells in the sum lie at the four named high ages and at least 917,505 columns to the left of their respective endpoints. They are not a second charge of the earlier tiling.

If adding these ages to the replay above, request Q*R+65536 raw bits instead of Q*R+32. The terminal prime is then 817679987. For depths divisible by 32 replace the row packing loop by the following equivalent word-addressed version:
```js
for(let j=0;j<rr.length;j++)rr[j]=e===0?b[j]:b[j]^b[j+e/32];
```
The low-age receipts above use the original packing for e=1,2,4,8,16.
