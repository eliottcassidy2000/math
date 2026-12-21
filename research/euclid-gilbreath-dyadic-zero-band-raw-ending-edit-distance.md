# Exact raw prime-ending edit distance to a silent Gilbreath collar

[Riemann's chord identity](https://github.com/eliottcassidy2000/math/blob/6c8b82dfb22ece8232a8c462722401af35cd7ee1/research/riemann-gilbreath-dyadic-prime-ending-chord-tensor.md) says the length-L band at driver depths L,…,2L−1, with L a power of two, is silent exactly when its L+1 raw ending comparisons across offset L are all equal. [Hadamard's first-hit bound](https://github.com/eliottcassidy2000/math/blob/e4480f06794d0915cfaa62b199eed652b25447b3/research/hadamard-gilbreath-dyadic-driver-exact-prime-ending-distance.md) measures disagreements between the two compared words. Here the metric is different: how many *distinct raw prime endings* have to change to silence several named endpoints? One ending can be shared by two comparisons and by many endpoint windows.

Take M consecutive marked endpoints with enough raw history, and number their union of 2L+M raw endings from 0. Two consecutive comparison windows overlap in L comparisons, so if all vanish their constants must agree. Consequently total silence is equivalent to s_i XOR s_(i+L)=c for all 0≤i<L+M, for one common c∈{0,1}. The comparison graph is the union of L paths, indexed by residue mod L. Write v_j for each path's number of vertices:
```
v_j = 1 + floor((2L+M−1−j)/L),  0≤j<L.
```

**Exact distance for any word.** On path j write w_j for its number of ones and z_j for the count after XOR with 0101… along the path. The fewest changes to silence all M bands is
```
min( Σ_j min(w_j,v_j−w_j),  Σ_j min(z_j,v_j−z_j) ).
```
Indeed c=0 makes each path constant, c=1 makes it alternating, and in either case the initial bit is an independent choice per path. The outside min chooses the same c globally. This is a one-pass raw-prime-endings calculation. It is not the Hamming weight after Pascal folding.

**Sharp worst-case distance.** Put S=Σ_j floor(v_j/2), and let B be the number of paths with v_j≡2 mod 4. The covering radius is exactly
```
S − ceil(B/2).
```
Each path's two contributions are individually at most floor(v/2). For v≡2 mod 4, both cannot attain that number: the alternating XOR toggles v/2 odd many bits, so toggles the parity of the weight. Thus the sum of the two global deficits from S is at least B, forcing one deficit at least ceil(B/2). At all other lengths both contributions can be maximal: choose half the alternating-marked positions if that shore has even size, and enough unmarked positions to make the total weight floor(v/2). If the marked shore has odd size and v is odd, choose its lower half to make the twisted weight ceil(v/2). On v≡2 mod 4, simply balance the full weight and take the lower or upper integer half on the marked shore; the contributions are exactly (v/2,v/2−1). Alternating XOR interchanges them. Assign the two orientations as equally as possible across the B exceptional paths. This attains the upper bound. Exhaustive replay checked 29 (L,M) pairs up to 21 raw bits.

For one endpoint and L even the radius is exactly L/2. At L=128 the two compared words share one raw ending, and 64 raw edits always suffice, with exact worst cases. At M=L the paths all have three vertices, the radius is L, and the constants at the M endpoints cannot be chosen independently.

This is the geometric raw-bit metric of the [finite coarse renewal certificate](https://github.com/eliottcassidy2000/math/blob/bd026b61d6a485373be562ff4578b88e357f26df/research/gilbreath-million-gap-coarse-parity-renewal-368-and-219-driver-certificates.md), not a bound on its integer incoming height. The worst case ranges over binary ending words, not realizable blocks of primes. The formula itself evaluates an actual prime-ending window exactly.


## Million-gap prime replay: 128 consecutive silent bands cost at least 74 raw edits

Use L=M=128 and all 1,048,577 consecutive odd primes from 3 through 16,290,089. Each length-384 prime-ending window supplies 128 named endpoints. On its 128 three-vertex paths the constant-mode cost is the count of nonconstant triples, and the alternating-mode cost is the count of nonalternating triples. Sliding the window adds one triple and drops one triple, so the scan is linear after sieving.

Across all 1,048,194 windows, the distance ranges from **74 to 107**. The minimum occurs once, at raw starting index 799,966 (zero-based, prime 3 at index 0). The maximum occurs four times, first at 530,955. Thus the confirmed million-gap panel tolerates any 73 flipped raw endings in a window *against total silence at all 128 endpoints*. This does not guarantee 76 ones at any one named endpoint, nor does it remove the need for the binary reset when certifying the wall.

```js
const L=128,N=1<<20,lim=16290089,sieve=new Uint8Array(lim+1),a=new Uint8Array(N+1);
for(let i=3;i*i<=lim;i+=2)if(!sieve[i])for(let j=i*i;j<=lim;j+=2*i)sieve[j]=1;
let k=0;for(let i=3;i<=lim;i+=2)if(!sieve[i])a[k++]=(i>>1)&1;
const hist=new Uint32Array(L+1);let c0=0,c1=0,min=L+1,max=-1,lo=-1,hi=-1;
const add=(i,sgn)=>{
  const b=a[i],c=a[i+L],d=a[i+2*L];
  c0+=sgn*((b===c&&c===d)?0:1);
  c1+=sgn*((b!==c&&c!==d)?0:1);
};
for(let i=0;i<L;i++)add(i,1);
for(let i=0;i+3*L<=k;i++){
  const d=Math.min(c0,c1);hist[d]++;
  if(d<min){min=d;lo=i;}if(d>max){max=d;hi=i;}
  if(i+3*L<k){add(i,-1);add(i+L,1);}
}
console.log({k,min,max,lo,hi,count:hist.reduce((x,y)=>x+y),nmin:hist[min],nmax:hist[max]});
```


## One arbitrary wrong ending: 400 driver positions suffice on the same panel

The joint-silence test above does not imply the cap-77 threshold of 76 ones at an individual endpoint. We verified that stronger threshold separately for a single raw mistake. If raw ending at offset i from p_j is flipped, Pascal's identity shows that driver r toggles exactly when i is a submask of r+1, since each half-gap parity is the XOR of its two prime endings. The newest ending flips the whole band, rather than one report.

For each endpoint and each possible raw offset, count the change using the exact Hamming intersection with that mask. Across all eligible endpoints j≥400 in the same million-gap tape, the minimum remaining number of ones in rows 146–399 after zero or one arbitrary raw flip is **82**. The first minimum is at j=443539: the true count is 88, and flipping offset 228 leaves 82. Thus every such endpoint still passes the 76-one test with the known cap and binary reset, after one arbitrary raw-ending flip. This is invariance of the finite decision on all one-flip perturbations of the verified prime data, not error correction over arbitrary prime tapes.

The 368-position bound for clean input does not extend to this error model. Among endpoints j≥368, there are 85 that can drop below 76 under one raw flip; the sharp drop is 90→68 at j=33858 with offset 260. The 400-position sufficient length is not claimed minimal. Earlier wall endpoints are covered by the original clean certificate, not by this finite one-error strengthening.

The replay below packs all depths at each endpoint. A sorted mask scan can stop when even losing every bit in the next mask cannot improve the current record minimum or change the failure count. This is distinct from [Euler's location-dependent bound](https://github.com/eliottcassidy2000/math/blob/fbf27468767796b67ff19d108a56c386a7012f5a/research/euler-gilbreath-million-raw-parity-error-bound.md), which controls perturbations of the raw half-gap bit rather than its shared prime-ending inputs.

```js
const N=1<<20,R=146,K=400,L=16290089;
const a=new Uint8Array(N),s=new Uint8Array(L+1);
for(let i=3;i*i<=L;i+=2)if(!s[i])for(let j=i*i;j<=L;j+=i+i)s[j]=1;
let p=3,n=0;for(let i=5;i<=L;i+=2)if(!s[i]){a[n++]=((i-p)>>1)&1;p=i;}
if(n!==N)throw Error(n);
const rows=Array.from({length:Math.ceil((K-R)/32)},()=>new Uint32Array(N));
for(let r=0;r<K;r++){
 if(r>=R){const v=rows[(r-R)>>5],bit=1<<((r-R)&31);for(let j=r+1;j<N;j++)if(a[j-1-r])v[j]|=bit;}
 for(let i=0;i<N-r-1;i++)a[i]^=a[i+1];
}
function pc(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return ((((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24);}
function run(k){
 const ww=Math.ceil((k-R)/32),tr=(k-R)&31,last=tr?2**tr-1:0xffffffff,ms=[];
 for(let i=0;i<=k;i++){const m=new Uint32Array(ww);let w=0;for(let r=R;r<k;r++)if((i&(r+1))===i){w++;m[(r-R)>>5]|=1<<((r-R)&31);}if(w)ms.push({i,w,m});}
 ms.sort((a,b)=>b.w-a.w);
 let worst=1000,witness=null,fails=0,checked=0;
 for(let j=k;j<N;j++){
  let w=0;for(let t=0;t<ww-1;t++)w+=pc(rows[t][j]);w+=pc(rows[ww-1][j]&last);
  let b=w,ix=null;
  for(const x of ms){if(x.w===k-R){if(k-R-w<b){b=k-R-w;ix=x.i;}continue;}
    if(w-x.w>=Math.min(b,Math.max(worst,76)))break;
    let u=0;for(let t=0;t<ww;t++)u+=pc(rows[t][j]&x.m[t]);const v=w+x.w-2*u;checked++;if(v<b){b=v;ix=x.i;}}
  if(b<76)fails++;if(b<worst){worst=b;witness=[j,w,ix];}
 }return {k,worst,witness,fails,checked,masks:ms.length};
}
for(const k of [368,400])console.log(run(k));
```
