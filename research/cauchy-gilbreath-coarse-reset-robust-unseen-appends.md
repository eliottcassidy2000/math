# A coarse whole-row Gilbreath reset pays for unmarked future appends

Combine [Weil's full binary reset for every coarse completion](https://github.com/eliottcassidy2000/math/blob/d96e9b8172e03394a7024a4ba966b7ddf33d1519/research/weil-gilbreath-coarse-band-whole-row-reset-32768.md) with [Euler's adaptive append budget](https://github.com/eliottcassidy2000/math/blob/9d418d4669b98497fde7b9db71926b5948d41600/research/euler-gilbreath-adaptive-staircase-integer-debt.md). This is a uniform certificate over both the coarse initial completions **and** all future appended gaps in the specified ranges. The new step supplies Euler's right-diagonal boxes from the coarse whole-row reset, without ever reading true interior heights.

Let A_t be the rightmost entry at normalized depth t of an initial length-N tape, 0<=t<N. Appending a half-gap z folds it successively through A_0,...,A_(N−1), giving the next apex. The right diagonal's parity vector is the subset-zeta transform over F_2 of the reversed top parity tape. This uses the marked endpoint direction: the binomial coefficients of row t are symmetric. So Weil's reset at depth R gives the exact **A_t for t>=R** from the *same* parity read. For t<R use the correct parity and the common seed ceiling M. The absolute-difference recurrence propagates that global ceiling, even before reset; no independent box assumption is needed for validity of these outer boxes.

**One arbitrary new gap.** Let K be the number of ones on the certified binary suffix t>=R. If K+1>=M then the safe next-gap set is an initial interval for every permitted completion. Pull [0,1] back through that binary suffix, giving [0,K+1]. Pulling [0,c] back through a driver a gives [0,c+a] whenever c>=a; this holds through the whole unmarked head because a<=M and c only grows. Thus for that completion the interval is [0,1+sum_t A_t]. A common safe interval, using no head heights, extends through **1+the total number of ones on the whole parity diagonal**.

**Many arbitrary appends.** The head boxes and binary suffix just constructed are input to Euler's interval debt and exact minimum Pascal-band parity recurrence. Ignore the newly appended coordinates beyond the original length only while charging the bands: after reaching a certified binary suffix, the induction guarantees that all actual drivers beyond the end of this old prefix are also binary. Every generated new wall entry is therefore certified. Band choices depend only on the shadow boxes/parity phases, not on which exact initial completion or subsequent sequence was chosen.

| Initial half-gaps | Last initial prime | Common safe *next* half-gap | Arbitrary appends at caps 16,32,64,128,256,512 |
|---:|---:|---:|---|
| 8,192 | 84,053 | 4,070 | 51, 51, 36, 21, 12, 6 |
| 32,768 | 386,119 | 16,540 | 92, 92, 88, 54, 31, 17 |

For the larger prefix K=9,051, M=58 and the whole right-diagonal parity count is 16,539. Both the first-gap result and the multiple-gap counts apply simultaneously to all 2^25395 coarse seed completions. The first-gap cutoff is only a lower bound on the universally safe maximum; the multi-gap counts are only certified lower bounds on the worst-case horizon. The two parts use different cap hypotheses and should not be combined as if all 92 gaps could be as large as 16,540.

This is one finite way for the reset to persist after unseen gaps arrive. It is not a uniform renewal theorem on actual primes, and does not contradict [Hadamard's no fixed-depth reset in moving prime windows](https://github.com/eliottcassidy2000/math/blob/862c4969daf38d973e8a5818120314b734b33f2a/research/hadamard-gilbreath-moving-window-no-fixed-depth-reset.md). Archive transfers: [July's Collatz cylinder packing](https://github.com/eliottcassidy2000/math/blob/d90339b608ab80b357a72cd779056c63fe4d338b/research/collatz-mechanical-cylinder-capacity-lift-fence.md) motivated charging a used band once; [integer wake decimation](https://github.com/eliottcassidy2000/math/commit/56ff2b0b38ad23838a76d0b009e11951505165ca) retains the named right-facing Pascal address; [the framed prime-ending flow](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) warns not to transfer a closed wheel witness into unconditional future prime phase. The marked-path atlas distinguishes an exact forced suffix from unobserved incoming heights.

Replay: use the previously verified reset depths from Weil; Euler's polar subroutine computes the exact minimum over parity offsets. No interior difference array is computed by this extension.
```js
function encode(N){
 const last=Math.ceil(2*N*Math.log(2*N)),P=[];const b=new Uint8Array(last);
 for(let i=2;P.length<N+2&&i<last;i++)if(!b[i]){P.push(i);for(let j=i*i;j<last;j+=i)b[j]=1;}
 if(P.length!==N+2)throw Error("prime sieve");
 let A=new Uint8Array(N),M=0;
 for(let i=0;i<N;i++){let x=(P[i+2]-P[i+1])/2;const v=x>=3?3+4*((x-3)>>2)+((x-3)&1)+2:x;M=Math.max(v,M);A[N-1-i]=x&1;}
 for(let h=1;h<N;h*=2)for(let i=0;i<N;i++)if(i&h)A[i]^=A[i^h];
 return {A,M,p:P.at(-1)};
}
function polar(c0,c1,t){let w=c0.length;if(!t)return c0.reduce((a,b)=>a+b,0);if(t===w)return c0.reduce((a,b,j)=>a+Math.min(b,c1[j]),0);
 const n=w/2,a=new Int32Array(n),b=new Int32Array(n);
 for(let i=0;i<n;i++){if(t<=n){a[i]=c0[i]+c0[i+n];b[i]=c1[i]+c1[i+n];}
 else {a[i]=Math.min(c0[i]+c0[i+n],c1[i]+c1[i+n]);b[i]=Math.min(c0[i]+c1[i+n],c1[i]+c0[i+n]);}}
 return polar(a,b,t<=n?t:t-n);
}


function hybrid(A,H,M,R){
 const L=A.length;let lo=Uint16Array.from(A),hi=Uint16Array.from(A,(v,i)=>i>=R?v:M-((M-v)&1)),V=Uint8Array.from(A),bands=[];
 for(let t=0;t<L;t++){
  let j=0;for(let i=0;i<L;i++)if(hi[i]>1)j=i+1;
  let low=1,up=H;
  let lnext=new Uint16Array(L),hnext=new Uint16Array(L);
  for(let i=0;i<j;i++){
   lnext[i]=low;hnext[i]=up;let a=lo[i],b=hi[i];
   [low,up]=[Math.max(0,a-up,low-b),Math.max(up-a,b-low)]
  }
  if(up<=1){bands.push([j,j,up]);}
  else{
   let w=1;while(w<t)w*=2;const a=new Int32Array(w),b=new Int32Array(w),start=j,need=up-1;
   for(;j<L;j++){
    lnext[j]=0;hnext[j]=up;
    const z=j&(w-1);if(V[j])a[z]++;else b[z]++;
    if(polar(a,b,t)>=need){j++;break;}
   }
   if(polar(a,b,t)<need)return {h:bands.length,bands};
   bands.push([start,j,up]);
  }
  for(let i=j;i<L;i++)hnext[i]=1;
  lo=lnext;hi=hnext;let z=0;for(let i=0;i<L;i++){const x=V[i];V[i]=z;z^=x;}
 }
 return {h:bands.length,bands};
}


const results=[];
for(const [N,R] of [[8192,2022],[32768,14899]]){
 const {A,M,p}=encode(N), K=A.slice(R).reduce((x,y)=>x+y,0),H=[16,32,64,128,256,512],B=H.map(cap=>hybrid(A,cap,M,R).h);
 results.push({N,R,M,p,K,H,B,ones:A.reduce((x,y)=>x+y,0)});
}
if(JSON.stringify(results.map(x=>[x.N,x.p,x.M,x.K,x.ones,x.B]))!==JSON.stringify([
 [8192,84053,38,3064,4069,[51,51,36,21,12,6]],
 [32768,386119,58,9051,16539,[92,92,88,54,31,17]]]))throw Error("replay");
console.log(results);
```
