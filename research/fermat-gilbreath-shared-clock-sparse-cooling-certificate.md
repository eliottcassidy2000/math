# One dyadic difference tape certifies a whole capped Gilbreath packet

The [bounded future certificate](https://github.com/eliottcassidy2000/math/blob/e70dee415f118c7756a6637e98dabf792ea0f763/research/fermat-gilbreath-eight-step-cap-without-future-carries.md) computed every possible incoming parity mask on each future row. This certificate can be weaker, but it needs just one sparse marked binary tape at the start, and no candidate histories or future parity rows. It separates the carry arithmetic from a specific parity supply question.

Let X be an initially cold suffix (digits 0 or 1) of the true half-gap right edge, length W. Bound the initial whole edge by M and every future half-gap by B, so all future cells are at most H=max(M,B). Let T be the proposed number of appends and P the least power of two at least T. For each j with j+P<W, the marked observation is
```
E_j=X_j XOR X_(j+P).
```
All claims below assume the initial suffix is actually cold; observing E alone does not prove that assumption. If H≤1 every endpoint remains binary automatically.

Let Y_s be the parity of the same growing suffix after s appends. Write D=1+S, where S shifts one place toward the old apex. The actual absolute-difference update, reduced modulo two, gives D Y_s=Y_(s−1) independently of the incoming parity. Therefore for all marked j
```
E_j=(D^(P+s)Y_s)_j.
```
The dyadic P makes this the XOR of exactly w_s=2^(1+popcount(s)) positions between j and j+P+s, for 0≤s<T by Lucas's rule. On any interval [a,b] containing D_s marked differences equal to one, each such difference requires at least one odd cell. Each odd cell can service at most w_s of these differences (one for each offset in the fixed stencil), so there are at least ceil(D_s/w_s) ones in Y_s on [a,b+P+s]. No probabilistic assumption or carry input is used.

## A sparse deterministic certificate

At age zero let a=0. For each s=0,…,T−1 choose an ordered interval [a,b] in the marked tape with at least w_s(H−2)+1 ones among its E_j. Advance a to b+P+s+1. The old suffix is cold from a before this step, by induction. Its observed parity ones on [a,b+P+s] are therefore actual integer 1's. The new height entering that interval is at most H; every driver 1 cools it by one while above 1, and the H−1 certified ones suffice. Hence the new suffix is cold from the advanced a and in particular at the endpoint. The indices are valid whenever b+P<W. Only the locations and paired bits of the named E_j=1 need a certificate; all unused E digits can be ignored. Choosing the smallest possible b greedily minimizes each next a for this particular criterion. If T=P=2^k, the total proposed witness count is 2·3^k(H−2)+T; this is a sufficient **ordered** supply, not a claim that an unmarked total count suffices.

As before the full first-difference apex evolves by |2u−a| from the old full apex a and the normalized endpoint u. Starting with a=1, every certified normalized endpoint gives the next full apex 1. Thus this is a genuine finite continuation from a verified seed under the stated gap cap, not only preservation of parity.

## Replay on actual primes through 100,000

The E tape and H bound were obtained before looking at future appends. Actual future primes were used only to count how often the specified cap B held. The proof of a pass covers all positive even gap replacements obeying the cap.

| T | B (half-gap cap) | starts | certifiable | actual eligible | both | last uncertified starting prime |
|---:|---:|---:|---:|---:|---:|---:|
|4|16|9586|9050|8841|8309|4373|
|4|32|9586|8473|9582|8469|9133|
|4|64|9586|7319|9586|7319|20887|
|8|16|9582|7946|8140|6562|31477|
|8|32|9582|6226|9574|6219|32503|
|8|64|9582|2775|9582|2775|69929|

For eight future gaps at most 64, every eligible checked start after 32,503 was certified by this one tape. The complete table gives 6,219 covered out of 9,574 eligible overall, with most failures at early starts. No all-prime discrepancy estimate for the marked E_j is assumed or proved. That is a tractable next arithmetic target, distinct from forecasting every individual future carry.

```js
function census(N=100000,caps=[16,32,64],Ts=[4,8]){
 const sieve=new Uint8Array(N+1),p=[];for(let n=2;n<=N;n++)if(!sieve[n]){p.push(n);for(let j=n*n;j<=N;j+=n)sieve[j]=1;}
 const stats=Ts.flatMap(T=>caps.map(B=>({T,B,starts:0,cert:0,actual:0,both:0,first:null,lastMiss:null})));
 const A=new Uint32Array(p.length);const pop=i=>{let n=0;while(i){i&=i-1;n++;}return n};let L=0;
 for(let i=2;i<p.length;i++){
   let a=(p[i]-p[i-1])/2,hot=-1,M=1;
   for(let j=0;j<=L;j++){const o=A[j];A[j]=a;M=Math.max(M,a);if(a>1)hot=j;a=Math.abs(a-o);}
   L++;if(A[L-1]>1)throw Error('initial apex');
   const m=hot+1,W=L-m;
   for(const r of stats){
     if(i+r.T>=p.length||!W)continue;r.starts++;
     let eligible=true;for(let j=i+1;j<=i+r.T;j++)if((p[j]-p[j-1])/2>r.B)eligible=false;
     if(eligible)r.actual++;
     const H=Math.max(M,r.B);let P=1;while(P<r.T)P*=2;
     let b=0,ok=true;
     for(let s=0;s<r.T;s++){
      const gain=2**(1+pop(s))*(H-2)+1;
      let hits=0,k=b;for(;k+P<W;k++){hits+=A[m+k]^A[m+k+P];if(hits>=gain)break;}
      if(k+P>=W){ok=false;break;}
      b=k+P+s+1;
     }
     if(ok){r.cert++;if(eligible)r.both++;if(r.first===null)r.first=p[i];}
     else r.lastMiss=p[i];
   }
 }
 return stats;
}
console.log(census());
```
