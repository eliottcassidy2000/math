# Actual prime rows: parity records through depth 512 and a uniform large-divisor bound

I scanned the genuine consecutive odd-prime half-gaps through 10⁸ (5,761,454 odd primes) and retained actual absolute differences for the odd-divisor tests. The largest constant parity runs at any depth 0–512 are **29 zero bits** at depth 128 and **30 one bits** at depth 127, as finite records only. Both records have the same underlying prime endpoints **640139 and 642281**. An independent trial-division replay of those 158 consecutive primes, followed by literal absolute differences, gives **thirty actual 1s**, hence **twenty-nine actual 0s** in the next row. The first 128 prime residues have 69 entries of type 3 mod 4. Thus this particular patch is not explained by a long homogeneous base congruence run.

The table below keeps the maximum row value and separates runs divisible by q (zero allowed) from runs of **positive** multiples of q. Each pair is `all/positive`, so 29/1 is not evidence of 29 arithmetic divisibility hits away from zero. In particular at depth 128 the row maximum is 21 and the maximum positive-multiple run for 3,5,7,11 is just one, even though the zero-inclusive bound is 29 for each. This is not a statement about other primes or depths beyond the scan.

```
depth  parity-0  parity-1  max   q=3   q=5   q=7   q=11   q=65
0 15 26 110 15/15 8/8 6/6 3/3 1/1
1 25 21 107 14/13 7/7 5/5 6/5 3/2
2 24 19 105 19/15 11/7 9/6 9/5 7/1
3 23 20 101 18/12 11/7 10/6 8/5 7/2
4 22 21 97 17/11 11/7 9/5 9/4 9/1
5 21 25 95 16/14 12/7 12/7 12/4 12/2
6 24 23 95 15/11 12/7 12/7 12/5 12/1
7 23 25 95 18/11 14/7 14/9 14/6 14/2
8 24 21 78 17/11 17/7 17/8 17/5 17/1
15 21 19 73 20/11 20/8 20/9 20/8 20/4
16 20 21 72 19/11 19/9 19/7 19/3 19/1
31 26 21 64 26/15 26/10 26/9 26/8 26/0
32 25 20 63 25/7 25/6 25/4 25/4 25/0
63 19 23 52 19/12 19/11 19/8 19/8 19/0
64 22 20 52 22/5 22/5 22/3 22/2 22/0
95 23 21 39 23/9 23/8 23/6 23/6 23/0
127 23 30 21 23/7 23/5 23/6 23/5 23/0
128 29 23 21 29/1 29/1 29/1 29/1 29/0
```

Powers of two are treated as bitwise operations only for parity. The adjacent-absolute operation reduces to XOR modulo 2, so the packed parity scan is exact. At odd divisors it does **not** reduce to a linear recurrence; the replay uses actual absolute rows. The [zero-run strip result](https://github.com/eliottcassidy2000/math/blob/d9b5b55c677308f5377dcf5d185eabb1a720b780/research/weil-gilbreath-zero-run-drive-sharp-crossing.md) can use a finite boundary cap only on the actual supplied row and window; these observations do not identify that boundary for an arbitrary Gilbreath failure.

## Unconditional bound when the modulus is large relative to the depth

Let r outputs in row d have all their underlying consecutive primes in [X,2X]. Among those outputs let k be positive multiples of an integer q≥2. Each positive output at least q has an underlying light cone containing a half-gap at least q: the absolute difference of two nonnegative numbers never exceeds their maximum. A single original gap can serve at most d+1 of the r light cones. Counting total half-gap length therefore gives

    k q/(d+1) <= (last underlying prime − first underlying prime)/2.

This is a positivity argument, independent of signs in the higher difference rows. The actual-prime count in the underlying interval is exactly r+d+1. The proof of [Baker–Harman–Pintz](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31) gives a uniform positive lower proportion of X^(21/40)/log X primes per interval of length comparable to X^(21/40) in this dyadic range. Subdivide the underlying interval into disjoint such intervals and one shorter remainder. Its length is O((r+d)log X+X^(21/40)). Consequently, uniformly in q and d,

    k <= C (d+1)[(r+d)log X + X^(21/40)]/q.

For a run of positive multiples only, if q≥2C(d+1)log X, absorb the r terms and get

    r = O(d + (d+1)X^(21/40)/q).

More generally a long zero-inclusive run has small positive fraction when q dominates (d+1)log X. The estimate places no restriction on an all-zero run and does not settle the fixed small odd primes. This is not a bound on prime gaps at the Cramér scale. It applies to actual consecutive primes without any affine-tape hypothesis, unlike the [flat-seam wheel](https://github.com/eliottcassidy2000/math/blob/cc962e5be6760a2fff7c553c133f6963253be37f/research/weil-gilbreath-flat-sixth-row-five-wheel-rigidity.md). The light-cone overlap count is the same bookkeeping distinction used in the [Pascal footprint argument](https://github.com/eliottcassidy2000/abstract-structures/blob/af5fdea097d69018b2490aa966f7526ce8a39dfd/abstract-concepts/gilbreath-pascal-footprint-zero-run-crossing.md); no prime-distribution conclusion follows from that synthetic model alone.

## Replay

```js
function primesUpTo(X){
 const flag=new Uint8Array((X>>1)+1);
 for(let p=3;p*p<=X;p+=2)if(!flag[p>>1])for(let i=p*p;i<=X;i+=2*p)flag[i>>1]=1;
 let n=0;for(let p=3;p<=X;p+=2)n+=!flag[p>>1];
 const P=new Int32Array(n);let k=0;
 for(let p=3;p<=X;p+=2)if(!flag[p>>1])P[k++]=p;
 return P;
}
function parityScan(P,D){
 const N=P.length-1,B=new Uint16Array(1+Math.ceil(N/16));
 for(let i=0;i<N;i++)if(((P[i+1]-P[i])/2)&1)B[i>>4]|=1<<(i%16);
 const pre=new Uint8Array(65536),suf=new Uint8Array(65536),peak=new Uint8Array(65536),pos=new Uint8Array(65536);
 for(let x=0;x<65536;x++){
  let a=0,b=0;while(a<16&&(x>>a&1))a++;while(b<16&&(x>>(15-b)&1))b++;
  pre[x]=a;suf[x]=b;let c=0;
  for(let j=0;j<16;j++){c=x>>j&1?c+1:0;if(c>peak[x]){peak[x]=c;pos[x]=j-c+1;}}
 }
 const out=[];
 for(let d=0;d<=D;d++){
   const n=N-d,W=n>>4;
   let l0=0,l1=0,s0=0,s1=0,m0=0,m1=0,c0=0,c1=0;
   for(let j=0;j<W;j++){
    const x=B[j],y=x^65535,t=j<<4;
    let v=c0+pre[y];if(v>l0){l0=v;s0=t-c0;}
    v=c1+pre[x];if(v>l1){l1=v;s1=t-c1;}
    if(peak[y]>l0){l0=peak[y];s0=t+pos[y];}
    if(peak[x]>l1){l1=peak[x];s1=t+pos[x];}
    c0=y===65535?c0+16:suf[y];c1=x===65535?c1+16:suf[x];
   }
   for(let i=W<<4;i<n;i++){const b=B[i>>4]>>(i%16)&1;
    c0=b?0:c0+1;c1=b?c1+1:0;
    if(c0>l0){l0=c0;s0=i-c0+1;}if(c1>l1){l1=c1;s1=i-c1+1;}
   }
   out.push([[l0,s0,P[s0],P[s0+l0+d]],[l1,s1,P[s1],P[s1+l1+d]]]);
   if(d<D)for(let i=0;i<=W;i++)B[i]^=(B[i]>>>1)|((B[i+1]&1)<<15);
 }
 return out;
}
function exactScan(P,depths,Qs){
 const N=P.length-1,A=new Uint16Array(N);
 for(let i=0;i<N;i++)A[i]=(P[i+1]-P[i])/2;
 const out={};
 for(let d=0;d<=depths.at(-1);d++){
   const n=N-d;
   if(depths.includes(d)){
    let max=0;for(let i=0;i<n;i++)if(A[i]>max)max=A[i];
    out[d]={max,Q:{}};
    for(const q of Qs){
     const pass=Array.from({length:max+1},(_,x)=>x%q===0?(x===0?1:2):0);
     let c=0,e=0,Z=0,C=0,E=0,S=0,T=0,W=0,z=0,positive=0;
     for(let i=0;i<n;i++){
      const a=pass[A[i]];
      if(a){c++;if(c>C){C=c;S=i-c+1;}}else c=0;
      if(a===2){e++;positive++;if(e>E){E=e;T=i-e+1;}}else e=0;
      if(a===1){z++;if(z>Z){Z=z;W=i-z+1;}}else z=0;
     }
     out[d].Q[q]={all:[C,S,P[S],P[S+C+d]],positive:E?[E,T,P[T],P[T+E+d]]:[0],zero:[Z,W,P[W],P[W+Z+d]],positiveTotal:positive};
    }
   }
   if(d<depths.at(-1))for(let i=0;i+1<n;i++)A[i]=Math.abs(A[i+1]-A[i]);
 }
 return out;
}
const P=primesUpTo(100000000);
if(P.length!==5761454||P.at(-1)!==99999989)throw Error("prime sieve");
const par=parityScan(P,512), depths=[0,1,2,3,4,5,6,7,8,15,16,31,32,63,64,95,127,128], Qs=[3,5,7,11,65], rows=exactScan(P,depths,Qs);
const record=[0,1].map(j=>par.reduce((a,x,d)=>x[j][0]>a.v[0]?{d,v:x[j]}:a,{v:[0]}));
if(JSON.stringify(record)!=="[{\"d\":128,\"v\":[29,52086,640139,642281]},{\"d\":127,\"v\":[30,52086,640139,642281]}]")throw Error("parity record");
const list=depths.map(d=>[d,...par[d].map(v=>v[0]),rows[d].max,...Qs.map(q=>rows[d].Q[q].all[0]+"/"+rows[d].Q[q].positive[0])].join(" ")).join("\n");
if(list!=="0 15 26 110 15/15 8/8 6/6 3/3 1/1\n1 25 21 107 14/13 7/7 5/5 6/5 3/2\n2 24 19 105 19/15 11/7 9/6 9/5 7/1\n3 23 20 101 18/12 11/7 10/6 8/5 7/2\n4 22 21 97 17/11 11/7 9/5 9/4 9/1\n5 21 25 95 16/14 12/7 12/7 12/4 12/2\n6 24 23 95 15/11 12/7 12/7 12/5 12/1\n7 23 25 95 18/11 14/7 14/9 14/6 14/2\n8 24 21 78 17/11 17/7 17/8 17/5 17/1\n15 21 19 73 20/11 20/8 20/9 20/8 20/4\n16 20 21 72 19/11 19/9 19/7 19/3 19/1\n31 26 21 64 26/15 26/10 26/9 26/8 26/0\n32 25 20 63 25/7 25/6 25/4 25/4 25/0\n63 19 23 52 19/12 19/11 19/8 19/8 19/0\n64 22 20 52 22/5 22/5 22/3 22/2 22/0\n95 23 21 39 23/9 23/8 23/6 23/6 23/0\n127 23 30 21 23/7 23/5 23/6 23/5 23/0\n128 29 23 21 29/1 29/1 29/1 29/1 29/0")throw Error("odd census");
let raw=[];
for(let p=640139;p<=642281;p++){let ok=true;for(let j=2;j*j<=p;j++)if(p%j===0){ok=false;break;}if(ok)raw.push(p);}
let g=raw.slice(1).map((x,i)=>(x-raw[i])/2);
for(let d=0;d<127;d++)g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));
if(raw.length!==158||g.length!==30||g.some(x=>x!==1))throw Error("direct local witness");
console.log(list,record);
```
