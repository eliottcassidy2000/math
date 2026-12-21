# A Gilbreath height reset already stitches the wall, without a parity tail

**PROVED** seam and marker identities, **FINITE-EXACT** million-gap replay. Extend [the aligned sparse reset](https://github.com/eliottcassidy2000/math/blob/8dd85b1440c38c51d9e8887bc2dc730a94b7aafb/research/weil-gilbreath-aligned-sparse-reset-decimated-ending-tail.md), [the recursive certificate](https://github.com/eliottcassidy2000/math/blob/dd0ba9656f39c6bb398e52155df850e3ef944ad5/research/gilbreath-aligned-recursive-sparse-height-and-parity-certificate-million-prefix.md), and [the protected shell theorem](https://github.com/eliottcassidy2000/math/blob/b8eda1d4b425ca734191c5aaedabd382d7f60014/research/gauss-gilbreath-protected-upper-cap-shell.md). The whole top parity tape, cap 77, and selected actual named integer bits are still supplied.

## Stitch at the reset, not a later endpoint

The first-difference row of the prime sequence is (1,2a_0,...,2a_(n−1)) with a the normalized odd-prime gap tape. Write Δ for adjacent absolute differences. At depth t, the nonleading part of that row is 2Δ^t a and the leading bit of the wall evolves from value g_t by
```
g_(t+1) = |g_t − 2(Δ^t a)_0|.
```
If the shell certificate proves Δ^R a binary, prove the wall through depth R using the head of exactly R half-gaps. That head contains the full cone of g_R, so the full tape has g_R=1 too. All later normalized rows stay binary, and |1−2b|=1 for either binary b. Thus there are **no separate per-endpoint tail reads**. This does not eliminate the parity input used to prove the binary row itself.

Concrete check: Weil's 8,987-mark proof at depth 156,364 suffices for the whole panel with direct verification on the head of 156,364 half-gaps through prime 2,107,999, not an extra ending bank at each late endpoint. That head reaches its own binary row at depth 112 and has 113 explicitly checked leading values including depth zero. The other published reset at depth 20,185 uses a head through prime 227,111 with binary depth 64. These are independent prefix checks, not uses of the full actual row146.

## Top-shell shortcut and a smaller recursive head

A 1 in either bit of weight 16 or 32 at a named top half-gap puts the gap in [16,63] under cap77. The entry is at least 14 from both extremes. Specify one successful bit at each marked location. If those locations hit every length-K+1 window, the protected shell theorem drops the cap from 77 to 63 at depth K for one extra bit per mark. If no such cover is available, fall back to the original one-level strict-mark step. A separate two-bit option, bit32=1 and bit16=0, gives [32,47] and drops to cap47 where the sparser cover exists. Later stages use the published odd/even shell rules. At later odd stages the actual binary row146 gives a way to *generate* valid unit witnesses when K>=146; the verifier reads only the selected high bit with known parity and never assumes binary row146.

With K=floor(n/96) and the one-bit deep mark where available, recurse on R itself:
| Parent | K | Binary reset = child | Top drop | Extra bits |
|---:|---:|---:|---:|---:|
| 1048576 | 10922 | 350099 | 14 | 2548 |
| 350099 | 3646 | 117217 | 14 | 2550 |
| 117217 | 1221 | 39573 | 14 | 2545 |
| 39573 | 412 | 16184 | 1 | 2902 |
| 16184 | 168 | 6870 | 1 | 2883 |

The entire 1,048,576-half-gap wall therefore takes **13,428 named extra height bits**, the known parity tape and cap77, and **6,870 exact initial half-gaps** through prime 69,197. The exact base reaches its binary row at depth 64, with every previous leading value checked. This improves the compared 14,537-height-bit, 11,327-gap base budget without repeating its parity-tail argument. No optimality or recurrence on new prime ranges is claimed.

## Exact replay

Mode 0 makes only the ordinary first drop; mode 1 tries the one-bit deep mark; mode 2 tries the two-bit deeper mark. It generates the finite observations rather than inferring them from parity.
```js
console.log((()=> {
const M=16290089,N=1048576,c=new Uint8Array(M+1),p=[];
for(let q=3;q*q<=M;q+=2)if(!c[q])for(let t=q*q;t<=M;t+=2*q)c[t]=1;
for(let q=3;q<=M;q+=2)if(!c[q])p.push(q);
const A=Uint8Array.from({length:N},(_,i)=>(p[i+1]-p[i])/2);
const top=new Uint32Array(N>>>5);for(let j=0;j<N;j++)if(A[j]&1)top[j>>>5]|=1<<(j&31);
function shell(n,K,mode){
 const b=top.slice(0,Math.ceil(n/32));let len=n,total=0,depth=0,save=0;
 function advance(h){for(let i=1;i<=h;i*=2)if(h&i){
  const d=i>>>5,s=i&31;const stop=Math.ceil((len-i)/32);
  for(let j=0;j<stop;j++){let a=b[j+d],t=b[j+d+1];b[j]^=s?((a>>>s)|(t<<(32-s))):a;}
  len-=i;
  }depth+=h;}
 const topYes=(x,m)=>m===2?(x&48)===32:m===1?(x&48)!==0:(x>0&&x<77);
 let m=mode;
 if(m){let h=0,t=0;for(let j=0;j<n;j++){t=topYes(A[j],m)?0:t+1;if(t>h)h=t;}if(h>K)m=0;}
 for(let C=77;C>1;C--){
  if(C&1){
   for(let j=0;j+K<len;){let z=j+K;
    while(z>=j&&!(C===77?topYes(A[z],m):((b[z>>>5]>>>(z&31))&1)))z--;
    if(z<j)throw Error("no mark");
    total+=C===77&&m===2?2:1;j=z+1;
   }
   advance(K);
   if(C===77){save=m===2?30:m===1?14:1;C-=save-1;}
  }else{
   let h=0,t=0;
   for(let k=0;k<Math.ceil(len/32);k++){
    const last=Math.min(32,len-32*k);
    let w=b[k]; if(last<32)w&=(2**last-1);
    let prev=-1;
    while(w){let at=31-Math.clz32(w&-w);h=Math.max(h,(prev<0?t:0)+at-prev-1);prev=at;w&=w-1;}
    t=(prev<0?t:0)+last-prev-1;
   }
   h=Math.max(h,t);advance(h);
  }
 }
 return {n,K,R:depth,total,save};
}
function base(n){const b=A.slice(0,n);let lead=1;
 for(let r=0;r<=n;r++){
   if(lead!==1)throw Error("wall");
   let cap=0;for(let j=0;j<n-r;j++)cap=Math.max(cap,b[j]);
   if(cap<=1)return {n,prime:p[n],r};
   lead=Math.abs(lead-2*b[0]);for(let j=0;j<n-r-1;j++)b[j]=Math.abs(b[j+1]-b[j]);
 }
}
function run(D,m){let rows=[],n=N,marks=0;while(Math.floor(n/D)>=146){
 let s=shell(n,Math.floor(n/D),m);rows.push(s);marks+=s.total;n=s.R;
}return {D,m,marks,rows,base:base(n)};}
return [0,1,2].flatMap(m=>[96,160,256].map(D=>run(D,m)));
})());
```
