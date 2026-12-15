# The four-clock rank test survives discarding two terminal blocks

The [two-view Pascal-selector theorem](https://github.com/eliottcassidy2000/math/blob/921e074993d7806e27ef64d5d336aabd8eb06001/research/gilbreath-pascal-two-views-strip-all-ragged-defects.md) permits more than one missing block. I ran its radix-four, two-missing-degree case on the actual consecutive-prime half-gap tape. Use alternating selector positions 0 and 2: read a pure block every four blocks, or XOR that block with the block two away. Each anchored bank spans width **1024** in all 4096 start phases. The exact cutoffs are 4,242,402 for the pure bank and 4,236,452 for the mixed one.

Let P=1024, and at age e put h=floor((s−e)/P). In every shifted ribbon of width w≤P−e, the complete observations at block indices 0,…,h−2 already have rank w. A hypothetical annihilator produces a polynomial supported on the two Newton degrees h−1,h; their residues mod 4 cannot contain both 0 and 2. Applying the corresponding selector gives a zero read, contrary to full anchored rank in that alignment. At e=0,w=P, there must be at least P retained rows: **s≥P(P+1)=1,049,600**.

The count can sit literally outside a prescribed rear collar: remove any *two* block rows at the end of the observed Newton window, including the possible ragged one, and every local full-rank triangle in the Sierpiński tiling still has a certificate. No endpoint correction appears in the retained bank. Thus the former rank-tiling bound can use the even-apex count for *both* apex parities, on a strictly smaller set of physical cells. At P=1024 it is **3,873,910** actual odd cells. This remains a necessary condition and makes no claim about an upper bound on integer heights.

## Replay

The loop is the published width-P sliding timestamp replay with stride 4P and mixed offset 2P. The witness reports are (cutoff, phase, required rows).

```js
const receipt=(()=>{
function run(P,R){
  const N=(4*R+8)*P,X=Math.ceil((N+2)*(Math.log(N+2)+Math.log(Math.log(N+2))+2));
  const M=new Uint32Array((X>>>6)+1),b=new Uint8Array(N);
  for(let j=3;j*j<=X;j+=2)if(!(M[j>>6]&(1<<((j>>1)&31))))for(let k=j*j;k<=X;k+=2*j)M[k>>6]|=1<<((k>>1)&31);
  let last=3,k=0;for(let p=5;p<=X&&k<N;p+=2)if(!(M[p>>6]&(1<<((p>>1)&31)))){b[k++]=((p-last)>>1)&1;last=p;}
  if(k!==N)throw Error("short prime tape");
  const W=Math.ceil(R/32), report=[];
  for(let mixed=0;mixed<=1;mixed++){
    const A=new Int32Array(R*W),stamp=new Int32Array(R).fill(-1),u=new Int32Array(W);
    let win=[0];
    for(let j=0;j<5*P-1;j++){
      u.fill(0);
      for(let i=0;i<R;i++){const t=4*P*i+j;if(b[t]^(mixed?b[t+2*P]:0))u[i>>5]|=1<<(i&31);}
      let time=j,w=0;
      while(w<W){
        const bits=u[w];if(!bits){w++;continue;}
        const pivot=(w<<5)+31-Math.clz32(bits&-bits),line=pivot*W;
        if(stamp[pivot]<0){A.set(u,line);stamp[pivot]=time;break;}
        if(stamp[pivot]<time){
          for(let l=w;l<W;l++){const old=A[line+l];A[line+l]=u[l];u[l]^=old;}
          const old=stamp[pivot];stamp[pivot]=time;time=old;
        }else for(let l=w;l<W;l++)u[l]^=A[line+l];
      }
      if(j<P-1)continue;
      let rank=0,i=-1,phase=j-P+1;
      for(let k=0;k<R;k++)if(stamp[k]>=phase&&++rank===P){i=k;break;}
      if(i<0)throw [P,R,mixed,phase,rank];
      const d=4*P*i+j+mixed*2*P+1;
      if(d>win[0])win=[d,phase,i+1];
    }
    report.push(win);
  }
  return {P,R,N,last,report};
}
return run(1024,1088);

})();
if(receipt.last!==76274047 || JSON.stringify(receipt.report)!=="[[4242402,2018,1036],[4236452,2212,1034]]")throw receipt;
console.log(receipt);
```
