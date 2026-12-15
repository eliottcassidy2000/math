# Eight anchored Newton selectors and 4,094 straight-rail toll units

The [straight-rail Newton bound](https://github.com/eliottcassidy2000/math/blob/c5042e961c0190ef02d395ccbaeb78ce090c32d8/research/gilbreath-straight-rail-prime-anchor-newton-block-tolls.md) splits age blocks by parity. I ran all eight Pascal selectors at width P=512, stride 8P. Every selector reaches full rank in all 4096 phases below raw depth **2,155,246**.

For a straight section starting at age e<P and staying in the corrected terminal triangle, keep w=P−e. The shape and coordinate assertions are those of the cited straight-rail result. In its Newton expansion, selector c kills every age block except m≡c mod 8, and surviving terms have high part binom(t,floor(m/8)). Each block contributes at most one direction. After the e-fold difference, the anchor rank in each stratum is w by surjectivity on a width-P block. Thus at least **8w** different age blocks must contain a nonzero coefficient. An unread suffix consumes at most floor((s−e)/P)−floor(R/P)+1 blocks on a straight section of R rungs, and the endpoint correction removes at most one witness. In particular a straight route through the full terminal triangle from the raw row costs at least **4094 actual integer height units**, at a cutoff about one-sixteenth of the 4096-width two-view receipt. The argument does not apply to a route with arbitrary turns.

The same certificate also shows that all shifted physical ribbons at width 512 retain full rank if **seven** blocks are discarded, counting the last possibly ragged one. A trailing interval of seven missing Newton degrees cannot hit all eight selector residues. Translation of the interpolation origin permits the same total of seven across the two ends. At e=0 this forces s≥512(512+6)=265216, although the full eight-lane toll test on the *straight* route is stronger for that route's loss.

## Exact prime replay

```js
const receipt=(()=>{
function run(P,R){
  const N=(8*R+16)*P,X=Math.ceil((N+2)*(Math.log(N+2)+Math.log(Math.log(N+2))+2));
  const M=new Uint32Array((X>>>6)+1),b=new Uint8Array(N);
  for(let j=3;j*j<=X;j+=2)if(!(M[j>>6]&(1<<((j>>1)&31))))for(let k=j*j;k<=X;k+=2*j)M[k>>6]|=1<<((k>>1)&31);
  let last=3,k=0;for(let p=5;p<=X&&k<N;p+=2)if(!(M[p>>6]&(1<<((p>>1)&31)))){b[k++]=((p-last)>>1)&1;last=p;}
  if(k!==N)throw Error("short prime tape");
  const W=Math.ceil(R/32), report=[];
  for(let mixed=0;mixed<=7;mixed++){
    const A=new Int32Array(R*W),stamp=new Int32Array(R).fill(-1),u=new Int32Array(W);
    let win=[0];
    for(let j=0;j<9*P-1;j++){
      u.fill(0);
      for(let i=0;i<R;i++){const t=8*P*i+j;let y=0;for(let a=mixed;;a=(a-1)&mixed){y^=b[t+a*P];if(!a)break;}if(y)u[i>>5]|=1<<(i&31);}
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
      const d=8*P*i+j+mixed*P+1;
      if(d>win[0])win=[d,phase,i+1];
    }
    report.push(win);
  }
  return {P,R,N,last,report};
}
return run(512,576);

})();
if(receipt.last!==38844679||JSON.stringify(receipt.report)!=="[[2154069,3157,526],[2155246,3822,526],[2151289,3449,525],[2140495,335,523],[2150927,2063,525],[2140211,3123,522],[2148253,2461,524],[2154032,3632,525]]")throw receipt;
console.log(receipt);
```
