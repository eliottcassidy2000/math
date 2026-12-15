# Full rank at width 4096 without an endpoint correction

I ran the [two-view alternating-block selector](https://github.com/eliottcassidy2000/math/blob/921e074993d7806e27ef64d5d336aabd8eb06001/research/gilbreath-pascal-two-views-strip-all-ragged-defects.md) at width 4096. The pure bank passes all 8192 phases by raw depth 33,670,712 and the paired XOR bank by 33,675,955. Thus any hypothetical first failure at or above the second cutoff has full rank in every triangle of the [forward recursive tiling](https://github.com/eliottcassidy2000/math/blob/2319a4d548c228036e34ef03274aa105b9142d23/research/gilbreath-sierpinski-ranked-exterior-collar.md), even ignoring the last physical block in that triangle. In particular:

- The last preceding black depth is at least **16,777,216 = 4096²**.
- The actual odd-cell mass is at least **64,225,306**, for *either* apex parity: the witnessed complete physical blocks exclude the only potentially toggled endpoint at each age.

For triangle width w use B(w)=w² for w<16 and max(w²,2w²−13w/2+3) otherwise. The count is B(4096)+Σ 3^j B(4096/2^(j+1)). This strengthens the floor after a larger anchor cutoff. In the earlier depth range the existing rank-(w−1) bound still applies. Neither bound is a proof of the wall.

```js
const receipt=(()=>{
function run(P,R){
  const N=(2*R+4)*P,X=Math.ceil((N+2)*(Math.log(N+2)+Math.log(Math.log(N+2))+2));
  const M=new Uint32Array((X>>>6)+1),b=new Uint8Array(N);
  for(let j=3;j*j<=X;j+=2)if(!(M[j>>6]&(1<<((j>>1)&31))))for(let k=j*j;k<=X;k+=2*j)M[k>>6]|=1<<((k>>1)&31);
  let last=3,k=0;for(let p=5;p<=X&&k<N;p+=2)if(!(M[p>>6]&(1<<((p>>1)&31)))){b[k++]=((p-last)>>1)&1;last=p;}
  if(k!==N)throw Error("short prime tape");
  const W=Math.ceil(R/32), report=[];
  for(let mixed=0;mixed<=1;mixed++){
    const A=new Int32Array(R*W),stamp=new Int32Array(R).fill(-1),u=new Int32Array(W);
    let win=[0];
    for(let j=0;j<3*P-1;j++){
      u.fill(0);
      for(let i=0;i<R;i++){const t=2*P*i+j;if(b[t]^(mixed?b[t+P]:0))u[i>>5]|=1<<(i&31);}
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
      const d=2*P*i+j+mixed*P+1;
      if(d>win[0])win=[d,phase,i+1];
    }
    report.push(win);
  }
  return {P,R,N,last,report};
}
return run(4096,4160);

})();
if(receipt.last!==656122879 || JSON.stringify(receipt.report)!=="[[33670712,5688,4110],[33675955,6835,4110]]")throw receipt;
const P=4096,B=w=>w<16?w*w:Math.max(w*w,2*w*w-13*w/2+3);
let mass=B(P);for(let w=P/2,m=1;w>=1;w/=2,m*=3)mass+=m*B(w);
if(mass!==64225306)throw mass;
console.log(receipt,mass);
```
