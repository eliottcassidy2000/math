# All four Pascal selectors on actual primes, and a robust selector law

Extend the [four-clock certificate with selectors 0 and 2](https://github.com/eliottcassidy2000/math/blob/7b91db1d873c19e6c5bbdbe8ad2d8fda3ddb64ff/research/gilbreath-four-clock-two-trailing-blocks-exact-certificate.md) and the [Pascal selector principle](https://github.com/eliottcassidy2000/math/blob/921e074993d7806e27ef64d5d336aabd8eb06001/research/gilbreath-pascal-two-views-strip-all-ragged-defects.md). At width P=1024 and radix four, **all four selectors** span every one of the 4096 start alignments, with cutoff at most **4,246,562** actual odd-prime half-gaps. The exact individual cutoffs are:

| c | formula on four offsets a=0,1,2,3 | cutoff | limiting phase | rows there |
|---|---|---:|---:|---:|
| 0 | 0 only | 4242402 | 2018 | 1036 |
| 1 | 0 XOR 1 | 4235080 | 1864 | 1034 |
| 2 | 0 XOR 2 | 4236452 | 2212 | 1034 |
| 3 | 0 XOR 1 XOR 2 XOR 3 | 4246562 | 3106 | 1036 |

These are actual-prime rank receipts, not a check of the whole integer wall. The latest-pivot time stamp and lowest nonzero row retain every suffix span, so the Pth eligible pivot in row order gives the least prefix row count for each alignment.

Under the marked Newton collar hypothesis of the selector principle, a hypothetical late failure may discard the last **three** block rows of every ribbon and still retain full column rank: the only possibly nonzero Newton coefficients of an annihilator occupy three consecutive residues modulo four, so the spared selector would give a zero read in a certified view. At e=0, w=P the number retained is h−2, hence h≥P+2 and the earlier black depth s≥P(P+2)=**1,050,624**. The same 3,873,910-cell width-1024 floor from the preceding two-block result is paid outside an additional rear block. This is a necessary condition on late failures, not an exclusion.

## Sharp loss budget for this selector alphabet

Let the radix be L, let the trailing missing support be an interval of m residues modulo L (1≤m<L), and let λ−1 whole selector certificates be unavailable. Then the least number of distinct selectors guaranteeing a surviving killer is **ceil(λ L/(L−m))** if λ≤L−m, and impossible otherwise. Each cyclic interval of n=L−m safe slots must contain λ chosen positions. Averaging the L rotations gives the lower bound. For b=ceil(λ L/n), place selectors at positions i where floor((i+1)b/L)−floor(ib/L)=1. The indicator is periodic and every n consecutive positions contains at least floor(nb/L)≥λ. This is distinct from the [arbitrary projective view budget](https://github.com/eliottcassidy2000/math/blob/5fb7806d6c27fd6a2e042706cb1c4030732df948/research/gilbreath-projective-view-robust-erasure-exact-flat-budgets.md): the physical Pascal selectors kill consecutive missing degrees, not arbitrary kernels.

For the actual radix-four certificate this means **two** terminal blocks can be discarded even if one of the four selector reports is lost. With all four reports, **three** blocks can be discarded.

## Replay

```js
function run(P,R){
  const N=(4*R+8)*P,X=Math.ceil((N+2)*(Math.log(N+2)+Math.log(Math.log(N+2))+2));
  const M=new Uint32Array((X>>>6)+1),b=new Uint8Array(N);
  for(let j=3;j*j<=X;j+=2)if(!(M[j>>6]&(1<<((j>>1)&31))))for(let k=j*j;k<=X;k+=2*j)M[k>>6]|=1<<((k>>1)&31);
  let last=3,k=0;for(let p=5;p<=X&&k<N;p+=2)if(!(M[p>>6]&(1<<((p>>1)&31)))){b[k++]=((p-last)>>1)&1;last=p;}
  if(k!==N)throw Error("short prime tape");
  const W=Math.ceil(R/32), report=[];
  for(let c=0;c<4;c++){
    const A=new Int32Array(R*W),stamp=new Int32Array(R).fill(-1),u=new Int32Array(W);
    let win=[0];
    for(let j=0;j<5*P-1;j++){
      u.fill(0);
      for(let i=0;i<R;i++){const t=4*P*i+j;let v=0;for(let a=c;;a=(a-1)&c){v^=b[t+a*P];if(!a)break;}if(v)u[i>>5]|=1<<(i&31);}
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
      if(i<0)throw [P,R,c,phase,rank];
      const d=4*P*i+j+c*P+1;
      if(d>win[0])win=[d,phase,i+1];
    }
    report.push(win);
  }
  return {P,R,N,last,report};
}

const r=run(1024,1088);
if(r.last!==76274047 || JSON.stringify(r.report)!=="[[4242402,2018,1036],[4235080,1864,1034],[4236452,2212,1034],[4246562,3106,1036]]")throw r;
console.log(r);
```
