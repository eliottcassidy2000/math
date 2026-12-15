# Seven arbitrary shared-row erasures in the actual four-phase prime bank

The [fifteen XOR-view certificate](https://github.com/eliottcassidy2000/math/blob/5e5461e07cc1a2acf2eb0e3e83d552e138c58399/research/heraclitus_gilbreath_all_fifteen_four_phase_prime_views_20261215.md) gets three arbitrary shared-row erasures from a 1037-row common box. Here direct interleaving gives **seven arbitrary shared-row erasures** at width 1024 in all 4096 alignments, with independent rank receipts through half-gap **8,517,738**. This uses a longer prefix (2096 shared rows available), not an improvement at the old cutoff.

For prime half-gap parity b and start s=0,...,4095, take the physical row indexed by (i,a), with a=0,1,2,3, to have column j equal to b[4096i+s+1024a+j]. A shared row i is the packet of all four a entries. Divide these packets into eight classes, by i mod 8, and stack the raw rows in each class in lexicographic order (i,a). Each of the eight stacked operators separately has column rank 1024 in every alignment. With seven shared-row erasures at least one class is intact. More generally every nonzero x has nonzero response in at least eight shared packets, since each class contains a nonzero response. Thus these binary packet codewords have distance at least eight; e wrong packets and u known erased packets can be corrected whenever 2e+u≤7. Solve each available class independently and take the unique solution supported by the reliable majority (inconsistent classes can be skipped); or use the packet-distance bound directly.

The exact per-class rank receipt, as (last needed half-gap, start alignment, least scattered physical row prefix there), is:

```text
0  8492407  2423  1039
1  8464760  3448  1035
2  8467685  3301  1034
3  8503410  2162  1038
4  8475994  3418  1034
5  8477573  1925  1033
6  8485811  4019  1035
7  8517738   106  1038
```

These are physical prime-parity matrices, not a proof that the mixed Newton collar erases the same packets or that a first failure occurs. This certificate uses four measured raw phases and row interleaving; it does not enlarge the finite-dimensional projective view space or claim that seven is the exact packet distance.

## Replay

The [lowest-pivot newest-column elimination](https://github.com/eliottcassidy2000/math/blob/8bc3b37fc651fb44be3318af34a5bb4684c878a3/research/gilbreath-all-four-pascal-selectors-three-trailing-blocks-and-loss-budget.md) is reused on each interleaved class. Its current pivot stamps keep all suffix spans; the Pth eligible pivot in row order gives the least number of rows for each alignment. The sieve's extra tail is not used to move the claimed cutoff.

```js
function run(P,R,J){
  const N=(4*R+8)*P,X=Math.ceil((N+2)*(Math.log(N+2)+Math.log(Math.log(N+2))+2));
  const M=new Uint32Array((X>>>6)+1),b=new Uint8Array(N);
  for(let j=3;j*j<=X;j+=2)if(!(M[j>>6]&(1<<((j>>1)&31))))for(let k=j*j;k<=X;k+=2*j)M[k>>6]|=1<<((k>>1)&31);
  let last=3,k=0;for(let p=5;p<=X&&k<N;p+=2)if(!(M[p>>6]&(1<<((p>>1)&31)))){b[k++]=((p-last)>>1)&1;last=p;}
  if(k!==N)throw Error("short prime tape");
  const report=[];
  for(let c=0;c<J;c++){
    const r=4*(1+Math.floor((R-1-c)/J)),W=Math.ceil(r/32);
    const A=new Int32Array(r*W),stamp=new Int32Array(r).fill(-1),u=new Int32Array(W);
    let win=[0];
    for(let j=0;j<5*P-1;j++){
      u.fill(0);
      for(let i=0;i<r;i++){const t=P*(4*(c+J*(i>>2))+(i&3))+j;if(b[t])u[i>>5]|=1<<(i&31);}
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
      for(let k=0;k<r;k++)if(stamp[k]>=phase&&++rank===P){i=k;break;}
      if(i<0)throw [P,R,c,phase,rank];
      const d=P*(4*(c+J*(i>>2))+(i&3))+j+1;
      if(d>win[0])win=[d,phase,i+1];
    }
    report.push(win);
  }
  return {P,R,N,last,report};
}

const z=run(1024,2096,8);
if(z.last!==152810351 || JSON.stringify(z.report)!=="[[8492407,2423,1039],[8464760,3448,1035],[8467685,3301,1034],[8503410,2162,1038],[8475994,3418,1034],[8477573,1925,1033],[8485811,4019,1035],[8517738,106,1038]]")throw z;
console.log(z);
```
