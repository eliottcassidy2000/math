# All fifteen four-phase XOR views on actual primes

This extends the [four Pascal-selector replay](https://github.com/eliottcassidy2000/math/blob/8bc3b37fc651fb44be3318af34a5bb4684c878a3/research/gilbreath-all-four-pascal-selectors-three-trailing-blocks-and-loss-budget.md) to the entire coefficient space. It executes the actual-prime version of the [four-phase arbitrary line-kernel bank](https://github.com/eliottcassidy2000/abstract-structures/blob/bb5dc60523cdaa7e5ec069d9ac44a67e0339c844/abstract-concepts/gilbreath-line-kernel-exact-all-loss-budget.md), not the model that discards only contiguous rear Newton degrees.

Let b[j] be the parity of consecutive odd-prime half-gaps, with b[0]=(5−3)/2 modulo 2. For each start s=0,…,4095, width P=1024, raw phase a=0,…,3, take entry b[4Pi+s+j+aP] in row i and column j=0,…,P−1. An integer mask m from 1 to 15 chooses the XOR of its raw phases, bit a corresponding to a. **All fifteen views have rank 1024 at every start**, each with at most 1037 rows. The last individual-view bit required is half-gap **4,250,595**, counted starting at one; one common 1037-row box including all raw phases for all starts uses at most **4,251,647** half-gaps. These two numbers differ because individual views need not use all rows at all phases.

Each row is mask / maximum last half-gap / maximizing start / rows at that start:

```text
1 4242402 2018 1036
2 4242402 994 1036
3 4235080 1864 1034
4 4242402 4066 1035
5 4236452 2212 1034
6 4235080 840 1034
7 4231853 1709 1033
8 4242402 3042 1035
9 4247943 391 1037
10 4236452 1188 1034
11 4250595 3043 1037
12 4235080 3912 1033
13 4247084 3628 1036
14 4231853 685 1033
15 4246562 3106 1036
```

**What this certifies.** Delete any two common row indices (not necessarily adjacent, terminal, or fixed across starts) from the four phase matrices of the common box. The four retained raw-phase matrices, stacked, still have full column rank. This conclusion still follows if any two of the fifteen completed-view rank receipts are unavailable. Indeed, a nonzero common null vector would make all mixed views vanish on retained rows. Its responses on the two deleted rows give a linear map from the four-dimensional combination space to a two-dimensional space. The kernel contains at least three nonzero combinations, so at least one available rank receipt would be false. The same argument allows three common deleted rows if all receipts are kept. This certifies the stacked operator, not each truncated view separately. For example, if one receipt may be lost and there are two missing rows, the fourteen earliest individual-view receipts suffice: a line can lose one point to the untested direction and one to the missing receipt. For one missing row and two lost receipts, either mask subspace 1…7 or {2,4,6,8,10,12,14} needs its individual-view prefixes only through 4,242,402. These are ranks of half-gap parities; there is no new upper bound on actual odd-cell mass and no conclusion that such deletions match the missing degrees of an integer Gilbreath collar.

**Replay.** Earlier eligible pivots correspond to row prefixes; the newest available pivot stamp retains the span of any suffix in the streamed column order. The Pth eligible pivot gives the exact shortest full-rank row prefix for the current alignment. Compare the four Pascal masks 1,3,5,15 against the previous four-read replay. Full sieve here generates 4,464,640 half-gaps and ends at prime 76,274,047 (the extra prime tape is not used to move the claimed cutoff).

```js
function run(P,R){
  const N=(4*R+8)*P,X=Math.ceil((N+2)*(Math.log(N+2)+Math.log(Math.log(N+2))+2));
  const M=new Uint32Array((X>>>6)+1),b=new Uint8Array(N);
  for(let j=3;j*j<=X;j+=2)if(!(M[j>>6]&(1<<((j>>1)&31))))for(let k=j*j;k<=X;k+=2*j)M[k>>6]|=1<<((k>>1)&31);
  let last=3,k=0;for(let p=5;p<=X&&k<N;p+=2)if(!(M[p>>6]&(1<<((p>>1)&31)))){b[k++]=((p-last)>>1)&1;last=p;}
  if(k!==N)throw Error("short prime tape");
  const W=Math.ceil(R/32), report=[];
  for(let c=1;c<16;c++){
    const A=new Int32Array(R*W),stamp=new Int32Array(R).fill(-1),u=new Int32Array(W);
    let win=[0];
    for(let j=0;j<5*P-1;j++){
      u.fill(0);
      for(let i=0;i<R;i++){const t=4*P*i+j;let v=0;for(let a=0;a<4;a++){if(c&(1<<a))v^=b[t+a*P];}if(v)u[i>>5]|=1<<(i&31);}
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
      const d=4*P*i+j+(31-Math.clz32(c))*P+1;
      if(d>win[0])win=[d,phase,i+1];
    }
    report.push(win);
  }
  return {P,R,N,last,report};
}

const r=run(1024,1088);
if(r.last!==76274047 || JSON.stringify(r.report)!=="[[4242402,2018,1036],[4242402,994,1036],[4235080,1864,1034],[4242402,4066,1035],[4236452,2212,1034],[4235080,840,1034],[4231853,1709,1033],[4242402,3042,1035],[4247943,391,1037],[4236452,1188,1034],[4250595,3043,1037],[4235080,3912,1033],[4247084,3628,1036],[4231853,685,1033],[4246562,3106,1036]]") throw r;
console.log(r);
```

## Earliest uniform menu when one receipt can be lost

If repetitions are separately auditable receipt slots, the earliest all-start cutoff in this view alphabet is **4,242,402** for two shared missing rows and one lost report. Before it no one of masks 1, 8, 9 is available at every start, and these form a projective line; so no bank of globally available directions can even hit all lines once. At the cutoff, double either the plane of masks 1…7 or the plane of even masks 2…14. In the [classification of minimum binary line banks](https://github.com/eliottcassidy2000/abstract-structures/blob/1d5a885184ae160599746fe2e13a4fe75aa26688/abstract-concepts/gilbreath-binary-line-optima-affine-coset-classification.md), an exhaustive check of affine omission sets leaves exactly these two minimum menus and one more: omit {9,11,13,15}, double {2,4,6}, and use the rest once. Thus the third menu uses eleven distinct directions rather than seven, at the same cutoff and total fourteen receipts. If repeats are not separately auditable, the exact earliest cutoff for a fourteen-distinct-direction menu is **4,247,943**, the second largest entry in the table. Here uniform means the same menu must be certified at all starts; phase-dependent choices are a separate optimization.
