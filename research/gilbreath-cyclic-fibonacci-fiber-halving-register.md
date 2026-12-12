# The cyclic Fibonacci seam remembers an exact parity register

In a binary Gilbreath row, after dividing {0,2} by 2 the local map is XOR difference D=I+S over F₂. Impose the Zeckendorf/Fibonacci constraint that adjacent ones are forbidden, including the cyclic closing pair. This is a finite-state tape model, not a claim that prime rows have this form. It extends [Hadamard's open-tape Lucas fibers](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hadamard_fibonacci_gilbreath_lucas_fibers_20261212.md) and the [Zeckendorf–Ferrers legal-mask chart](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/tournament_cube_zeckendorf_ferrers_packing_20261209.md).

## Exact recursive fiber counts

Take a ring of length L=2^m, and let r<L be a power of two. At depth L−r one has

    D^(L−r) = 1 + S^r + S^(2r) + ··· + S^(L−r).

Indeed with Z=S^r the polynomial (1+Z)^(L/r−1) has every coefficient one. Therefore the output is the period-r word w recording the XOR of each residue class modulo r. The other L−r output bits are copies, not new observations.

For signed variables z_0,…,z_(r−1) in {−1,+1}, set T(z)=[[1,z],[1,0]]. The weighted cyclic tape census at sign character z is

    tr((T(z_0) T(z_1) ··· T(z_(r−1)))^(L/r)).

The trace closes the two-state legal-adjacency automaton around the ring, and the same sign block repeats L/r times. The fiber size at w is its inverse Walsh transform: multiply that trace by ∏z_j^w_j and sum over sign choices, divided by 2^r. Once one sign block is multiplied, all scale dependence is the two-term trace recurrence v_(j+2)=tr(M)v_(j+1)−det(M)v_j. This is a recursive interface that keeps the actual r marked parity labels rather than only a total or an unordered spectrum.

Write ℒ_n for the Lucas numbers ℒ_0=2, ℒ_1=1. At r=1 (depth L−1) the even and odd fibers are (ℒ_L−1)/2 and (ℒ_L+1)/2. The sign trace is 2cos(Lπ/3)=−1 for these L. **The zero fiber is not the largest:** one step from the full wrap, odd parity wins by exactly one. At r=2 (depth L−2) the fibers 00,01,10,11 are

    (ℒ_L+2ℒ_(L/2)−1)/4, (ℒ_L+1)/4,
    (ℒ_L+1)/4,             (ℒ_L−2ℒ_(L/2)−1)/4.

Here tr(T(1)T(−1))=1, det(T(1)T(−1))=−1, so a Lucas count on the *half*-ring gives the extra imbalance. At L=8 the lists are (23,24) and (15,12,12,8).

## The two-block boundary and its exact memory

If L=2r and r≥2, there is an even simpler fiber rule. Write the two input blocks as u and u XOR w. A zero position next to a one position in w must be zero in both inputs, or it conflicts in one of the blocks. Along each run of ones the assignment of which block has the one alternates, with two starting choices. If the run crosses the block seam, the block names swap there, but still only two starting choices exist. In a zero run of length b between one runs, there are F_b choices (the ends are forced zero, and the middle is an ordinary open Fibonacci block; for b=1 just one choice). Thus for a mixed cyclic w with a one-runs and zero-run lengths b_i,

    fiber(w) = 2^a ∏ F_(b_i).

For w=0 the fiber is ℒ_r by repeating a cyclic legal block. For w=all ones, the two blocks must be complementary; the alternating rule inside a block and the matching condition at the swapped seam contradict each other since r is even. Thus exactly 2^r−1 report words occur in the two-block case.

If L≥4r all 2^r reports occur: give the desired even-position ones to the first block and odd-position ones to the second, leaving the remaining blocks empty. (At r=1 the same claim follows from a single chosen one.) Consequently the exact one-pass final-output memory is **r bits**, with L,r assumed known and position supplied by the scan index: the r parity registers attain it, while the number of distinct report words exceeds 2^(r−1). This is a bound for the designated cyclic tape/readout, not for every simulation of Gilbreath or of a Turing machine.

The archived marked tournament tape in Hadamard's note uses two chord masks with equal Hamilton counts. It can store these inputs without its unmarked scalar distinguishing even these parity fibers. The binary transfer matrices here retain the order and the parity channels; a bare tournament count does not. No prime-gap magnitude bound follows from this model.

## Replay

The check compares actual iterated differences on all legal binary rings of lengths 4,8,16 to the signed transfer formula, then checks the run product at two blocks.

```js
function fiber(L,r){
 const H=1<<r,M=Array(r).fill(null),part=[];
 for(let b=0;b<H;b++){
  let a=1n,c=0n,d=0n,e=1n,det=1n;
  for(let j=0;j<r;j++){
   const z=b>>j&1?-1n:1n;
   [a,c,d,e]=[a+c,a*z,d+e,d*z];
   det*=-z;
  }
  const t=a+e,m=L/r;
  let p=2n,q=t;for(let j=1;j<m;j++)[p,q]=[q,t*q-det*p];
  part.push(q);
 }
 for(let step=1;step<H;step*=2)for(let i=0;i<H;i+=2*step)for(let j=i;j<i+step;j++){
  const x=part[j],y=part[j+step];part[j]=x+y;part[j+step]=x-y;
 }
 return part.map(x=>{if(x%BigInt(H))throw Error("Walsh");return (x/BigInt(H)).toString();});
}
function brute(L,r){
 const C=Array(1<<r).fill(0);
 for(let x=0;x<1<<L;x++){
  if((x&x<<1)||((x&1)&&(x>>(L-1)&1)))continue;
  let z=x,msk=(1<<L)-1;for(let t=0;t<L-r;t++)z^=((z<<1)&msk)|(z>>(L-1));
  const m=z&((1<<r)-1);
  for(let i=0;i<L;i+=r)if((z>>i&((1<<r)-1))!==m)throw Error("not periodic");
  C[m]++;
 }
 return C.map(String);
}
const stats=[];
for(const L of [4,8,16])for(let r=1;r<=L/2;r*=2){
 const a=fiber(L,r),b=brute(L,r);
 if(a.join()!==b.join())throw Error(JSON.stringify({L,r,a,b}));
 stats.push([L,r,a.length,a.filter(x=>x!=="0").length,a[0],a[1]]);
}
if(fiber(8,1).join()!=="23,24"||fiber(8,2).join()!=="15,12,12,8")throw Error("small rows");
console.log({stats,L32r2:fiber(32,2)});

function twoBlock(w,r){
 const F=[0,1];for(let i=2;i<=r;i++)F.push(F[i-1]+F[i-2]);
 if(w===0)return F[r]+2*F[r-1];
 if(w===(1<<r)-1)return 0;
 let z0=0;while(w>>z0&1)z0++;
 while(!(w>>((z0+r-1)%r)&1))z0=(z0+r-1)%r;
 let z=0,prod=1;
 for(let j=0;j<r;j++){
  if(!(w>>((z0+j)%r)&1))z++;
  else if(z){prod*=2*F[z];z=0;}
 }
 return prod;
}
for(const r of [2,4,8])for(const [w,f] of fiber(2*r,r).entries())
 if(+f!==twoBlock(w,r))throw Error(JSON.stringify({r,w,f}));

```
