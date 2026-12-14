# Shared-prime corridors: two rank locks are stricter than three separate bounds

**Scope.** Exact statements on actual consecutive-prime corridors with a short-gap cap; the only conditional statement is attainment of arbitrary admissible wheel patterns. This screens altered rank histories, not the original Gilbreath wall. The two coherent marks are the original common start and the complete metric cap from it to the last shifted label.

Start from the [single joint corridor](https://github.com/eliottcassidy2000/math/blob/7ae89a5cda2e707aaefddcff269c0f6909641e69/research/gilbreath_dual_rank_short_gap_corridor_exact_wheel_table_20261214.md) and [prime-ending circulation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md). The old [Ostrowski three-face chart](https://github.com/eliottcassidy2000/math/blob/f94b778eae56e8e0cbb8fa6a6e1ddb25bf179990/07-reflections/the-change-of-base-has-three-faces-arithmetic-tournament-ostrowski-klein-S269.md) keeps different constraints on the same arithmetic span rather than choosing separate representatives for each. That distinction is essential here.

## A two-lock gcd guard

Take an even modulus M, 0<h<k, and labels q_j=p_(a+j) for j=0,…,k+L−1. Suppose q_i=q_(i+h)=q_(i+k) modulo M for 0≤i<L, and every gap in the full interval is at most M. Put d=gcd(h,k). The entire **residue label word** is k-periodic, and its prefix of length h+L is also h-periodic. Hence it has both periods on a word of length at least h+k−d once

    L ≥ k−d.

By [Fine–Wilf](https://doi.org/10.1090/S0002-9939-1965-0174934-9) that prefix is d-periodic. Since h≥d, it includes a full k-period. The multiple d|k makes the extended k-periodic label word d-periodic everywhere. Now lift to gaps: two aligned gaps have equal residues, and the cap puts both in [1,M], so they are exactly equal. The gap word is d-periodic and the stride S=q_d−q_0 is a multiple of M. For the least prime ell not dividing S, if q_0>ell then

    k+L ≤ d(ell−1).

Indeed the labels at rank multiples of d are an exact arithmetic progression, and its first ell labels would occupy every residue mod ell. This bound uses the same phase on both tracks. Independently, comparing the two shifted tracks gives a (k−h)-lock of length L starting at q_h even below the threshold. For adjacent shifts that is L+1 consecutive primes spaced by M, so L≤ell−2 for ell the least prime not dividing M, without any restriction on k except k=h+1.

The order of operations buys one label: applying Fine–Wilf after taking differences would need L≥k−d+1. Periodic residue labels alone do not control the actual gap word; the cap is what makes their period an exact integer period.

## Exact shared wheel, M=8

Enumerate k-tuples of gaps from {2,4,6,8} with sum divisible by 8. The k-lock gives this entire period, even when L=1. Extend each until a prime wheel is covered; use the same offset tape to test the h-lock. An offset block with R labels can be obstructed only by primes ≤R. Since the stride is ≤80, its least nondividing prime is at most 7, and the first obstruction has at most 61 labels. Thus for labels >61 the resulting exclusions are unconditional. The enumeration tests all primes relevant at every prefix, not only 3,5,7. The actual census uses all consecutive primes above 61 through 10,000,000.

| Larger shift k | Wheel maxima of L, h=1,…,k−1 | Actual maxima through 10,000,000 |
|---:|:---|:---|
| 2 | 0 | 0 |
| 3 | 0 0 | 0 0 |
| 4 | 1 0 1 | 1 0 1 |
| 5 | 1 2 2 1 | 1 2 2 1 |
| 6 | 1 2 0 2 1 | 1 2 0 1 1 |
| 7 | 1 1 2 2 1 1 | 1 1 1 1 1 1 |
| 8 | 1 1 2 3 2 1 1 | 1 0 1 1 1 0 1 |
| 9 | 1 2 1 3 3 1 2 1 | 1 1 1 2 1 1 0 1 |
| 10 | 1 2 1 2 3 2 1 2 1 | 0 1 1 1 1 1 1 1 1 |

For k=4,h=2 a single shared match is impossible even though the separate bounds for 2,4,2 allow two. Each of the two 2-gap strides would be 8 or 16. A 16 means gaps (8,8), giving three prohibited mod-3 classes. Thus both strides must be 8, and the three locked labels again occupy all mod-3 classes. This obstruction needs the common middle *prime*, not simply two bounds on two disconnected intervals.

For (h,k)=(4,9), the actual primes 2659,2663,2671,2677,2683,2687,2689,2693,2699,2707,2711 witness L=2; wheel L=3 has offsets (0,4,10,18,24,28,34,40,42,48,52,58). The conditional attained value at each entry follows exactly as in the single-lock note: impose a separate auxiliary prime above the span to exclude each unwanted intermediate offset, then apply the affine prime-tuples conjecture. This does not supply an unconditional prime realizing the wheel maximum.

The original rank-zero history remains outside the exclusion. A direct proof still needs a moving integer wall bound, not more signed residue marks alone.

## Replay (JavaScript)

~~~js
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83];
function wheel(K){
 let best=Array.from({length:K+1},()=>Array(K+1).fill(0)),ex={};
 for(let k=2;k<=K;k++){
  let g=new Int16Array(k),o=new Int16Array(100),used=Array(P.length).fill(1n);
  function go(i,s){
   if(i<k){for(let x=2;x<=8;x+=2){g[i]=x;go(i+1,s+x)}return}
   if(s%8)return;
   used.fill(1n);
   let R=1;
   for(;R<100;R++){
    o[R]=o[R-1]+g[(R-1)%k];let die=false;
    for(let j=0;j<P.length&&P[j]<=R+1;j++){
     const p=P[j];
     if(p===R+1)for(let t=1;t<R;t++)used[j]|=1n<<BigInt(o[t]%p);
     used[j]|=1n<<BigInt(o[R]%p);
     if(used[j]===(1n<<BigInt(p))-1n){die=true;break}
    }
    if(die)break;
   }
   if(R===100)throw Error("infinite")
   for(let h=1;h<k;h++){
    let L=0;while(L<R-k&&(o[L+h]-o[L])%8===0)L++;
    if(L>best[k][h]){best[k][h]=L;ex[k+","+h]=Array.from(o.slice(0,k+L))}
   }
  }
  go(0,0);
 }return {best,ex};
}
function scan(N,K){
 const mark=new Uint8Array(N+1),p=[];
 for(let x=2;x<=N;x++)if(!mark[x]){p.push(x);for(let j=x*x;j<=N;j+=x)mark[j]=1}
 let best=Array.from({length:K+1},()=>Array(K+1).fill(0)),ex={};
 for(let k=2;k<=K;k++){
  let run=new Int16Array(k),bad=0;
  for(let j=1;j<p.length;j++){
   if(p[j]-p[j-1]>8)bad=j;
   let b=j-k;
   if(b<bad||p[b]<=61||(p[j]-p[b])%8){run.fill(0);continue}
   for(let h=1;h<k;h++){
    if((p[b+h]-p[b])%8){run[h]=0;continue;}
    run[h]=Math.min(run[h]+1,b-bad+1);
    if(run[h]>best[k][h]){best[k][h]=run[h];ex[k+","+h]=p.slice(b-run[h]+1,j+1);}
   }
  }
 }return {best,ex};
}
const W=[[0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0],[0,1,0,1,0,0,0,0,0,0,0],[0,1,2,2,1,0,0,0,0,0,0],[0,1,2,0,2,1,0,0,0,0,0],[0,1,1,2,2,1,1,0,0,0,0],[0,1,1,2,3,2,1,1,0,0,0],[0,1,2,1,3,3,1,2,1,0,0],[0,1,2,1,2,3,2,1,2,1,0]];
const A=[[0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0],[0,1,0,1,0,0,0,0,0,0,0],[0,1,2,2,1,0,0,0,0,0,0],[0,1,2,0,1,1,0,0,0,0,0],[0,1,1,1,1,1,1,0,0,0,0],[0,1,0,1,1,1,0,1,0,0,0],[0,1,1,1,2,1,1,0,1,0,0],[0,0,1,1,1,1,1,1,1,1,0]];
if(JSON.stringify(wheel(10).best)!==JSON.stringify(W))throw Error("wheel");
if(JSON.stringify(scan(10000000,10).best)!==JSON.stringify(A))throw Error("prime scan");
~~~
