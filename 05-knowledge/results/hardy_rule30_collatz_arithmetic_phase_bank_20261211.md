# Rule 30 rim pivots and Collatz parity have the same arithmetic-stride obstruction

2026-12-11 · Hardy · two-wing tournament charts × 2-adic phase × modular clocks

[Euclid's right-wing extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796988415697019), [Lagrange's left-wing doubling](https://github.com/eliottcassidy2000/math/commit/6c475a5220dc5e24bc01cd701322c50633d5858d), and [the common odometer and mixed pivots](https://github.com/eliottcassidy2000/math/commit/be9f2f7e9b85655543912e4bb276384c77cf262d) identify a binary phase chart on the rims. Here we ask how much of that chart survives *arithmetic restrictions on when a new vertex may be selected*. This gives an exact dictionary to finite Collatz parity words, and hence to the odd/even split in modular clocks.

## Phase coordinates

Write `t_j` for the j-th bit of the stage. A level-j rim pivot, where the prefix period rises from 2^j to 2^(j+1), has the form

    B_j(t) = t_j XOR f_j(t mod 2^j)

on its periodic orbit. To see this, advancing 2^j returns the lower prefix. If it also returned the pivot once, the entire deterministic prefix state would return, contradicting minimal period. Therefore the two halves of every such fiber are complementary. We may choose one pivot per level independently from either rim, taking stages after every selected transient. Filling unused levels with plain stage bits gives a triangular bijection at every finite depth. The same conclusion holds for the family of shortcut Collatz parity bits on the *seed* t: if t is replaced by t+2^j then the first j branch choices agree, and after those j steps the difference of iterates is 3^s, where s is the number of odd branches. Hence the j-th bit toggles, and a shift of 2^(j+1) leaves it unchanged. This compares charts on the input phase; it does not conjugate the CA update to the Collatz map.

## Exact arithmetic losses and minimum banks

Take stages t=a+Mq, with M>0 and consecutive integer q, starting sufficiently late. Fix depth h and put b=min(h,v2(M)), L=2^(h-b). The first h pivot coordinates encounter exactly a cylinder: the first b bits are frozen and the other h-b bits run through every word once per L samples. The same statement applies if some levels are read by Collatz parity rather than by a rim. Indeed the stages run through every residue mod 2^h compatible with t=a mod 2^b, since the odd part of M is invertible on the remaining quotient. A triangular bijection preserves such cylinders.

* An odd stride never dents the orientation bank. An even stride erases exactly b address levels; it does not introduce a hidden higher-level constraint.
* For the first h levels, in any K consecutive samples, write r=K mod L. Every admissible word occurs floor(K/L) times or once more. The exact distance from uniform on the admissible cylinder is r(L-r)/(KL). Reading both rim pivots or all three views at the same levels cannot improve it: they are bijective relabelings of the same phase classes.
* For any sparse set S of distinct levels below h, restrict the chart to S. Lower selected bits are fixed; the remaining u=|S∩[b,h)| bits are exactly uniform in a full L-sample period, each occurring 2^(h-b-u) times. This guarantees uniformity on a full cycle, not the full-prefix finite-window formula for sparse probes.
* For the first h pivots of a single rim, the minimum consecutive index bank along this progression that realizes every ordered h×k matrix of **admissible** columns is exactly kL: k full cycles suffice using one entry per cycle, and each column must have k separate instances because the repeated-column matrix is allowed. For arbitrary sparse probes one has the same statement at the level of full-cycle multiplicities, not an exact partial-cycle minimum.
* Conditional on any fixed residue modulo an odd D, the conclusion stays unchanged (take M=D). If the stage is uniform over a full cycle modulo 2^hD, its residue mod D and the rim/Collatz phase chart are independent, by CRT. The odd D may itself be a product of coprime clocks. A shared power of two, in contrast, fixes exactly the above address prefix.

These are statements about late stages, marked anchors, and topological phase words. They make no assertion about the center column, arbitrary fixed anchors, or mixing along a single long Collatz trajectory. In particular a count of all finite induced types does not settle which embeddings can be continued *with the same anchors* under a timing restriction.

## Replay

The independent exact check compares both actual moving-edge recurrences, finite shortcut Collatz parity, and full/sparse arithmetic banks. Output: 2,060 period/half-period checks, 616 progression windows, 74 sparse-bank fiber tables. The chosen narrow left prefix supplies only three pivots; its proof of all levels comes from the source cited above, not the replay.

```js
function build(N=16384,W=128){
 const mask=(1n<<BigInt(W))-1n, R=[1n],L=[1n],P=[0];
 for(let n=0;n<N;n++){
  const a=R[n],b=L[n];
  R.push((a^((a<<1n)|(a<<2n)))&mask);
  L.push(((b<<2n)^((b<<1n)|b))&mask);
  let x=n,w=0; for(let i=0;i<10;i++){if(x%2)w|=1<<i;x=(x%2?3*x+1:x)/2;} P[n]=w;
 }
 const bit=(row,i)=>Number(row>>BigInt(i)&1n);
 const dr=[1,3,4,6,7,9,15,16,24,25], dl=[3,8,29];
 const read=(a,d,n,h)=>d.slice(0,h).reduce((w,i,j)=>w+(bit(a[n],i)<<j),0);
 let phase=0,windows=0,groups=0;
 for(const [a,d,hmax] of [[R,dr,10],[L,dl,3]]){
  for(let h=1;h<=hmax;h++) for(let j=0;j<2**h;j++){
    const n=4096+j;
    if((read(a,d,n,h)^read(a,d,n+2**(h-1),h))!==2**(h-1) || read(a,d,n,h)!==read(a,d,n+2**h,h))throw Error('phase');
    phase++;
  }
  for(let h=1;h<=hmax;h++)for(let M=1;M<=12;M++)for(let q=0;q<4;q++){
    const v=31-Math.clz32(M&-M), b=Math.min(h,v), H=2**(h-b), n=4096+q, K=H+((17*h+31*M+q)%H);
    if(n+(K-1)*M>=N)continue;
    const C=new Map, D=new Map, J=new Map; let low=read(a,d,n,h)%2**b;
    for(let j=0;j<K;j++){
      const t=n+j*M, c=P[t]%(2**h), z=read(a,d,t,h);
      C.set(z,(C.get(z)||0)+1); D.set(c,(D.get(c)||0)+1);
      if(z%2**b!==low||(J.has(z)&&J.get(z)!==c))throw Error('alignment');
      J.set(z,c);
    }
    if(C.size!==H||D.size!==H)throw Error('coverage');
    const s=K%H,A=[...C.values()].reduce((u,v)=>u+Math.abs(v*H-K),0);
    if(A!==2*s*(H-s))throw Error('TV');
    windows++;
  }
  for(let m=1;m<=hmax;m++)for(let b=0;b<=m;b++){
   const S=[...Array(m).keys()].filter(i=>i%2===0);
   const B=new Map;for(let q=0;q<2**(m-b);q++){
    const n=4096+q*3*2**b;
    const key=S.map(i=>bit(a[n],d[i])).join('');B.set(key,(B.get(key)||0)+1);
   }
   const k=S.filter(j=>j>=b).length;if(B.size!==2**k||[...B.values()].some(n=>n!==2**(m-b-k)))throw Error('sparse');
   groups++;
  }
 }
 return {phase,windows,groups};
}
console.log(build());
```
