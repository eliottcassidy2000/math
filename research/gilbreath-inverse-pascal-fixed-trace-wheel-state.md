# Screen a prescribed Gilbreath wall trace without an ancestor triangle

Use the [positive reset collar](https://github.com/eliottcassidy2000/math/blob/f882b4961bb88348ee43a283bec99426f0c5cff8/research/gilbreath-positive-collar-full-wall-code-and-five-wheel.md), initial gap 4 followed by gaps 6 or 12, with first such gap 6. Supply a prospective trace of height-3 bits z_0,…,z_(N−1), with z_0=0. This includes the known reset. At top-gap index i starting at zero, the required Pascal input b_i equals z_i unless z_(i−1)=1; in that case z_i must be zero and b_i is free. The inverse Pascal equation is e_i=⊕_(j≤i) [j+1 is a submask of i+1] b_j. The next gap is 6(1+e_i).

For a given trace, maintain three pieces of data: a pending XOR mask of the future e_i, the current wheel residue, and the sets of endpoint residues visited at each prime. Read the next pending bit, XOR it with the forced or chosen b_i to obtain the actual next gap. If b_i=1, flip each later pending position j satisfying (i+1)&(j+1)=i+1. Advance the wheel and set the new residue bits. Reject exactly if any visited set fills a prime's residue field. Identical states can be merged by adding their counts, since every future transition depends solely on these marks. A fixed starting residue is handled by direct endpoint tests instead of the visited masks; tracking visited sets finds feasibility for some starting residue by CRT. A witness is recovered by a predecessor pointer. The replay uses the current endpoint itself as a redundant representative, which can be reduced modulo the product. No entry of the ancestor triangle has to be rebuilt, though the number of possible states need not be polynomial in N.

At 13 gaps after the initial 4, of the [five extremal trace words](https://github.com/eliottcassidy2000/math/blob/812fee980682dc303ddcf37a5174c497b3775bbe/research/gilbreath-six-twelve-collar-wheel-5-7-11-cutoff.md), the last (100100000010, with the initial reset omitted) has no lift in the marked collar. Its unique extremal gap word begins with 12 rather than the required 6. The other four each have one lift. At 11 gaps the wheel at 5,7,11,13 gives 30 viable top words for 21 distinct traces, with up to four top lifts per trace. So forgetting the free choices before asking the wheel loses actual multiplicity. These are exact finite residue criteria, not a claim that wheel-surviving words occur in consecutive primes, nor a prime-wall proof.

```js
function project(trace, primes){
 const N=trace.length, bit=(x,p)=>1<<(x%p), full=primes.map(p=>(1<<p)-1);
 let S=new Map([[0n,new Map([['4|'+primes.map(p=>1|bit(4,p)).join(),1]])]]);
 for(let i=0;i<N;i++){
  const Q=new Map();
  for(const [u,ds] of S)for(const b of (i&&trace[i-1]? [0,1]:[trace[i]])){
   const e=b^Number(u&1n);if(i===0&&e)continue;
   let v=u>>1n;
   if(b)for(let j=i+1;j<N;j++)if(((i+1)&(j+1))===i+1)v^=1n<<BigInt(j-i-1);
   const next=Q.get(v)??new Map();Q.set(v,next);
   for(const [key,m] of ds){
    const [x,mask]=key.split('|'),y=Number(x)+6*(1+e);
    const a=mask.split(',').map((z,j)=>Number(z)|bit(y,primes[j]));
    if(a.some((z,j)=>z===full[j]))continue;
    const k=y+'|'+a.join();next.set(k,(next.get(k)||0)+m);
   }
  } S=Q;
 }
 return [...S.values()].reduce((n,t)=>n+[...t.values()].reduce((a,b)=>a+b,0),0);
}
const T=["010101001001","010100010001","101000100010","100010001010","100100000010"];
const f=T.map(t=>project([0,...Array.from(t,Number)],[5,7,11,13]));
if(f.join()!=="1,1,1,1,0")throw Error(f);
let H=[];
for(let i=1;i<=14;i++){let words=0,views=0,max=0;
 for(let x=0;x<2**i;x+=2){if(x&(x>>1))continue;
  const t=Array.from({length:i},(_,j)=>x>>j&1),n=project(t,[5,7,11,13]);
  if(n){words+=n;views++;max=Math.max(max,n);}
 }H.push([views,words,max]);
}
if(JSON.stringify(H)!=="[[1,1,1],[2,2,1],[3,4,2],[4,7,2],[6,9,2],[8,10,2],[11,15,3],[15,20,3],[16,22,3],[19,28,4],[21,30,4],[14,18,2],[4,4,1],[0,0,0]]")throw Error(JSON.stringify(H));
```
