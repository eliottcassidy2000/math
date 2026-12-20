# No reread surcharge: ten distinct pools for two silent lies in separated windows

In the original lower-triangular [12-toggle rise clock](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e28b739fdbb504a5e925/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md), mark toggle positions 2, 3, 4, 12. All bad alternatives have weight at most three. **Exactly ten distinct adaptive XOR attempts** certify the reference against up to two silent lies, using only pools wholly contained in raw positions 1–4 or in positions 9–12. No crossing pool and no repeated pool are used. This is centered certification on a finite diagnostic, not an unbounded Gilbreath claim.

The lower bound is [Littlewood's ten even when rereads are allowed](https://github.com/eliottcassidy2000/math/blob/7a740877a8df5d8f3a2a9b5b26f373176f767eeb/research/littlewood-gilbreath-delayed-pooled-feedback-locality.md#two-separated-windows-with-rereads). In particular on an all-agreement path of a nine-attempt strategy the first seven pools would have to separate every bad signature by distance three. Otherwise a surviving bad tape can imitate that prefix with at most two lies, then answer the last two questions honestly while the true reference imitates it with at most two lies. Littlewood's fixed distance-three minimum is eight. A distinct fixed opening bank at distance three also exists, with masks `[2,5,8,128,176,208,14,15]` in the compressed coordinates (though a distance-three bank alone does not justify distinct physical repairs).

**Two useful impossibilities even at unlimited distinct attempts.** With pools of size at most two, deleting only toggle 12 is a genuine rival that differs from the reference only at raw position 12. Exactly four legal pools can see that discrepancy (one singleton and the three pairs containing position 12 in its window). Therefore an adversary can split their bits between the two hypotheses, spending at most two lies in either. The same argument rules out every distinct **contiguous-interval** bank contained in the two windows, even with length four: precisely four intervals in the right window end at position 12. The ten-query win needs pooling beyond contiguous intervals. Individual query locality is therefore a different constraint from maximum number of attempted pools.

## Exact decision procedure

Apply the lower-triangular Pascal map to the difference between a candidate and the reference, then restrict the raw displacement to the two windows, never applying that map to a query in place of its transpose. The 299 candidate tapes project to exactly 93 nonzero signatures. Raw XOR projections identify their entire truthful report behavior. The candidate sets A,C,D represent required lie counts 0,1,2; r is the reference's remaining lie allowance. A decision is forced if r is negative or all alternative sets vanish. Otherwise each unused pool is tried; both answer branches must clear. An announced erasure, when enabled in the code, consumes the pool but does not update lie counts.

Two exact prunes shorten the replay. First, if a rival and the reference have enough combined fault allowance to cover every potential distinguishing query (or every remaining attempt), they can return a common transcript. Second, after the reference has spent both lies and no erasures remain, future reports can only be zero unless we reject immediately. A winning continuation on that zero path must include a pool that hits any selected live alternative. Move one such pool to the front: the zero path has the same tested set, and a nonzero answer rejects immediately as before. Thus it is safe to branch first over the smallest available support of a surviving alternative. No such reordering is used while a future reference lie or erasure is possible.

## Archive transfer

- [Across-fold Rule 30 time origin](https://github.com/eliottcassidy2000/math/blob/68160c71d6f2783fd26cb65790fb5a6292f3245c/research/rule30_ordinary_front_period128_time_origin_quotient_20261213.md): keep relative markings when taking a quotient. Here the 93 joint signatures carry both windows; independent window marginals would not preserve the live rival set.
- [Size-five tournament six-bit seam](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/cauchy_64_tilings_27_paley_four_vertex_catalan_dictionary_20261212.md): mark the physical edits before projecting. The raw used-pool register is kept even when different pools happen to agree on some surviving signatures.
- [Exact one-edge branch capacity](https://github.com/eliottcassidy2000/math/blob/eb3b315175ef400aebec21f0b19b17ae55582e69/research/gilbreath_one_edge_exact_branch_capacity_actual_prime_octet_20261214.md): an explicit one-edge rival sharpens an information bound. Here the terminal deletion reveals an absolute pair/interval blockage instead of just an extra query at a prescribed depth; it does not introduce a new integer prime-gap witness.

## Replay

**Further sharp consequences.** A ten-attempt strategy must pool all four sites in a window on some branch: the replay rules out all ten-attempt trees when each pool has at most three sites. Eleven attempts do suffice with that cap, so the exact triple-only cost is eleven. The proof finds a policy, then checks its predictions independently over all 300 full tapes and all pairs of scheduled flip positions among ten attempts plus two dummy positions (19,800 replays). For two lies and four or more erased attempts, even arbitrary distinct within-window pooling is impossible: the terminal rival differs on exactly eight within-window pools, and four silent corruptions split between the two hypotheses plus four erasures can mask them all. This does not decide the intermediate positive erasure attempt counts.

```js
function solve(cap, e0=0, localMax=4) {
 const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
 const Z=new Set();
 for(let x=0;x<4096;x++)if(pop(x)<=3){
  let y=0;
  for(let i=0;i<12;i++)for(let j=i;;j=(j-1)&i){
    y^=((x^2062)>>j&1)<<i;if(j===0)break;
  }
  Z.add((y&15)|((y>>>4)&240));
 }
 if(Z.size!==93||Z.has(0))throw Error("wrong Pascal orientation");
 const z=[...Z], J=z.map((_,i)=>1n<<BigInt(i)), ALL=(1n<<93n)-1n;
 const Q=[];
 for(let a=1;a<=15;a++)for(const q of [a,a<<4])if(pop(q)<=localMax) Q.push(q);
 const H=Q.map(q=>z.reduce((a,x,i)=>a|(pop(q&x)%2?J[i]:0n),0n));
 const S=z.map(x=>Q.reduce((a,q,i)=>a|(pop(q&x)%2?1<<i:0),0));
 const memo=new Set(),win=new Map();let nodes=0;
 function go(A,C,D,r,seen,b,e){
  if(r<0 || !(A|C|D))return true;
  if(b<=r+e+(A?2:C?1:0))return false;
  const k=[A,C,D,r,seen,e].join();if(memo.has(k))return false;
  nodes++;
  const zbits=A|C|D;
  let opts=(1<<Q.length)-1 ^ seen, forced=0;
  for(let i=0;i<93;i++){
   const u=J[i];if(!(zbits&u))continue;
   const avail=S[i]&opts, w=pop(avail), d=r+e+(A&u?2:C&u?1:0);
   if(w<=d)return false;
  }
  if(!r&&!e){
   let best=31;
   for(let i=0;i<93;i++)if(zbits&J[i]){
    const avail=S[i]&opts,c=pop(avail);if(c<best){best=c;forced=avail;}
   }
  }
  let o=forced||opts;
  for(;o;o&=o-1){
   const q=o&-o,j=31-Math.clz32(q),h=H[j],n=ALL^h,s=seen|q;
   if(!(h&zbits))continue;
   if(go(A&n,(C&n)|(A&h),(D&n)|(C&h),r,s,b-1,e)
      &&go(A&h,(C&h)|(A&n),(D&h)|(C&n),r-1,s,b-1,e)
      &&(!e||go(A,C,D,r,s,b-1,e-1))){win.set(k,q);return true;}
  }
  memo.add(k);return false;
 }
 const result=go(ALL,0n,0n,2,0,cap,e0);
 let checked=0;
 if(result&&!e0){
  for(let x=0;x<4096;x++)if(x===2062||pop(x)<=3){
   let y=0; for(let i=0;i<12;i++)for(let j=i;;j=(j-1)&i){y^=((x^2062)>>j&1)<<i;if(!j)break;}
   y=(y&15)|((y>>>4)&240);
   for(let p=-2;p<cap;p++)for(let q=p+1;q<cap;q++){
    let A=ALL,C=0n,D=0n,r=2,seen=0,n=0;
    while((A|C|D)&&r>=0){
     const mask=win.get([A,C,D,r,seen,0].join());
     if(!mask || seen&mask || n===cap)throw Error("invalid policy");
     seen|=mask; const i=31-Math.clz32(mask), flip=Number(n===p||n===q);
     const a=(pop(Q[i]&y)%2)^flip,h=a?ALL^H[i]:H[i],k=ALL^h;
     [A,C,D]=[A&k,(C&k)|(A&h),(D&k)|(C&h)];r-=a;n++;
    }
    if((r>=0)!==(x===2062))throw Error("wrong classification");checked++;
   }
  }
 }
 return [result,nodes,checked];
}
const win=solve(10,0,4), triple=solve(10,0,3), triple11=solve(11,0,3);
if(!win[0] || win[1]!==290523 || win[2]!==19800 || triple[0] || triple[1]!==269376 || !triple11[0] || triple11[1]!==89429)throw Error(JSON.stringify([win,triple]));
console.log(win,triple,triple11);
```
