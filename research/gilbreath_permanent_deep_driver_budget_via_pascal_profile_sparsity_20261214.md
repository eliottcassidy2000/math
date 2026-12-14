# Permanently certify several paid drivers per low-address lane

The [whole-edge projection census](https://github.com/eliottcassidy2000/math/blob/b7ec760f466672f47d315cd7326ee6789fbea183/research/heraclitus_gilbreath_permanent_binary_budget_by_projection_coverage_20261214.md), [variation across panels](https://github.com/eliottcassidy2000/abstract-structures/blob/7b6c74dc0783a2319fd91543477b2ba1e3e644df/abstract-concepts/gilbreath-reverse-pascal-permanent-tail-budget-from-finite-prime-panels.md), and [separate cutoff and resolution](https://github.com/eliottcassidy2000/math/blob/e3b3aa9ddaa0dd37624b3872492d936d0a3d1ee6/research/gilbreath_permanent_binary_tail_separate_cutoff_and_resolution_20261214.md) charge at most one guaranteed driver per low-address lane. Retaining a **word of aligned differences**, not just the fact that one difference is nonzero, certifies multiple drivers per lane permanently. This is a fixed cutoff in the order, not a moving near-wall tail or an all-depth bound on the gap.

## Peeling the cutoff is exact

Let b_j=(q_j−1)/2 mod 2 for the odd primes, and let c_(N,k) be the reversed Newton coefficient at prefix endpoint N. The actual driver of order k is paid (2 mod 4) iff c_(N,k)=1, taking k≥1. Fix P a power of two, a low lane r<P, and choose endpoints j≡N mod P so that H=(N−j)/P is a nonnegative integer. The known local Newton read U_r(H) based on the block of P labels ending at j satisfies

    U_r(H)=Σ_J c_(N,JP+r) binom(H,J) mod 2.

The high-block relation is exact by splitting the Lucas submask condition and inverting the low P-slot triangle. The forward difference on H has the exact higher-order identity

    Δ^d U_r(H)=Σ_(J≥d) c_(N,JP+r) binom(H,J−d) mod 2.

Indeed the unit difference lowers the binomial index by one, and then iterate. Thus d need not be dyadic. For dyadic d, only the two block reads at high addresses H and H+d are needed. The higher bit mark is not approximated: all global orders below dP are killed.

## Use the whole word to price the surviving lane

Supply L consecutive values of the peeled high-block difference. A single paid high slot J≥d contributes a length-L vertical Pascal profile. This is exactly the [finite profile dictionary](https://github.com/eliottcassidy2000/math/blob/c213eb56925a2367d80d071adaf2fa3066357210/research/gilbreath_wall_profiles_pascal_language_exact_dictionary_and_dyadic_horizon_20261214.md), closed under reversal and including its clipped words. Write D for that dictionary and D+D for all XORs of two words in it, including repetitions and zero. A nonzero observed word costs at least one paid driver. If outside D it costs at least two; if outside D+D it costs at least three. More generally membership in the j-fold sum is necessary for j paid drivers. The condition is not claimed sufficient: the separate words must still share one absolute block origin, and some addresses might not fit a specified N.

Sum these lower bounds over low lanes r (their global addresses are disjoint), then take the minimum over the unknown phase N mod P. For several overlapping observations in the same lane take the **maximum** of their certified costs, not the sum. This compares *structure* across multiple marks and cannot be recovered from the individual counts of nonzero paired differences.

## Verified actual-prime panels

Use L=32, so there are 994 possible one-driver words including zero and 373,519 words in their double XOR dictionary. These are exhaustive finite sets, not a random-sign estimate. The rows below permanently certify the stated number of paid drivers at orders at least the fixed cutoff for every true prime prefix containing the indicated number of odd-prime labels.

| Low width P | Fixed order cutoff dP | Odd-prime labels read | Last prime read | Guaranteed drivers | Binary mass |
|---:|---:|---:|---:|---:|---:|
| 256 | 16,384 | 24,832 | 284,833 | 767 | 1,534 |
| 512 | 32,768 | 49,664 | 607,421 | 1,535 | 3,070 |
| 1,024 | 65,536 | 99,328 | 1,289,933 | 3,069 | 6,138 |
| 512 | 131,072 | 147,968 | 1,986,277 | 1,534 | 3,068 |

This is a different tradeoff from a larger total certified mass at a lower order cutoff. It does not rule out a sparse zone that moves toward the final wall, estimate actual prime signs from short marginals, or prove that the binary budget funds every driver. The adjacent [moving-band face projection](https://github.com/eliottcassidy2000/math/blob/89b91bf90ab39d901d3d8c9d3295e8e7d22cb1db/research/gilbreath_moving_driver_bands_face_projection_and_sharp_budget_20261214.md) uses later observed labels to localize a zone at a specified endpoint; the certificate here uses only fixed old labels and holds for every future endpoint. [Curried Pascal horizons](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) retain the response word rather than one Boolean outcome. That extra response information supplies the multiple-driver obstruction.

## Replay

The code gathers the transformed block reads and XORs pairs separated by dP labels before testing each lane. All d in this replay are dyadic; the derivation above also handles a general order with the full difference word. The observed words are read in reverse H order, which does not affect membership in the profile dictionaries.

~~~js

function profiles(L){
 let M=1;while(M<L)M*=2;
 const U=(1n<<BigInt(L))-1n,dict=new Set([0]);
 for(let j=0;j<M;j++){
   let f=0n;for(let u=0;u<M;u++)if(!(u&j))f|=1n<<BigInt(u);
   for(let r=0;r<M;r++){
    const lo=f>>BigInt(r),hi=f<<BigInt(M-r);
    for(const w of [lo,hi,lo|hi])dict.add(Number(w&U)>>>0);
   }
 }
 const both=new Set(), words=[...dict];
 for(let i=0;i<words.length;i++)for(let j=i;j<words.length;j++)both.add((words[i]^words[j])>>>0);
 const cost=w=> w===0?0:dict.has(w)?1:both.has(w)?2:3;
 return {cost,d:dict.size,d2:both.size};
}
function run(P,L,d,T){
 if((d&(d-1))||d<1||L>32||T<(d+L+1)*P)throw Error('parameters');
 const model=profiles(L);
 const max=Math.ceil(T*(Math.log(T)+Math.log(Math.log(T))+3)),s=new Uint8Array(max),p=[];
 for(let n=2;n<max&&p.length<T;n++)if(!s[n]){
  if(n>2)p.push(n);for(let j=n*n;j<max;j+=n)s[j]=1;
 }
 if(p.length!==T)throw Error('sieve range');
 const row=new Uint8Array(P);
 const data=new Uint32Array(T*(P>>>5));
 for(let j=0;j<T;j++){
  for(let r=Math.min(j,P-1);r>0;r--)row[r]=row[r-1];
  row[0]=(p[j]>>1)&1;
  for(let r=1;r<=Math.min(j,P-1);r++)row[r]^=row[r-1];
  if(j<P-1)continue;
  const v=j*(P>>>5);
  for(let q=0;q<P;q++)data[v+(q>>>5)]|=row[q]<<(q&31);
 }
 let min=Infinity,best,global=Array(4).fill(0),ex;
 for(let a=0;a<P;a++){
  const F=Array(4).fill(0);
  for(let r=0;r<P;r++){
   let w=0;const start=a+P,widx=r>>>5,bit=r&31;
   for(let j=0;j<L;j++){
    const low=((start+j*P)*(P>>>5))+widx;
    const high=low+d*P*(P>>>5);
    w|=((data[low]^data[high])>>>bit&1)<<j;
   }
   const z=model.cost(w>>>0);F[z]++;global[z]++;
  }
  let score=F[1]+2*F[2]+3*F[3];
  if(score<min){min=score;best=a;ex=F;}
 }
 return {P,L,d,T,prime:p.at(-1),cutoff:d*P,min,best,ex,global,dictionary:model.d,pairs:model.d2};
}

for(const [P,L,d,T,want] of [[256,32,64,24832,767],[512,32,64,49664,1535],
 [1024,32,64,99328,3069],[512,32,256,147968,1534]]){
 const a=run(P,L,d,T);
 if(a.min!==want||a.dictionary!==994||a.pairs!==373519)throw Error(JSON.stringify(a));
 console.log(a);
}
~~~
