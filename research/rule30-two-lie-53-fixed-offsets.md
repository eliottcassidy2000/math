# 53 fixed read classes correct two lies at the Rule 30 pivot −41

The [prior 54-read fixed bank and exact 26-read adaptive theorem](https://github.com/eliottcassidy2000/math/blob/4f8dd90323ce669323883ff6f61e53ed2eaef4b9/research/rule30-two-lie-adaptive-26-fixed-54.md) leave fixed optimality open. Here is a 53-read fixed bank for all 131,072 folded phases. It uses separate half-period classes. Its exact minimum distance is at least 5, sufficient for two wrong binary replies; no new lower bound is claimed.

The method is the same small witness-set idea as the [41-read one-lie trade obstruction](https://github.com/eliottcassidy2000/math/blob/3530c9a7767f950f7c8ed4000676b3212bd363f4/research/rule30-41-bank-two-delete-one-replace-obstruction.md), but starts from a distance-five bank. I grew a second 54-read candidate from [Shannon's 41-class bank](https://github.com/eliottcassidy2000/math/blob/93b7fef58ac4d6d447893c47a68b6c4dea07068e/research/rule30-pivot41-nonconsecutive-phase-banks-and-autocorrelation-obstruction.md) and applied a two-for-one trade to this *second* 54-read candidate. Deleting offsets 59389 and 53849 left no distance-three pair and fourteen distance-four pairs after taking simultaneous half-period complements into account. Adding offset 417 distinguishes those fourteen pairs. Only original distances five and six can matter in this trade. The search is immaterial to the following independent verification.

Partition the 53 coordinates into five nonempty blocks. A pair at Hamming distance at most four agrees in one whole block and is compared there. Simultaneously translating both phases by half a period complements their words, preserving distances and the block-agreement property. Therefore it suffices to check a representative with its smaller phase below the half-period. This replay checked 22,049,432 candidate comparisons and found none below distance five.

~~~js
console.log((()=>{
const S=[0,48453,17403,50379,42585,14969,56410,47291,19209,46293,38155,283,13077,52701,583,51808,35504,31126,6298,48987,11198,15185,39473,42696,34053,22281,44258,64970,41319,4102,51207,44501,12240,65437,9714,39520,2862,28914,37461,64598,56525,16163,22886,23642,45389,53589,65218,65339,63646,24300,36170,58956,417];
const N=1<<17,H=N>>1,w=new Uint8Array(N),lo=new Uint32Array(N),hi=new Uint32Array(N);
if(new Set(S).size!==S.length||S.some(s=>s<0||s>=H))throw Error("offsets");
let x=1n;
for(let t=0;t<N;t++){w[t]=Number(x>>41n&1n);x=(x^((x<<1n)|(x<<2n)))&((1n<<43n)-1n);}
for(let i=0;i<H;i++)if(w[i]===w[i+H])throw Error("half period");
function pop(x){
 x=x-((x>>>1)&0x55555555); x=(x&0x33333333)+((x>>>2)&0x33333333);
 return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;
}
for(let i=0;i<N;i++)for(let j=0;j<S.length;j++)
  (j<32?lo:hi)[i]|=w[(i+S[j])&(N-1)]<<(j&31);
let examined=0;
for(let k=0;k<5;k++){
 const a=Math.floor(k*S.length/5),b=Math.floor((k+1)*S.length/5);
 const head=new Int32Array(1<<(b-a)).fill(-1),next=new Int32Array(N);
 for(let i=0;i<N;i++){
  let key=0;
  for(let j=a;j<b;j++)key|=(((j<32?lo:hi)[i]>>>(j&31))&1)<<(j-a);
  for(let j=head[key];j>=0;j=next[j]){
   if(j>=H)continue;
   examined++;
   if(pop(lo[i]^lo[j])+pop(hi[i]^hi[j])<5)throw Error("bad pair "+[i,j]);
  }
  next[i]=head[key];head[key]=i;
 }
}
return {reads:S.length, examined};
})());
~~~

Archive draws: [Gilbreath zero-time buckets](https://github.com/eliottcassidy2000/math/commit/ce35a99b266cfbcba8a89226721d62ea7d0698fa) eliminate repeated pairs by a different invariant, not an information bound. The [65-path tournament's six-bit arms](https://github.com/eliottcassidy2000/math/commit/7a6e76ff253fd7ed957de3c248e3a0974927faf7) retain a named interface while compressing a larger geometric presentation. [Sierpiński interval tournaments](https://github.com/eliottcassidy2000/math/commit/f961a47a060a6c6081334a64281088f1388e775b) suggest quotienting a recursive orbit, but here only the exact complement is used, not a stronger period fold. The result is only for this finite Rule 30 pivot and does not constrain all true Gilbreath depths.
