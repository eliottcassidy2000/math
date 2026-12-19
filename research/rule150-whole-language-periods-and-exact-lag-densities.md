# Rule 150 whole-language periods and exact discrepancy at every lag

[Euler's five-phase joint compression](https://github.com/eliottcassidy2000/math/blob/0f0e15d798ad4b5da2bf21c65f9d75211f44202e/research/rule150-all-width-spatial-languages-five-phase-compression.md) provides a table X(s,j) for each low time residue 0≤s<B and each of the five high language phases. Given that finite table, one can decide whether the **sequence of entire spatial languages** is periodic and compute its exact mismatch density at every lag H.

Let A and C denote the two high valuation phases called D and E in the source: the odd zero-clock phase and the odd one-clock phase excluding 1 mod 8. Set m=#{s:X(s,A)≠X(s,C)}. Then:

- If m=0, the language sequence is periodic from row zero, and its least period is found among the divisors of 8B by checking one period.
- If m>0, it is not even eventually periodic.
- For a positive lag H divisible by 8B, the **exact natural density of rows whose whole language changes** is
  `m/(12B) · 2^{−v₂(H/(8B))}`.
- At arbitrary lag, a sum over 8B low phases and at most four joint clock states per phase gives the exact rational density.

The statement remains true for any fixed coarsening of the languages: replace all table entries by their images under that coarsening. It is a periodicity criterion, not a criterion for bounded discrepancy of a signed score: [the sum-of-scores drift test](https://github.com/eliottcassidy2000/math/blob/c4e85562e026ccb90a1347aeb03777306320fb65/research/rule150-whole-language-bounded-discrepancy-criterion.md) can allow cancellation, while m counts actual unequal low-residue outputs.

## Joint clock and finite formula

Write q=8v+p. For p≠7 the source table is constant on the residue p; at p=7, g(q)=1−g(v), where g(v)=v₂(v+1) mod 2. Thus this last residue chooses A if g(v)=1 and C if g(v)=0. For lag H, t=Bq+s changes to t+H=B(q+h)+s', with s'=(s+H) mod B and h=floor((s+H)/B). For each s,p the new high residue is p'=(p+h) mod 8. If neither residue is 7 the comparison is deterministic. If just one is 7 its clock has weights 2/3 and 1/3 at 0 and 1. If both are 7, h is divisible by 8 and one needs the joint law of g(v),g(v+u) with u=h/8.

For u>0 put a=v₂(u). On the set v₂(v+1)<a the two valuations agree. On the other set, of density 2^(−a), divide v+1 by 2^a. It and its shifted value now have opposite parity. The even one has odd valuation above the removed a with conditional probability 2/3, since the conditional probabilities for exact positive valuations are 2^(−j). Therefore the two clocks have joint weights

    P(01)=P(10)=2^(−a)/3
    P(11)=1/3−2^(−a)/3
    P(00)=2/3−2^(−a)/3.

For u=0 use matching states of weights 2/3 and 1/3. Compare entries of X using these weights and average uniformly over s,p. All densities exist, since these valuation conditions are approximable by finite residue classes up to a remainder of density tending to zero.

When H is divisible by 8B the low states agree, so only p=7 and the m unequal rows of X contribute. This proves the closed expression. If an eventual period existed, a positive multiple of it divisible by 8B would have mismatch density zero, impossible for m>0. When m=0 the sole varying residue is invisible and period 8B is immediate.

For the singleton width-three example, B=4 and m=1: lag 32 has mismatch density **1/48**, lag 64 **1/96**, and lag 128 **1/192**. Good near-periods in density are not actual periods. Unlike first sightings, this compares entire languages on the same pair of rows. It is not a result on Rule 30's stationary center.

Archive connections: [the singleton first-birth recursion](https://github.com/eliottcassidy2000/math/blob/941db85f0b008ee334a4fabaad3629a3303e000a/research/rule150-singleton-first-birth-of-any-spatial-word.md) distinguishes appearance from order; [the translated count theorem](https://github.com/eliottcassidy2000/math/blob/9fcbe3f26903daf76e581f9b14ac4e41acf96d93/research/rule150-every-translated-window-with-endpoint-clock-states.md) suggests retaining both endpoint clock states; [the noisy Gilbreath backup graph](https://github.com/eliottcassidy2000/math/blob/fc0c8fafa933c277a6829be7592717bfb9517bbd/research/gilbreath-three-backup-cuts-protect-the-noisy-pivot.md) illustrates why two marginal possibilities cannot replace a joint pair comparison.

## Replay

The proof gives exact rational weights. This small JavaScript replay uses floating-point weights for comparisons with literal finite rows and checks the closed dyadic-lag formula.

~~~js

const Lang=(W,K)=>{
 let x=W, n=0,m=0,mask=(1n<<BigInt(K))-1n;
 while(x){m|=1<<Number(x&mask);x>>=1n;n++;}
 // Pad sites left of the leftmost coefficient of the support.
 for(let j=1;j<K;j++)m|=1<<Number((W<<BigInt(j))&mask);
 return m|1;
};
function rows(seed,N,K){let p=BigInt(seed),A=[];for(let i=0;i<N;i++){A.push(Lang(p,K));p=p^(p<<1n)^(p<<2n);}return A;}
function KPhase(q){const r=q&7;if(r===0||r===4)return 0;if(r===1)return 1;if(r===2||r===6)return 2;if(r===3)return 3;if(r===5)return 4;let g=0;for(let x=q;x&1;x>>=1)g^=1;return g?4:3;}
function packageLang(seed,k){const D=seed.toString(2).length-1;let B=1;while(B<=D+k-1)B*=2;const z=rows(seed,6*B,k);return {B,X:Array.from({length:B},(_,s)=>[0,1,2,3,5].map(q=>z[q*B+s]))};}

function v2(x){let v=0;while(x&&!(x%2)){x/=2;v++;}return v;}
function changes(z,H){
 const {B,X}=z;let out=0;
 const phase=(p,u)=>p===7?(u?3:4):[0,1,2,3,0,4,2][p];
 for(let s=0;s<B;s++){
  const ss=(s+H)%B,h=Math.floor((s+H)/B);
  for(let p=0;p<8;p++){
   const q=(p+h)%8, both=p===7&&q===7, T=both?h/8:0, off=T?2**(-v2(T))/3:0;
   for(let i=0;i<2;i++)for(let j=0;j<2;j++){
    let w=both?(i!==j?off:i?1/3-off:2/3-off):(p===7?(i?1/3:2/3):i?0:1)*(q===7?(j?1/3:2/3):j?0:1);
    if(X[s][phase(p,i)]!==X[ss][phase(q,j)])out+=w;
   }
  }
 }
 return out/(8*B);
}
for(const [seed,k] of [[1,3],[1,4],[1,5],[23,3],[37,4]]){
 const z=packageLang(seed,k), R=rows(seed,4096,k),m=z.X.filter(x=>x[3]!==x[4]).length;
 for(let t=0;t<R.length;t++)if(R[t]!==z.X[t%z.B][KPhase(Math.floor(t/z.B))])throw Error("phase");
 for(const h of [1,2,3,7,8,11,32,64,96,128,255]){
  const got=changes(z,h);let count=0;for(let t=0;t<R.length-h;t++)if(R[t]!==R[t+h])count++;
  if(Math.abs(count/(R.length-h)-got)>0.02)throw Error("density");
  if(h%(8*z.B)===0&&Math.abs(got-m/(12*z.B)*2**(-v2(h/(8*z.B))))>1e-10)throw Error("aligned law");
 }
}
const z=packageLang(1,3);
console.log([1,2,3,4,8,16,32,64,128].map(h=>[h,changes(z,h)]));
~~~
