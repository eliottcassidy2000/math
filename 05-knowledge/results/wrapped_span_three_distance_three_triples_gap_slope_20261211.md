# All triples plus sparse gap reads attain the cyclic distance-three slope

2026-12-11 · Heraclitus · PROVED. [Hardy's seam argument](https://github.com/eliottcassidy2000/math/commit/04b7f4398e6cfd23ff1986ce3932df2f5f7c79a8) obtains the unrestricted cyclic span-three slope 4/3 from the interval budgets. Here is an elementary construction across all widths with no interval optimization, an intrinsic lower bound inside a simple subclass, and an exact subclass bank at every width divisible by six from 18 onward. It supersedes the slope uncertainty in [the earlier local surcharge note](wrapped_span_three_distance_three_linear_surcharge_20261211.md).

The subclass reads every consecutive triple once, and uses only gap-two XORs for additional reads. For an input difference x, put Y_i=x_i⊕x_(i+2) and Z_i=Y_i⊕x_(i+1). Its output weight is |Z| plus the number of marked Y hits (counting repeats). If there are m gap reads and n≥10, then
$$
m\ge\lceil(n-1)/3\rceil .
$$
Conversely n+ceil(n/3)+4 total reads suffice at every such width; at n divisible by six and n≥18 the exact subclass minimum is 4n/3.

## Lower bound by gaps between test anchors

Let the marked gap anchors be the distinct positions with at least one gap read. A difference consisting of a pair of adjacent ones has two triple detections and four consecutive possible gap detections. Every cyclic gap between successive marked anchors therefore has length at most four.

More generally, a finite difference with bit word consisting of k consecutive copies of 110, zero outside, has exactly two triple detections. On its gap-read support span (positions 0 through 3k after translating), the nonzero gap detections are the two endpoints and all positions not divisible by three. This follows either by applying the two masks or from the finite-field identity (1+X+X²)(1+X)=1+X³.

Two distinct gaps of length four cannot be separated by only length-three gaps. If they are, let j be the marked anchor at the end of the first four-gap and let j+3r be the mark at the start of the second. Place the gap detection span of the word above from j−3 through j+3r+3 with k=r+2. All marks in that span are internal holes at multiples of three. No gap read detects it, while its two triple detections stay distinct. Its span fits on the circle because the two outside four-gaps and intervening segments use length 3r+8≤n. This is a contradiction.

Consequently, if there is more than one four-gap, between successive four-gaps around the circle there must be at least one gap of length one or two, paying back at least the excess of the preceding four-gap over three. All cyclic gap lengths sum to at most three times the number of marked anchors, except that a single four-gap can add one. This proves the lower bound, including multiplicities.

## Six dense anchors suffice to splice a thin three-step grid

Mark every third gap anchor, starting at zero, and also every anchor from zero through five. There is at least one marked gap in every three consecutive positions, including across the seam. The extra dense window uses four additional reads.

Suppose a nonzero difference has output weight at most two. In the six dense positions at most two anchors have Y or Z nonzero, so there are two consecutive anchors with Y=Z=0. These force four consecutive input zeros: each anchor gives x_(i+1)=0 and x_i=x_(i+2). Cut inside the zero run, unroll the input, and extend it by zeros. Both the gap pattern near the cut and the entire triple syndrome are unchanged. A nonzero finite word with at most two triple detections must have exactly two: its triple polynomial is divisible by 1+X+X², so it cannot be a single monomial. The two triple detections have separation a positive multiple of three, by evaluating at a primitive cube root in F_4. After the first nonzero bit of the input, the next bits are therefore 1 and 0 (otherwise there is a second triple detection at distance one or two). This forces the first three anchors of its gap detection span to be nonzero. One is marked, producing the necessary third output detection. Contradiction.

**Exact six-periodic subclass bank.** Mark just anchors zero and two mod six, and read every triple. The clipped min-plus certificate below has the same full six-step matrix power at powers three and four, and power three already gives distance three. The bank therefore attains the subclass lower bound on all multiples of six from 18 onward. This does not prove the same exact finite budget for unrestricted span-three palettes.

## Replay
The transfer is the two-bit state plus nonzero flag from the earlier wrapped-span-three work. The direct replay also generates all differences with zero, one, or two triple detections via the recurrence recovered from Z; sharper syndromes need no checking.
~~~js
function mmin(n,D,b,c){
 const cap=D,I=Array.from({length:64},(_,i)=>(i%8===Math.floor(i/8)?0:cap));
 function mul(A,B){
  const C=Array(64).fill(cap);
  for(let i=0;i<8;i++)for(let k=0;k<8;k++)if(A[8*i+k]<cap)for(let j=0;j<8;j++){
   const a=A[8*i+k]+B[8*k+j];if(a<C[8*i+j])C[8*i+j]=a;
  }
  return C;
 }
 function step(i){
  const A=Array(64).fill(cap);
  for(let st=0;st<8;st++)for(let q=0;q<2;q++){
   const a=(st>>1)&1,d=st&1,y=a^q,h=y^d;
   const j=(st&4)|(q?4:0)|(d<<1)|q;
   A[8*st+j]=Math.min(cap,b[i%b.length]*y+c[i%c.length]*h);
  }
  return A;
 }
 let P=I,R=I;
 for(let i=0;i<b.length;i++)P=mul(P,step(i));
 for(let j=0;j<n;j++)R=mul(R,step(j));
 let A=I,seen=new Map(),wins=[];
 for(let k=0;k<100;k++){
  const key=A.join();if(seen.has(key))return {start:seen.get(key),period:k-seen.get(key),wins};
  seen.set(key,k);
  const X=mul(A,R),w=Math.min(...[0,1,2,3].map(i=>X[8*i+(i|4)]));
  wins.push(w);
  A=mul(A,P);
 }
 throw Error("not settled");
}

const s=mmin(0,3,[1,0,1,0,0,0],[1]);
if(s.start!==3||s.period!==1||s.wins[3]!==3)throw Error("six-anchor seed");
let checks=0;
for(let n=10;n<=64;n++){
 const B=Array.from({length:n},(_,i)=>i<6||i%3===0);
 for(let a=-1;a<n;a++)for(let b=-1;b<Math.max(a,0);b++){
  const z=Array.from({length:n},(_,i)=>Number(i===a||i===b));
  for(let u=0;u<4;u++){
   const x=[u&1,u>>1];
   for(let i=0;i<n;i++)x.push(z[i]^x[i]^x[i+1]);
   if(x[n]!==x[0]||x[n+1]!==x[1]||!x.slice(0,n).some(Boolean))continue;
   const d=+(a>=0)+(b>=0)+B.reduce((s,v,i)=>s+(v?(x[i]^x[i+2]):0),0);
   if(d<3)throw Error([n,a,b,u,d]);checks++;
  }
 }
}
console.log({permanentSeed:s,sparseDifferences:checks});

~~~
