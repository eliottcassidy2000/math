# The 144- and 1440-step fifth-split rank fence

Work in the [least-gap fifth inverse split remaining after target adjacency](https://github.com/eliottcassidy2000/math/blob/7b88f8442eead3545591de1bbe2d614730cb1bc5/research/collatz-0110-split-target-adjacency-one-residue.md). The named minimum is m=25339+24576t and the other source is p=45217+49152t=2m−5461, for t≥0. The two named odd targets are x=(3p+1)/4=(3m−8191)/2 and y=(3m+1)/2; y−x=4096. Adjacency forbids any other cycle site in (x,y). Keep both shortcut probes as in the [two-source descent test](https://github.com/eliottcassidy2000/math/blob/745c2eb2edf52b8416e6ec30f5d2673749813bfc/research/collatz-0110-fifth-split-double-descent-to-depth-30.md).

**All parameters, not a scan cutoff:** In the first 1,440 shortcut steps the rank test is the first veto only for t=0. There it reproduces the already named site 36,217 at step 13 of the p-probe. For every other t, neither probe hits the forbidden open gap within that horizon *before either descends below m*. In particular, more rank-only sampling of these same two probes does not improve the current 1,440-step test. The finite descent census below is a separate bounded-depth result.

## Phase fence with exact integer comparisons

For a probe from z0 and j shortcut steps with ell odd steps, as long as there has been no descent, its current value is
```
z_j = z0 (3^ell / 2^j) E,        1 ≤ E ≤ 1/(1−j/(3m)).
```
Indeed E is the product of the factors 1+1/(3z) at odd steps, where z≥m. The upper bound follows by dominating the expansion by the geometric series in the sum of its nonnegative increments. Reaching an even value below m excludes the chart too: subsequent halving reaches a smaller odd value.

Relative to slope 3/2 for the m-probe and 3/4 for the p-probe, let R=3^(ell−1)/2^(j−1) or 3^(ell−1)/2^(j−2), respectively. If R=1, the probes land exactly on y at j=1 and x at j=2, so do not violate adjacency. The p-probe at j=1 is 2x and the starts are outside the open gap. For R<1 write R=1−g: the fences sufficient to stay at or below x are m≥(8191+j)/(3g) (m-probe) and m≥j/(3g) (p-probe). The first uses x/(1.5m)=1−8191/(3m); the second gives z_j≤(3/4)p<x. If R>1 write R=1+g. To stay at or above y it suffices that m≥1/(3g) (m-probe) or m≥(16385+16383g)/(6g) (p-probe), using the lower carry bound E≥1.

At a fixed j only the closest power of 3 below and above the relevant power of 2 can be hardest. Over steps 1…144 and 1…1,440 the integer fence thresholds for m are 1,309,154 and 62,557,521, respectively, so it suffices to inspect t<53 and t<2,545. In both cases the strongest threshold is on the positive side of the p-probe. For 144 the receipt is 3^53/2^84, at shortcut step 86. For 1,440 it is 3^665/2^1054, at step 1,056. Integer replay of the finite exceptions certifies the single early rank hit.

## Archive lineage: 144 and 1440

The [144-wrap Petersen reading](https://github.com/eliottcassidy2000/math/blob/e80bae02d406cef5f7f00f7dad8a73a6bc38c769/research/collatz-petersen-quarter-phase-144-wrap-sixteen-raw.md) has 15 calibrated support products but needs 16 literal cells to correct a wrong raw read. In the present chart, optional rank observations likewise must be distinguished from literal trajectory certificates; the arithmetic, not the size of the bank, decides when the extra reads do work. The [older octic/Collatz session](https://github.com/eliottcassidy2000/math/blob/e80bae02d406cef5f7f00f7dad8a73a6bc38c769/05-knowledge/results/square11_octic_langlands_collatz_20261006.md) counted the six-fixed-point S8 pattern at density 1/1440 (28 transpositions out of 8!), and separately certified Collatz phase comparisons with exact root isolation. The [tournament quotient archive](https://github.com/eliottcassidy2000/math/blob/e80bae02d406cef5f7f00f7dad8a73a6bc38c769/05-knowledge/results/prime_quotient_collatz_branch_code_20261201/README.md) has a separate exact 1440 difference from a hidden slot at the second wrap. [Riemann’s terminal mixing test](https://github.com/eliottcassidy2000/math/blob/1cd10e1aa496a9b4f8d20d9c804c2226163467fe/research/riemann-collatz-144-1440-terminal-mixing.md) transfers that delayed-read idea to a mod-5 lift. The present test is complementary: it tracks a moving open interval in physical height rather than merely a terminal residue. Here 144 and 1440 are two actual test horizons; the proof reuses the exact phase-comparison principle, not the permutation density or the Petersen count as an orbit law.

## Finite descent census

For 0≤t<2^24, t=0 is the only rank-first rejection. Every other parameter has a descent witness by step 155, and exactly one is still open at step 144: t=14,079,192. Its minimum is 346,010,247,931. The p-probe first lands below it at step 155, at the odd site 289,222,005,871. At step 144 the two values are 3,656,337,485,777 and 812,519,434,873. There are no synchronized collisions in this finite census. This certifies the tested chart cases, not every parameter or every Collatz seed. The remaining next test for an unbounded result is a third independently forced site or a new restriction on the admissible minima, not a denser rank scan inside the same open gap.

## Exact integer replays

The first block is the unbounded-parameter rank fence. The second is the separate pointwise descent census: ordinary Number arithmetic is used only within the exact integer range; the shortcut promotes to BigInt before the next 3z+1 could leave that range.

```js
function fence(H){
 const P=[1n];for(let j=1;j<=H+2;j++)P.push(3n*P.at(-1));
 const ceil=(a,b)=>(a+b-1n)/b;let best=Array(4).fill(null);
 for(let probe=0;probe<2;probe++)for(let j=1+probe;j<=H;j++){
  const D=1n<<BigInt(j-1-probe);let k=0;while(P[k]<D)k++;
  // k is first exponent with P[k]>=D; skip equality.
  if(k>0){const E=D-P[k-1],m=probe?ceil(BigInt(j)*D,3n*E):ceil(BigInt(8191+j)*D,3n*E),i=2*probe;
   if(!best[i]||m>best[i][0])best[i]=[m,j,k];}
  const u=k+Number(P[k]===D),E=P[u]-D,m=probe?ceil(16385n*D+16383n*E,6n*E):ceil(D,3n*E),i=2*probe+1;
  if(!best[i]||m>best[i][0])best[i]=[m,j,u+1];
 }
 return best.map(x=>[Number(x[0]),x[1],x[2]]);
}
function scan(T,H){
 const W=[];let latest=0;
 function next(z){return z&1n?(3n*z+1n)/2n:z/2n;}
 for(let t=0;t<T;t++){
  const m=25339n+24576n*BigInt(t),p=45217n+49152n*BigInt(t),x=(3n*p+1n)/4n,y=(3n*m+1n)/2n;
  let a=m,b=p;
  for(let j=0;j<=H;j++){
   if(a<m||b<m)break;
   if(((a&1n)&&x<a&&a<y)||((b&1n)&&x<b&&b<y)){W.push([t,j,String(a),String(b)]);latest=Math.max(latest,j);break;}
   a=next(a);b=next(b);
  }
 }
 return {W,latest};
}
if(JSON.stringify(fence(144))!=="[[241487,66,42],[160,85,54],[1960,67,42],[1309154,86,54]]" ||
   JSON.stringify(fence(1440))!=="[[2830857,486,307],[7636,1055,666],[158883,487,307],[62557521,1056,666]]" ||
   JSON.stringify(scan(2545,1440))!=='{"W":[[0,13,"60887","36217"]],"latest":13}')throw Error("rank replay");
```

```js
const got=(()=>{
const N=2**24, H=1440;
let longest=[0,0,0],bestSolo=[0,0,0],hit0=0,hit1=0,at144=0,fail=[],peak=0,rank=[],same=[];
const counts=new Int32Array(H+1),mods=new Uint32Array(15),maxima=new Uint16Array(15);
function test(t){
 const m=25339+24576*t,p=45217+49152*t,x=(3*p+1)/4,y=(3*m+1)/2;
 let a=m,b=p,aa=null,bb=null,mode=0;
 const cap=3002399751580330;
 function walk(z,v){if(v!==null)return v%2n?(3n*v+1n)/2n:v/2n;return z>cap?(z%2?(3n*BigInt(z)+1n)/2n:BigInt(z)/2n):z%2?(3*z+1)/2:z/2;}
 for(let i=0;i<=H;i++){
   if(a<m||b<m)return [i,0];
   if((typeof a==='number'&&a%2===1&&a>x&&a<y)||(typeof b==='number'&&b%2===1&&b>x&&b<y))return [i,1];
   if(typeof a==='bigint'&&a%2n===1n&&a>x&&a<y || typeof b==='bigint'&&b%2n===1n&&b>x&&b<y)return [i,1];
   if(a==b)return [i,2];
   if(i===H)break;
   a=walk(a,typeof a==='bigint'?a:null);b=walk(b,typeof b==='bigint'?b:null);
 }
 return [H+1,-1];
}
for(let t=0;t<N;t++){
 const [i,j]=test(t); if(j===0)hit0++;if(j===1){hit1++;rank.push([i,t]);}if(j===2)same.push([i,t]);;
 if(i<=H)counts[i]++;else if(fail.length<100)fail.push(t);
 if(i>144)at144++;if(i>longest[0])longest=[i,t,j];
 maxima[t%15]=Math.max(maxima[t%15],i);
 if(i>=30)mods[t%15]++;
}
return {N,longest,hit0,hit1,hit2:N-hit0-hit1-fail.length,at144,fail,rank,same,mods:[...mods],maxima:[...maxima],tail:[...counts].map((n,i)=>[i,n]).filter(([i,n])=>i>=25&&n)};
})();
if(got.hit0!==16777215||got.hit1!==1||got.hit2!==0||got.at144!==1||
   got.longest.join()!=="155,14079192,0"||got.fail.length)throw Error(JSON.stringify(got));
```

## Next live test: a named ternary lane forces two high predecessors

The same affine chart gives m mod 9 = 4+6t and p mod 9 = 1+3t. Both sources are 1 mod 3, so an odd predecessor of either must use an even exponent a, with value (2^a z−1)/3. When t≡2 mod 3 both z are 7 mod 9. The a=2 predecessor would then be divisible by 3; it cannot appear in a positive cycle. So both a are at least 4. Consequently this lane has two distinct required high entries, at least (16m−1)/3 and (16p−1)/3 respectively. The p predecessor is outside [m,2m) even on the other two lanes. This gives a separate cycle-shape constraint using the common mod-9 register of 144 and 1440. It does not claim a single known predecessor or certify descent.
