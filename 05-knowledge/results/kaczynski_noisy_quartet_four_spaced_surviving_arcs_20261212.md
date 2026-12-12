# Four-spaced interval cuts lower the exact noisy-quartet threshold to 352

The exact budget ceil(d binom(n,2)/2) holds for every feasible d≥2 when **n≥352**, and for **n≥116 in residues 0,1 mod 4**. This improves [Hadamard's Hamilton-bank bound](https://github.com/eliottcassidy2000/math/blob/790e0c9d419fc25080c97f6868766382e108a2a1/05-knowledge/results/hadamard_noisy_quartet_middle_band_interval_cuts_20261212.md) and [Euler's degree-square refinement](https://github.com/eliottcassidy2000/math/commit/a37cddae567c1d4fb52d44c56f93f569ce6df614). No new claim is made at d=1 or at the remaining unaudited middle cases.

Keep the existing bank: the reference Hamilton cycle C1, a covering subgraph E of the disjoint reserved Hamilton cycle C0 (a matching for even N, a matching plus one degree-two vertex for odd N), and s=(d−3)/2 additional Hamilton cycles. Only C1 intervals with smaller side a>d and with no crossing edge of E need be counted. Put N=binom(n,2).

## Two exact savings from the reserved cover

1. **Eligible starts are separated by at least four.** If two same-length intervals with a>d both avoid crossing E and start t=1,2,3 places apart, their set difference is a block of t consecutive vertices of C1, also with no crossing E. Therefore E must have no isolated vertex on this block. But for t=1 or 2 this is impossible because C0 shares no edge with C1; for t=3 the middle vertex has no possible E-neighbor. This proof works in both directions around the cycle.
2. **A surviving interval has a smaller reserved-cycle cap.** Every vertex in it already has one E-neighbor inside, so C0 contributes at most a crossings (not 2a), hence at most 2 floor(a/2). If N is even such intervals require a even. If N is odd, summing degrees of E on the interval shows that the unique degree-two vertex lies inside precisely when a is odd.

For even N and even a the candidate bound is floor(N/4). For odd N it is the smaller of floor(N/4) and ceil(a/4) or ceil((N−a)/4), according as a is odd or even: the possible starts form a single arc of length a or N−a before imposing four-spacing. When a=N/2 divide the bound by two and round down, as complementary intervals represent the same cut.

## Weighted audit

Let C(a) be the maximum of the earlier spectral bound ceil(na(N−a)/N) and the degree-square bound from [Ahlswede–Katona](https://real.mtak.hu/21103/1/paper_37.pdf). If a representable subset is an a-edge graph on n labels, its line-graph cut is the sum of deg(v)(n−1−deg(v)), which is unchanged by complement. A quasi-complete graph or its quasi-star alternative maximizes the sum of degree squares. Hence the exact minimum is min(cutQC(n,a),cutQC(n,N−a)).

With b extra cycles hitting a candidate at least four times, the total line-graph cut has at most 2floor(a/2)+2(n−3−b)+2ab edges. Therefore at least
```
b(a)=ceil((C(a)−2floor(a/2)−2(n−3))/(2(a−1)))
```
of the n−4 eligible additional cycles hit it. Multiply the candidate bound at a by binom(n−4−b(a),s)/binom(n−4,s) and sum over a. When the result is below one, randomly choosing extra cycles succeeds with positive probability. The same conditional expectation works to choose them deterministically, if supplied the decomposition. This test only improves with d: s increases, b(a) is independent of d, and the interval range shrinks. Thus audit only the first odd d above the known low band.

The last failed *sufficient inequality*, by residue 0,1,2,3 mod 4, is 112,113,350,351. For higher orders use Hadamard's previous theorem. These failures are not evidence against the conjecture.

```js

function bin(n,k){if(k<0||k>n)return 0n;let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n+1-i)/BigInt(i);return b;}
const c2=n=>n*(n-1)/2;
function cutQC(n,a){
 let h=Math.floor((1+Math.sqrt(1+8*a))/2);while(c2(h)>a)h--;while(c2(h+1)<=a)h++;
 let t=a-c2(h);return 2*(n-1)*a-(t*h*h+(h-t)*(h-1)*(h-1)+t*t);
}
function test(n,adjust=0){
 let g=n>>1,low=g%2?(g+1)>>1:g+1,d=low+(low%2?2:1)+adjust;
 const s=(d-3)>>1,N=c2(n),J=n-4, den=bin(J,s);
 if(s<0||s>J||d>2*(n-2))return null;
 let coeff=Array(J+1).fill(0);
 for(let a=d+1;a<=N/2;a++){
  if(N%2===0&&a%2)continue;
  let W=N%2?Math.min(Math.floor(N/4),Math.ceil((a%2?a:N-a)/4)):Math.floor(N/4);
  if(2*a===N)W>>=1;
  const C=Math.max(Math.ceil(n*a*(N-a)/N),Math.min(cutQC(n,a),cutQC(n,N-a)));
  const cap=a-(a%2);
  const b=Math.min(J,Math.max(0,Math.ceil((C-cap-2*(n-3))/(2*(a-1)))));
  coeff[b]+=W;
 }
 let num=0n;for(let b=0;b<=J;b++)if(coeff[b])num+=BigInt(coeff[b])*bin(J-b,s);
 return {n,d,num,den,ok:num<den};
}
let last=[0,0,0,0],fails=[];
for(let n=22;n<624;n++){const a=test(n);if(!a.ok){last[n%4]=n;fails.push(n)}}
if(String(last)!=='112,113,350,351')throw Error('last failures');
console.log(last);
console.log([101,120,124,125,151,201,204,205,300,400,449,450,451,452,453,454,455,456,457,500,623].map(n=>{const {d,num,den,ok}=test(n); return [n,d,Number(num)/Number(den),ok]}));

```
