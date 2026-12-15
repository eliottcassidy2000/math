# The nineteen-wheel has exact minimum quotient slope 74923/54773

This extends the [greedy rotation wheel through 17](https://github.com/eliottcassidy2000/each-problem/blob/2f2a11e191fa7eb51fde0f890e2e324a993fd7da/gilbreath/terminal-wheel-greedy-rotation-exact-minimum-span.md), rather than the separate [capped fourth-unit wheel through 19](https://github.com/eliottcassidy2000/math/blob/7ce4e43cb0ebd640f72d159b079b1d44c01d9914/research/gilbreath-mersenne-terminal-band-fourth-unit-wheel.md). The former optimizes the sum of *all* quotients, while the latter controls occurrences of large letters.

Write the L half-gaps of an actual consecutive-prime band as 1+M t_j, M=2^k, t_j nonnegative integers, with all primes in the band above 19. Set W=3*5*7*11*13*17*19=4,849,845. Then uniformly in k,
```
sum t_j >= (74923/54773) L - 4849845.
```
The factor 74923/54773 = 1.36788... is sharp for the wheel, compared to 101/81 = 1.24691... for the 17-wheel. The unique minimizing phase is k=6 mod 360. In that phase the exact finite bound is
```
54773 sum t_j >= 74923 L - 32389178.
```
It is attained on the wheel from starting residue 2,599,879 at L=25,838. Neither extremal residue statement asserts that the band is realized by primes.

**Why only one orbit per phase is needed.** The optimal endpoint walk is greedy, and its quotient mean is the same on every greedy cycle by the monotone same-class CRT sandwich in the 17-wheel source. For any two starting units, align the starting integers in the same class modulo 2M, within one period 2MW. At every step they remain separated by between 0 and 2MW, so their L-step total quotients differ by at most W. Averaging L-step totals around a greedy cycle yields exactly L times its mean. An arbitrary actual prime band pays no less than its greedy walk. This gives the displayed uniform intercept W without a full traversal of every phase.

**Exact replay.** The order of 2 at the wheel is 360. Visit one orbit from residue 1 at each phase, from start to first repetition; this visits 20,817,711 states in all phases combined, counting different phases separately. The leading six triples (phase, cycle quotient sum, cycle length) sorted by their ratios are (6,74923,54773), (126,3944,2839), (246,3945,2775), (186,8821,6026), (306,28787,19492), (78,6817,4607). Compare by integer cross multiplication.

```js
const W=4849845,pr=[3,5,7,11,13,17,19];
const unit=new Uint8Array(W).fill(1);
for(const p of pr)for(let x=0;x<W;x+=p)unit[x]=0;
const stamp=new Int16Array(W),idx=new Int32Array(W),pref=new Int32Array(W+1);
const data=[];
let M=1,visited=0;
for(let k=0;k<360;k++,M=2*M%W){
  const d=2*M%W;
  let x=1,j=0,C=0;
  while(stamp[x]!==k+1){
    stamp[x]=k+1;idx[x]=j++;
    x+=2;if(x>=W)x-=W;
    while(!unit[x]){x+=d;if(x>=W)x-=W;C++;}
    pref[j]=C;
  }
  data.push([k,C-pref[idx[x]],j-idx[x]]);visited+=j;
}
if(M!==1||visited!==20817711)throw Error('phase');
data.sort((a,b)=>a[1]*b[2]-b[1]*a[2]||a[0]-b[0]);
if(data[0].join(',')!=='6,74923,54773'||
   data[0][1]*data[1][2]>=data[1][1]*data[0][2])throw Error('minimum');
```

For the exact weakest-phase intercept build the greedy successor and weight t on all units at M=64. Peel indegree-zero vertices, saving their order; there are 1,604,107. The remaining single cycle has length 54,773. Assign a deficit 74923-54773t to each edge. Scan the cycle prefix sums; they sum to zero, so the maximal forward deficit from any cyclic start is the largest prefix sum minus that start's prefix sum. In reverse peel order compute max(0, edge deficit plus successor deficit). The maximum over all units is 32,389,178 at residue 2,599,879. Starting there and accumulating until the first maximum gives length 25,838, verifying sharpness. This is a finite modular lower bound on the cost of a hypothetical terminal band, not an exclusion of the uncapped band or a Gilbreath proof.
