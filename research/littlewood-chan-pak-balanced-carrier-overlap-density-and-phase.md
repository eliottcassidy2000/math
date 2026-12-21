# Low-height overlap and the global limit of the balanced C3 carrier

This is about the balanced subfamily X=2^k(4Y+2)+d, 0≤d<2^k, k,Y≥0, of [the explicit C3 tournament carrier](https://github.com/eliottcassidy2000/math/blob/ec60b9481ee9e0fff95b7e079815ba0c46c62d2a/research/chan-pak-balanced-carrier-skew-ferrers-exact-pair-tower.md), including both the [separated and overlapping skew blocks](https://github.com/eliottcassidy2000/math/blob/b8c871412b3481df1894e9de42b28b6d36e2bade/research/chan-pak-balanced-carrier-all-skew-cut-fibers.md). The unrestricted carrier and the unrestricted tournament problem are not bounded by this note.

## Overlap can widen windows, but only across companion parities

At any fixed Y, and even unioning all Y of the same parity and all k, the heights occupy only two odd classes mod 6. Indeed p is always even, and
```
F(X,Y) ≡ 5+4(Y mod 2)+2(X mod 2)  (mod 6).
```
Even Y yields residues 5,1 and odd Y yields 3,5. No same-parity union can yield three consecutive odds, even when individual skew fibers overlap.

Both parities together have wider runs. The triple 253,255,257 comes from (X,Y,k)=(33,0,4),(12,1,1),(13,1,1). A completed raw-address census through 10,000,000 finds a run of fourteen consecutive odds from 8,380,631 to 8,380,657, using just Y=0,1,4. There are no longer runs in this census. See exact replay below; this is a finite record, not a universal width bound.

## Global exclusion even allowing every companion

Despite those windows the upper density among **all integers** in this balanced subfamily is at most
```
(π/2−log 2)/6 = approximately 0.14628 .
```
Thus it misses more than 70% of the odd integers in upper-density terms (more precisely, its upper relative density among odds is at most (π/2−log 2)/3). For the proof put u=4Y+2. Every balanced address for fixed Y lies in one of [u·2^k,(u+1)·2^k), and F(X,Y)≥3uX. Through X≤L, the union of these address intervals contains at most 2(L+1)/(u+1) integers: the maximal ratio of count to prefix length is at the right endpoint of an occupied interval, where the count is 2^(k+1)−1 and the prefix length is (u+1)2^k. During an interval count grows at slope one and between intervals it stays fixed. Take L=N/(3u) and sum over u=2,6,10,… up to √(N/3). The total error is O(log N) if using the displayed +1. The leading sum is
```
(2/3) Σ_(Y≥0) 1/((4Y+2)(4Y+3))
 = (1/6) ∫_0^1 4t/((1+t)(1+t²)) dt
 = (π/2−log 2)/6.
```
For clarity the sum identity follows directly by writing 1/((4Y+2)(4Y+3)) as ∫_0^1 t^(4Y+1)(1−t) dt. This is an upper bound even on raw addresses, before collisions.

## Exact dyadic-phase law for raw addresses

Write A_u(s) for the area in the unit square where (u+x)(u+z)≤s. This is the product CDF of two independent uniforms on [u,u+1]. Explicitly A_u(s)=0 below u², 1 at and above (u+1)², and in between
```
a = min(u+1,s/(u+1)),  b = min(u+1,s/u);
A_u(s) = (a−u) + s log(b/a) − u(b−a).
```
In that formula clip a below at u. Let M(N) count all balanced addresses with F≤N *with repetitions of a height counted*. If t=N/2^floor(log₂ N), then
```
M(N)/N = Φ(t) + O(log N/√N),
Φ(t) = (1/t) Σ_(u=2,6,10,…) Σ_(j∈Z) 2^j A_u(t/(3·2^j)).
```
Here Φ(2t)=Φ(t) by shifting j. This resolves the raw-address phase, not how many of these addresses give distinct heights in the overlap regime.

Proof. Use x=d/2^k and y=rev_k(d)/2^k. Unrolling the binary recurrence for p gives a sum over zero bits of X, each contributing floor(X/2^(i+1)) and its parity. For i<k the floor and parity can jointly be replaced by X/2^(i+1) at cost ≤1 per bit. Their zero-bit weighted sum is 1−2^(−k)−y. The remaining terms are exactly p(u). Since 0≤p(n)≤n by induction (p even), and the outer Y terms are O(u), the physical statistic satisfies
```
F/(3·2^k) = (u+x)(u+1−y) + O((u+k)/2^k).
```
The pairs (x,y) put exactly one point in each dyadic rectangle of widths 2^(−floor(k/2)) and 2^(−ceil(k/2)): the top digits of d and the top digits of its reversal read disjoint bit sets. On each such rectangle the product varies by O(u·2^(−k/2)). Also an interval of length ε in the product variable has area ≤ε/u, by conditioning on the first factor (the other varies uniformly over an interval of length at least u). These two facts and the approximation show that the conditional fraction of balanced addresses at (u,k) below N is A_u(N/(3·2^k))+O(2^(−k/2)), uniformly in u and the cutoff. For both exact and ideal counts only 3u²2^k≤N contributes. Hence the total integer error, summing the geometric series in k and then the reciprocal sum in u, is O(√N log N). Extending the ideal sum to negative k costs O(√N): each fixed u contributes at most min(1,N/(3u²)) from k<0. Divide by N and shift the index to get Φ.

## Exact finite replay

```js
const N=10000000,C=new Uint8Array((N>>1)+1);
function p(n){let v=0;while(n>1){const u=n>>1;if(!(n&1))v+=u+(u&1);n=u}return v;}
function F(x,y){return (12*y+6)*x+3*(p(x)+p(y)+y)+5+2*(x&1)+(y&1);}
for(let y=0;3*(4*y+2)**2<=N;y++){
 const u=4*y+2;
 for(let a=1;3*u*u*a<=N;a*=2)
  for(let x=u*a;x<(u+1)*a&&3*u*x<=N;x++){
    const h=F(x,y);if(h<=N)C[h>>1]=1;
  }
}
let run=0,start=0,best=0,owner=0,howMany=0;
const close=()=>{if(run>best){best=run;owner=start;howMany=1;}else if(run===best)howMany++;};
for(let i=0;i<C.length;i++){
  if(C[i]){if(!run)start=2*i+1;run++;}
  else if(run){close();run=0;}
}
if(run)close();
if(best!==14||owner!==8380631||howMany!==1)throw Error([best,owner,howMany]);
const w=[[253,33,0,4],[255,12,1,1],[257,13,1,1],[8380631,1093006,0,19],[8380633,1339991,0,19],[8380635,426318,1,16],[8380637,149218,4,13],[8380639,153363,4,13],[8380641,418986,1,16],[8380643,436953,1,16],[8380645,153947,4,13],[8380647,404456,1,16],[8380649,452651,1,16],[8380651,1193749,0,19],[8380653,400160,1,16],[8380655,457511,1,16],[8380657,1189221,0,19]];
for(const [h,x,y,k] of w){
 const u=4*y+2,L=2**k;
 if(x<u*L||x>=(u+1)*L||F(x,y)!==h)throw Error(h);
}
```
