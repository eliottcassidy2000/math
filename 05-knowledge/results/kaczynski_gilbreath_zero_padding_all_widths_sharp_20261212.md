# The exact worst-case zero padding at every guarded tape width

[Euler's zero-only continuation](./euler_gilbreath_zero_padding_lossless_tape_20261212.md) proves lossless decoding by n padding steps and finds sharp families on both sides. The remaining odd widths all admit a common construction. The exact least worst-case maximum padding is
```
n=1,2: 0
n=3: 3
n=4: 2
n=2^d (d≥3), or n=2^d+1 (d≥2): n−1
every other n: n.
```
Here the original marked observation includes every possible spike height and each allowed zero-only continuation up to the specified maximum. The claim is in the binary guarded tape model, not in the physical prime-gap array.

## The one remaining bit is a Pascal fixed vector

For maximal padding n−1, the only possible nonzero tape difference is the vector delta with support
```
D={i : (n−1−i) & (n−1) = 0},
```
and its Pascal output on the original n sites is again delta. This is Euler's shifted-binomial calculation: the unique difference polynomial vanishing at n,...,2n−2 is binom(r−n,n−1); both its input coefficients and its first n values have this support by negative binomials and Lucas. Thus two masks b,b XOR delta with legal guards agree up to padding n−1 iff the Pascal output of b has half its entries equal to one on D.

The cited result already supplies all even widths and the odd widths 2^d+1 for d≥2. For completeness below is one construction for **all other odd widths**, together with n=3.

## The missing odd cases: the same low correction works on every block

For odd n≥3, write n−1=L m with L the largest dividing power of two and m odd. The support D is a union of L-site intervals
```
I_h={Lh+1,...,L(h+1)},  h=m−1−u,
where u runs over submasks of the complement of m within its binary width.
```
Indeed the lower log_2 L digits of n−1 are zero and may all be subtracted independently; the higher subtractions are exactly u. Each h is even because m is odd and u is even. Thus the intervals are separated by at least L untouched sites. The least h is 2[m−2^floor(log_2 m)]. If m>1 it is at least 2, so the first possible active interval is separated from every site below L.

Start with b having ones at every odd site of D; its partner takes every even site of D. To see the Pascal output on each interval, use an interior row Lh+t with 1≤t<L. For delta itself, contributions from the terminal site L(h'+1) of another interval vanish: h'+1 is odd and cannot be a submask of even h. Among the interior sites of interval h' whose upper address is contained in h, the nonzero low submasks of t number 2^wt(t)−1, odd. Hence the Pascal output of delta at Lh+t equals the parity of the number of interval starts h' that are submasks of h. But P delta=delta, so that parity is **one for every interval**. With b restricted to odd sites, the count of low odd submasks of t is odd only at t=1. Terminal rows cannot see any odd low bits. Therefore the original Pascal output of b has exactly one one per D-interval, at its low position 1, even when there are many intervals.

For L=2 this is balanced, including n=3. For m>1 use the same common low bits as in the previous single-interval construction:
- If L=4, add a 1 at address L−1 in both tapes. It contributes one extra one at t=3 in every D-interval.
- If L≥8, add ones at L/2 and L−1 in both tapes. They give ones at low positions L/2,...,L−2, precisely L/2−1 per interval, without touching low position 1 or the terminal row.

Those common bits are mutually separated and below L, away from all D intervals since the least h is at least 2. Both tapes are guarded, and each D-interval now has exactly L/2 output ones. This yields the necessary last-zero witness for every such odd width. When m=1 and L≥4 the sole interval starts at 1, and those common low corrections are unavailable; this is exactly Euler's already excluded odd family.

## Verification at the small widths

The minimums for n=1,2,4 are 0,0,2 by the following tiny check. It also checks the classification through width 16 by direct enumeration (the proof above has no cutoff):
```js
function minPad(n){
 const W=[];
 for(let b=0;b<1<<n;b++) if(!(b&(b>>1))){
  const f=Array.from({length:2*n},(_,r)=>{
   let y=0;for(let j=0;j<n;j++)if((r&j)===j)y^=b>>j&1;
   return y;
  });
  W.push([f.slice(0,n).reduce((s,x)=>s+x,0),f.slice(n)]);
 }
 for(let t=0;t<=n;t++)
  if(new Set(W.map(([w,f])=>[w,...f.slice(0,t)].join())).size===W.length)return t;
}
if(Array.from({length:16},(_,j)=>minPad(j+1)).join()!=='0,0,3,2,4,6,7,7,8,10,11,12,13,14,15,15')
 throw Error('guarded padding');
```

This is the same issue as in the [Zeckendorf signed block seam](./kaczynski_zeckendorf_fibonacci_correlation_lucas_seams_20261212.md): one terminal mark can be replicated on all compatible blocks, but only after retaining the block-start parity. The [balanced carry factorization](./kaczynski_gilbreath_height_five_pascal_sixteen_state_seam_20261212.md) and [literal machine readout](https://github.com/eliottcassidy2000/math/commit/7f6987db0cc31f79d603cfa58488a23d3e5c4b75) offer separate ways to interpret the same finite control.

## Exact number of distinct reports at the penultimate depth

Any ambiguity at padding n−1 has size exactly two, the pair b,b XOR delta. Thus the number of reports is F_(n+2) minus the number of such invisible pairs. For **even n** the count has a closed formula. All D sites are odd and independent. The common outside word can place ones on any independent set of the path obtained by deleting D and its neighbors. If the remaining intervals have lengths a_i, these choices number prod F_(a_i+2). For every common outside choice the restriction of P to D is unit lower triangular, so the outputs on D can be given arbitrary values. Exactly binom(|D|,|D|/2) choices have balanced weight if |D| is even, and none if it is odd. Divide by two for unordered pairs. For example at n=18 there are 105 invisible pairs.

For **odd n** fix a legal common outside word, avoiding neighbors of D, and use the all-odd basis orientation on the D intervals. Let w_h be its output weight on interval I_h, including the common word. Flipping the entire input interval I_(h') acts on the output interval I_h by complementing it iff h' is a bit-submask of h. The even-start/odd-terminal calculation gives the same indicator on terminal rows too: (h'+1) is a submask of (h+1) iff h' is a submask of h. This block matrix is unit lower triangular, so arbitrary output interval flips are independently selectable. The exact even-weight count for this outside word is one half the coefficient of T^(|D|/2) in prod_h(T^w_h+T^(L−w_h)). Sum over the legal common outside words. In particular the balanced low-pattern witness in the proof supplies a whole full Boolean cube of invisible pairs, not just one pair.

At width 27 there are exactly 13,205 invisible pairs and 501,024 distinct penultimate reports. Here is an independent finite check of that count, directly on the four measured positions D, never storing an entire tape:
```js
const n=27,J=Array.from({length:n},(_,i)=>i).filter(i=>((n-1-i)&(n-1))===0);
const D=new Set(J),col=i=>J.reduce((s,j,k)=>s|(((i&j)===i?1:0)<<k),0);
let B=new Map([[0,1]]);
for(let i=0;i<n;i++){
 const C=new Map;
 for(const [u,w] of B)for(let b=0;b<=1;b++){
  const old=u&1;
  if(b&&old)continue;
  if(b&&!D.has(i)&&(D.has(i-1)||D.has(i+1)))continue;
  if(i&&D.has(i)&&D.has(i-1)&&old===b)continue;
  const v=(((u>>1)^(b?col(i):0))<<1)|b;
  C.set(v,(C.get(v)??0)+w);
 }
 B=C;
}
const wt=x=>x.toString(2).replace(/0/g,'').length;
if([...B].reduce((s,[u,w])=>s+(2*wt(u>>1)===J.length?w:0),0)!==26410)
 throw Error('penultimate collision count');
```
