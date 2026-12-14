# The centered-spike prime wheel is two arcs, with an exact amplitude density

The [actual seven-gap witness](https://github.com/eliottcassidy2000/math/blob/a3b871183a806302d125d1e09c18ae1dd7a7b4ba/research/gilbreath_actual_seven_gap_bilateral_two_toll_packet_20261214.md) has divided half-gaps (1,1,1,2,1,1,1). Its general centered version is
```
x = (1 repeated k−1 times, 1+c, 1 repeated k−1 times),
```
where k≥2 and c≥1. The prime gaps are 2m times x, with m fixed. Both edge lists have value 1 at depth zero and value c at each positive depth t≤2k−2 containing k−1 bitwise; all other entries vanish. Indeed after the first difference only 0 and c occur, and the edge is then the scaled binary Pascal stencil of the central spike. There is exactly one positive-depth charge iff k is a power of two: for d=k−1 the first further possible index is d+b with b the first bit missing from d. This lies beyond 2d exactly when d is all ones. For dyadic k the two bills are therefore (1+c)m. This uses the [one-hot toll inversion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-one-hot-toll-period-prime-test.md), but retains the literal central amplitude.

## Exact admissibility, all k and c

Before the multiplication by 2m, the prime offsets are the two intervals
```
[0,k−1] and [k+c,2k+c−1].
```
An odd prime p not dividing m is a local obstruction if and only if either
1. p≤k; or
2. k<p≤2k and p−k≤(k+c mod p)≤k.
For p>2k, there are too few occupied positions to cover all residues. For p≤k, the first block already covers them. In the remaining range the first block leaves exactly the consecutive complementary arc [k,p−1] on the residue circle. The second arc covers that entire complement iff it starts at or before k and at or after p−k (so that it reaches p−1). If it wraps, the linear high segment must still cover the whole complementary arc; the only possible low segment lies inside the first block. This proves the criterion. Primes dividing 2m see only one residue and do not obstruct.

For c=1 the second condition never occurs: if p=k+1 the second arc starts at zero, while for p≥k+2 it starts beyond k. Thus the unit-spike packet is admissible exactly when m contains every odd prime ≤k. In the two-toll subfamily (k dyadic), the sharp admissible depth is k−1 with k the largest power of two below the least missing odd prime. For m=3 this gives the seven-gap, depth-three case. That example is known on actual consecutive primes at m=3. Away from verified examples, sufficiency here is admissibility, not an unconditional existence theorem.

## Counting the amplitudes

Take m with exactly the odd prime factors ≤k and set W=prod_(k<p≤2k) p. The condition on c is independent across the primes in W. For each p the number of bad amplitudes mod p is 2k−p+1, so exactly
```
prod_(k<p≤2k) (2p−2k−1)
```
classes mod W are admissible. This formula also holds with factors for primes dividing m omitted, assuming the necessary primes ≤k do divide m.

For the pure primorial mark the logarithm of the admissible fraction is
```
−(log 2 + o(1)) k/log k.
```
Indeed the log of each factor divided by p is log((2(p−k)−1)/p). Away from p=k, the prime number theorem converts the sum to (k/log k) times the integral of log(2−2/u) on [1,2], which is −log 2. For completeness the singular end is uniformly harmless: p−k≤sqrt(k) contributes at most O(sqrt(k) log k); from sqrt(k) to δk, [Brun–Titchmarsh](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2) bounds the count with p−k≤t by O(t/log k). Partial summation then gives O(δ(1+|log δ|)k/log k); let δ tend to zero after k grows. The difference between log((2(p−k)−1)/p) and log(2−2k/p) costs only O(log k) by bounding the sum of reciprocals of positive integers.

The decay describes a **uniform amplitude class modulo W**, not a sample of maximal actual prime runs. In particular c=1 is an exact systematic survivor even when the surviving fraction is small. The old [half-speed triangular grid](ramanujan_triangular_grid_zero_seed_residual_gilbreath_20261213.md) uses a mark to give the product that generates a whole family; here the mark separates two contiguous arcs and needs the entire amplitude residue, not merely the parity of the Pascal edge. This does not prove a constraint at the anchored leading wall.

## Replay

```js
const out=(()=>{
const mod=(a,p)=>(a%p+p)%p;
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(q=>p%q);
let wheel=0,edges=0;
for(let k=2;k<=45;k++)for(let c=0;c<=150;c++){
 const S=Array.from({length:k},(_,i)=>i).concat(Array.from({length:k},(_,i)=>k+c+i));
 for(let p=3;p<=2*k+2;p++)if(prime(p)){
  const s=(k+c)%p;
  const pred=p<=k||(p<=2*k&&p-k<=s&&s<=k);
  if((new Set(S.map(v=>v%p)).size===p)!==pred)throw Error('wheel');
  wheel++;
 }
 let x=Array(2*k-1).fill(1);x[k-1]+=c;const read=[];
 while(x.length){read.push(x[0]);x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));}
 if(read.some((x,t)=>x!==(t===0?1:(t&(k-1))===k-1?c:0)))throw Error('edge');
 edges++;
}
return {wheel,edges};
})();
if(out.wheel!==88788||out.edges!==6644)throw Error('unexpected census');
```
