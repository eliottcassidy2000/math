# An exact cap front in the binary-tail scan

The [linear reserve theorem](https://github.com/eliottcassidy2000/math/blob/bda5b795780084f20e66e0c79316de1bf2ba3eab/research/gilbreath-linear-binary-reserve-sharp-dyadic-and-cap-three.md) counts old binary ones independently of placement. With their positions supplied there is a stronger exact one-layer law. In the same arbitrary incoming-vector model, use cap G≥2, horizon k, and read a binary word b₁,…,b_L. For each lane i≤k:
```
Some permitted incoming vector can end with height G in lane i
iff all b_t with t≤L−i+1 are zero.
```
An empty quantifier is allowed. Thus after the first 1, *every further sweep*, including a zero sweep, moves the forbidden-top-height front one lane farther right. Exactly k sweeps including the first 1 suffice and are necessary to lower the full vector cap by at least one, uniformly over all incoming vectors and all subsequent bits.

## Proof and matching lower witness

Use the source's invertible binary Pascal address: the L old binary symbols are the successive rightmost differences of one binary prefix u, and the final scan vector is Δ^L(u concatenated with v). The cone for output lane i starts at coordinate i−1 of this concatenation and ends at the incoming cell v_i. If i≤L, the binary part of its base is the rightmost L−i+1 cells of u. If i>L there is no binary part. All the cells in that part are zero iff the corresponding first L−i+1 symbols b_t are zero, by the invertible triangular map on that suffix of u.

If any of those cells is 1, the apex-G lemma forbids output G: the whole raw cone would have to be in {0,G}. In the other direction, choose v_i=G with every other incoming coordinate zero. Inside this cone the only nonzero entry is at the rightmost endpoint, and taking absolute differences preserves its height right to the apex. This establishes necessity without a parity-only surrogate. At G=2 the terminal *leading* triangle is safe after any single 1, as in the source; if there is no 1 an incoming v_1=2 stays 2, so that terminal criterion is also exact.

## A position-sensitive multi-layer certificate

Scan greedily: take the first available 1, consume k sites including it, lower the cap by one, and restart after those k sites. Do this G−2 times and require a further 1 afterward. Then all k terminal leading values are at most one. When only the number of ones is known, (G−2)k+1 still guarantees success. When their positions are known, the word (1 0^(k−1))^(G−2) 1 already certifies with only G−1 ones. The greedy rule is optimal among disjoint length-k trigger intervals, since using the earliest trigger leaves the largest remaining suffix. This is **not** a claim that the greedy certificate is the optimal full safety test for arbitrary words.

A prime-side bound can therefore target a sequence of separated markers, not only total binary mass. Sustaining such markers as the actual edge changes is unproved. This is a uniform finite tail theorem, not an infinite renewal argument.

## Small replay

```js
for(let G=2;G<=4;G++)for(let k=1;k<=4;k++){
 const n=(G+1)**k;
 for(let L=0;L<=7;L++)for(let w=0;w<1<<L;w++){
  const b=Array.from({length:L},(_,t)=>(w>>t)&1), reach=Array(k).fill(false);
  for(let x=0;x<n;x++){
   let v=Array.from({length:k},(_,i)=>Math.floor(x/(G+1)**i)%(G+1));
   for(const bit of b)v=v.map((a,i)=>Math.abs(a-(i?v[i-1]:bit)));
   v.forEach((a,i)=>{if(a===G)reach[i]=true;});
  }
  for(let i=0;i<k;i++)
   if(reach[i]!==!b.slice(0,Math.max(0,L-i)).some(Boolean))throw Error('cap front');
 }
}
```
