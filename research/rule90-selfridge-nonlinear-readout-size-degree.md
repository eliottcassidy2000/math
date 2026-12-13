# Nonlinear readout cuts Selfridge's Rule 90 ring from 1,260 cells to 52

Start with the [single-cell readout obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/1aa82af8a92bd642254f8c0e99e4a6ba80a46676) and [minimum autonomous clock](https://github.com/eliottcassidy2000/math/commit/0d7d7718078b0f9dd50a3f50e0ef64c700236609). A fixed nonlinear observer of the whole state has a different budget. It may read an output whose period properly divides the underlying orbit period. Here a readout is a fixed Boolean polynomial in the simultaneous cell bits, possibly with a constant term; no delays, external time or alterations to the Rule 90 update.

**Exact result.** The least ring size for any of the 144 valid Selfridge XOR words under *any* time-independent Boolean observer is **52**. At size 52 each requires degree **6**; at size 84 each requires degree **3**; at size 252 each requires degree **2**. At these degrees every 36-periodic binary word is available. The same periodic seed works for every word at a given size; only the observation polynomial changes. The three degree assertions are for the stated sizes, not a claim that 84 and 252 minimize ring size within their respective degree classes.

## Why one seed suffices for bounds over all seeds

For n=2^s m with m odd work in A=F₂[X]/(X^n−1), with Rule 90 the multiplication T by X+X⁻¹. After 2^s steps the zero-primary summand vanishes, because X^n−1=(X^m−1)^(2^s). On all other summands T is invertible. Hence any periodic seed has form a·T^(2^s)(1) for some a in A. Spatial convolution by a is linear and commutes with T. Precomposing any observation polynomial by it does not raise degree. Thus observation on the single **periodic impulse** T^(2^s)(1) realizes every output attainable with that degree from any periodic seed. A seed with a transient cannot evade this lower bound for eventual words.

The 2-primary part of every state period divides 2^s, since each primary block of T has nilpotence index at most 2^s over a splitting field. An exact-period-36 output therefore requires 4|n and a periodic impulse whose period is divisible by 36. For n=4,8,...,48 the impulse periods are 1,1,4,1,12,8,28,1,28,24,124,16, respectively; none works. At n=52 the period jumps to 252. Nonlinearity is not accelerating the CA or creating an exact 36-period state; it is identifying phases of a longer orbit.

## The finite readout spaces

Record the periodic impulse's bits as n time-column words of length P. Degree ≤d outputs form the binary span of the constant word and all pointwise products of at most d columns. From a basis at degree d, multiply each basis row by every coordinate column and add the resulting words by Gaussian elimination. This spans degree d+1, since a monomial is a smaller monomial times one coordinate. Intersection with the lifted 36-word space is computed by the dimension formula. The test separately enumerates the 144 valid words by OR-cover/XOR-address replay.

| Ring | Degree | Output space rank (period 252) | Rank inside the 36-word space | Valid Selfridge words |
|---:|---:|---:|---:|---:|
| 52 | 1 | 25 | 1 | 0 |
| 52 | 2 | 85 | 1 | 0 |
| 52 | 3 | 165 | 33 | 0 |
| 52 | 4 | 225 | 33 | 0 |
| 52 | 5 | 249 | 33 | 0 |
| 52 | 6 | 252 | 36 | 144 |
| 84 | 1 | 40 | 4 | 0 |
| 84 | 2 | 172 | 28 | 0 |
| 84 | 3 | 252 | 36 | 144 |
| 252 | 1 | 124 | 28 | 0 |
| 252 | 2 | 252 | 36 | 144 |

There is also a simple constructive explanation at size 252. Write t as its mod-4 and mod-9 coordinates. By the prior linear calculation, on a fixed mod-4 rail the linear 9-words are exactly those whose parities over the three triples j,j+3,j+6 (j=0,1,2) agree. Denote the resulting full 28-dimensional space by L. The word m selecting t mod 9 in {0,1,2} belongs to L. For any target w, choose u in L whose three marked bits on each rail are the respective triple parities of w; one can fill the remaining bits to make all three parities equal. Then w+m·u belongs to L. Thus **three linear taps, one AND and one final XOR** are enough at this size, using one shared fixed gate m, two target-dependent linear taps, and the same seed. This construction does not make the observer a single cell.

## Node replay

```js
function ring(n){
 const N=BigInt(n), H=(1n<<N)-1n,u=x=>(((x<<1n)&H)|(x>>(N-1n)))^((x>>1n)|((x&1n)<<(N-1n)));
 let z=1n;for(let i=0;i<(n&-n);i++)z=u(z);
 const init=z,W=[];do{W.push(z);z=u(z);if(W.length>1e4)throw Error('bound');}while(z!==init);
 const P=W.length,G=Array(n).fill(0n);for(let t=0;t<P;t++)for(let i=0;i<n;i++)if(W[t]>>BigInt(i)&1n)G[i]|=1n<<BigInt(t);
 const B=new Map();function add(w){while(w){const h=w.toString(2).length-1;if(!B.has(h)){B.set(h,w);return;}w^=B.get(h);}}
 function contained(w){while(w){const h=w.toString(2).length-1;if(!B.has(h))return false;w^=B.get(h);}return true;}
 add((1n<<BigInt(P))-1n);for(const w of G)add(w);
 const lin=B.size;
 const res=[];
 const words=[];const mods=[2,4,3,12,18,36,9],FULL=(1n<<36n)-1n;
 const marks=mods.map(m=>Array.from({length:m},(_,j)=>{let w=0n;for(let t=j;t<36;t+=m)w|=1n<<BigInt(t);return w;}));
 function gen(i,o,w){if(i===marks.length){if(o===FULL){let z=0n;for(let t=0;t<P;t+=36)z|=w<<BigInt(t);words.push(z);}return;}for(const a of marks[i])gen(i+1,o|a,w^a);}
 if(P%36===0)gen(0,0n,0n);if(P%36===0&&words.length!==144)throw Error('word census');
 const target=Array.from({length:36},(_,a)=>{let w=0n;for(let i=a;i<P;i+=36)w|=1n<<BigInt(i);return w;});
 function inter(){const old=new Map(B);for(const w of target)add(w);const d=old.size+36-B.size;B.clear();for(const [i,w] of old)B.set(i,w);return d;}
 for(let k=1;k<=7;k++){const v={k,rank:B.size,inter:inter(),valid:words.filter(contained).length};res.push(v);if(v.inter===36)break;
  const rows=[...B.values()];const prev=B.size;for(const w of rows)for(const a of G)add(w&a);if(B.size===prev)break;
 }
 return {n,P,res};
}
const A=[52,84,252].map(ring);
const target=[
 [[25,1,0],[85,1,0],[165,33,0],[225,33,0],[249,33,0],[252,36,144]],
 [[40,4,0],[172,28,0],[252,36,144]],
 [[124,28,0],[252,36,144]]
];
for(let i=0;i<A.length;i++){
 if(A[i].P!==252||JSON.stringify(A[i].res.map(x=>[x.rank,x.inter,x.valid]))!==JSON.stringify(target[i]))throw Error('span');
}
const small=Array.from({length:12},(_,i)=>ring(4*(i+1)).P);
if(small.join()!=='1,1,4,1,12,8,28,1,28,24,124,16')throw Error('small orbit');
console.log(A,small);
```

## Shifted Rule 90: 72 cells and degree three

For the shifted operator T=1+X², [the linear-observer result](https://github.com/eliottcassidy2000/math/commit/6248164995c4892db8f756c79f07fb75fa98de5e) is stronger than for ordinary Rule 90: no ring has a single-cell trace in the valid Selfridge family. Nonlinearity changes that conclusion. The minimum with any whole-state Boolean observer is **72 cells**, with exact degree **three** there for each of the 144 words. Again the observer reads a divisor (36) of the impulse's actual period (252).

Indeed when n=2^s m with m odd, near a spatial root z the difference f(X)−f(z)=(X−z)². Therefore the 2-part of a state period divides 2^max(s−1,0). Only multiples of eight could emit an exact period-36 word. The shifted periodic impulse periods at n=8,16,...,64 are 1,1,12,1,60,24,28,1; none is divisible by nine. At 72 the ranks at degrees 1,2,3 are 33,144,252, and their intersections with period-36 words have ranks 9,12,36. The valid-word counts are 0,0,144. Even and odd spatial rails are independent, and the impulse lies on only one rail; the convolution argument still proves the bounds for seeds spread over both rails.

To reproduce these checks, use the same `ring` function, changing its `u` to
```js
u=x=>x^(((x<<2n)&H)|(x>>(N-2n)));
```
and call `ring(72)`. For smaller rings use the same shifted `u` and count the orbit through its post-transient impulse; the existing periodic projection loop still suffices.
