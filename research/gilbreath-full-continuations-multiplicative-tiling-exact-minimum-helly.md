# Full Pascal continuations: an exact multiplicative tiling and Helly count

**Proved in a fixed-ratio wheel model.** Fix the width-eight prefix A–F with C=K=S, letters 1 and 5. Use only full third blocks, with free letters and a first hit at both original and second seams. At prime **3617**, the minimum number of branches that can fill the wheel is **451**. An achieving family is inclusion-minimal, and after a unit rescaling every proper subfamily is jointly admissible at every prime. This prices the *minimum size* of an obstruction, not the largest possible minimal obstruction, the largest gap, or consecutive-prime realization.

This sharpens the elementary lower bound ceil((p−17)/8)=450 from the [unbounded-arity shared-prefix construction](https://github.com/eliottcassidy2000/math/blob/11dfe4b6aeced8ea35a555aa57e083c61494f49a/research/gilbreath-width8-shared-prefix-four-way-and-unbounded-wheel-helly.md). It is complementary to the alternating private-hole construction, which aims for *large* irredundant families.

## The wheel as a multiplicative tiling

Recenter at the last prefix address and divide by S, a unit at the distinguished prime. The prefix addresses are zero and
```
−60,−58,−57,−55,−54,−52,−51,−49,−48,−42,−36,−30,−24,−18,−12,−6.
```
A full continuation of normalized step g contributes the tile g·{1,2,…,8}. Every g is attainable by CRT on the letter: impose letter 2 mod 3 for the full phase, letter g−1 mod p for the step, and increase it until the next first hit is strict. Taking a scale divisible by all primes up to the total address count other than p and 3 collapses the other wheels. At 3 all branches share the same permitted origin as the prefix. Scale does not affect the distinguished wheel up to a unit.

When p>480, a tile lying entirely inside the nonzero prefix is necessarily −6·{1,…,8}: its step is one of the negative representatives above; the eighth step cannot wrap and forces its magnitude to be at most 7. The only available such step is −6. Conversely that tile is contained. If {1,…,8} tiles the nonzero wheel by multiplicative translates, multiply a tiling by a unit to include this tile, then drop it. The surviving (p−1)/8−1 branches are indispensable: each has a private address outside the prefix and different tiles are disjoint.

For a lower bound put n=(p−1)/8. Exactly n−2 steps would have to tile the remaining p−17 positions with no repeat and no hit in the prefix. At any nontrivial multiplicative character χ whose sum over {1,…,8} is zero, such a complementary tiling forces the sum of χ over the 16 nonzero prefix addresses to be zero too. This is just multiplication of character sums. Thus a mismatched character raises the lower bound from n−2 to n−1, matching the construction.

At p=3617, the eight small integers are distinct in the quotient of order eight (their discrete logs occupy all residues mod 8). Take the branch steps in the coset −6 times the kernel of the eighth-order quotient and drop step −6. The quadratic character sums to zero over {1,…,8}, but the prefix has seven squares and nine nonsquares, giving −2. Hence 450 is impossible and 451 is sharp.

## Exact tiling criterion for other primes

Let p−1=2^h q with q odd, h≥3. Write E for the eight discrete logs relative to a generator. Call j a vanishing level if the discrete log counts in each opposite residue pair mod 2^j are equal. This is equivalent to divisibility of the log mask polynomial by Φ_(2^j), using Φ_(2^j)(X)=1+X^(2^(j−1)). Then the small integers tile the full nonzero wheel **iff there are exactly three vanishing levels**.

For necessity, if E and the step log mask B tile, at each of the h levels at least one mask vanishes (apply a character of that order). Each distinct vanishing level contributes a factor 2 to a mask cardinality by evaluating the corresponding monic cyclotomic factors at 1. Since the cardinalities are 8 and 2^(h−3)q, respectively, E needs exactly three levels. For sufficiency, on the dyadic quotient choose a step mask whose digits vary independently in the positions j−1 *complementary* to the three vanishing levels. Its own character sum vanishes at each complementary level. The two masks therefore convolve to a constant, which is one by their cardinalities. Lift the step mask to its full inverse image under the dyadic quotient of the multiplicative group. This gives a genuine tiling even if the three levels are not consecutive.

Below one million, 190 primes have the tiling property, including 17 where the large-prime prefix separation is not used. Among the remaining primes the dyadic character obstruction gives the exact minimum n−1 for **187**; the two exceptions to that diagnostic are **388793 and 855713**. No claim is made here about whether n−2 is possible at those two primes.

```js
function modpow(x,n,p){let r=1;while(n){if(n%2)r=r*x%p;x=x*x%p;n=Math.floor(n/2);}return r;}
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1;}
function data(p){
 let h=0,q=p-1;while(q%2===0){h++;q/=2;}if(h<3)return null;
 let g;for(g=2;modpow(g,(p-1)/2,p)!==p-1;g++);
 const root=modpow(g,q,p),D=new Map;let w=1;
 for(let i=0;i<(1<<h);i++){D.set(w,i);w=w*root%p;}
 const e=Array.from({length:8},(_,i)=>D.get(modpow(i+1,q,p)));
 const lev=[];
 for(let j=1;j<=h;j++){
  const m=1<<j,c=new Map;
  for(const x of e){const k=x%m;c.set(k,(c.get(k)??0)+1);}
  if([...c].every(([k,v])=>v===c.get(k^(m>>1))))lev.push(j);
 }
 return {p,e,h,lev};
}
const offs=[-60,-58,-57,-55,-54,-52,-51,-49,-48,-42,-36,-30,-24,-18,-12,-6];
const count=[0,0,0], compatible=[];
let first=null;
for(let p=17;p<1000000;p+=8)if(prime(p)){
 const T=data(p);if(T.lev.length!==3)continue;
 count[0]++;if(p<=480)continue;first??=p;
 const k=(p-1)/8;
 let g=2;while(modpow(g,(p-1)/2,p)!==p-1)g++;
 const odd=(p-1)/(1<<T.h),root=modpow(g,odd,p),D=new Map;
 let w=1;for(let j=0;j<(1<<T.h);j++){D.set(w,j);w=w*root%p;}
 const ex=offs.map(x=>D.get(modpow(p+x,odd,p)));
 if(T.lev.some(j=>{
   const m=1<<j,S=new Map;
   for(const x of ex){const y=x%m;S.set(y,(S.get(y)??0)+1);}
   return [...S].some(([y,v])=>v!==S.get(y^(m>>1)));
 }))count[1]++;
 else{count[2]++;compatible.push(p);}
}
if(String(count)!=='190,187,2'||String(compatible)!=='388793,855713'||first!==3617)throw Error([count,compatible,first]);
{
 const p=3617,n=452,covered=new Uint8Array(p);
 let kept=0,dropped=0;
 for(let s=1;s<p;s++)if(modpow(s,n,p)===1){
   const g=(p-6)*s%p,T=Array.from({length:8},(_,i)=>((i+1)*g)%p);
   if(T.some(x=>covered[x]++))throw Error('overlap');
   if(T.every(x=>offs.includes(x-p)))dropped++;else kept++;
 }
 if(kept!==451||dropped!==1||covered.slice(1).some(x=>x!==1))throw Error('partition');
 if(offs.filter(x=>modpow(p+x,(p-1)/2,p)===1).length!==7)throw Error('prefix sum');
}
```

## Addendum: the two remaining primes are also exact

The same character-sum obstruction works after reducing the would-be exact-cover identity to an **auxiliary finite field**. For a nontrivial homomorphism χ:F_p*→F_ℓ*, the sum of χ over all nonzero residues is zero in F_ℓ. So a vanishing tile sum and nonvanishing prefix sum rule out the n−2 partition exactly as before. The characteristic need not be p.

| p | primitive residue in F_p | auxiliary field | image of primitive residue | tile sum | prefix sum | exact minimum |
|---:|---:|---:|---:|---:|---:|---:|
| 388793 | 3 | F₄₇ | 43 | 0 | 27 | 48,598 |
| 855713 | 3 | F₈₉ | 21 | 0 | 19 | 106,963 |

In each row the image raised to p−1 is one and the image itself is nontrivial. The two finite-field characters distinguish the prefix even though the dyadic complex character tests do not. Thus **all 189 tiling primes in the scan above 480** now have the same exact formula (p−1)/8−1 for the equal-ratio prefix.

The following replay reuses `modpow`, `prime`, and `offs` from above:
```js
for (const [p,ell,z,qidx] of [[388793,47,43,27],[855713,89,21,19]]) {
 if(!prime(p)||!prime(ell)||z===1||modpow(z,p-1,ell)!==1)throw Error('character');
 const I=new Int32Array(p).fill(-1);let x=1,w=1;
 for(let j=0;j<p-1;j++){
  if(I[x]!==-1)throw Error('generator');
  I[x]=w;x=3*x%p;w=z*w%ell;
 }
 let a=0,b=0;
 for(let j=1;j<=8;j++)a+=I[j];
 for(const v of offs)b+=I[p+v];
 if(a%ell||b%ell!==qidx)throw Error('sums');
}
```

## Addendum: the disjoint minimum at 3617 is unique on the wheel

Keep the equal filler/scale prefix. Among families of **451 disjoint full tiles** covering the prefix holes, exactly one set of normalized steps works: the coset −6·ker(χ₈) with step −6 deleted. This is uniqueness of residues, not of positive integer lifts. It does not address whether an overlapping 451-tile cover can be different.

Indeed a disjoint family leaves eight nonzero residues uncovered, all inside the prefix. As each tile has one point in each eighth-power coset, the eight leftover residues must form a transversal of the prefix's coset buckets. There are 96 possibilities. An extra power sum in the distinguished field, at exponent **2595**, vanishes on the basic tile {1,…,8}. It therefore vanishes on the leftover transversal if the complement is tiled. Among all 96 possibilities the only one with this power sum zero is −6·{1,…,8}. Adding it completes the tiling of the nonzero wheel.

To classify the completed tilings, take logarithms relative to the generator 3. The exponent mask of the basic tile is
```
0, 18, 1, 36, 2085, 19, 2055, 54.
```
At dyadic orders its only vanishing levels are 1,2,3, as in the earlier replay. At every order divisible by 113 there is no vanishing: the eight exponents are distinct modulo 113. Write a character of such order as its 113-part times its 2-power part. The 113-part has minimal polynomial 1+X+⋯+X^112 over the 2-power cyclotomic field (the extension degree is 112 by multiplying coprime cyclotomic degrees). The sum has only eight nonzero coefficients on distinct powers, so cannot vanish. Since 3616=32·113, these exhaust all characters. The Fourier transform of any perfect step tiling is therefore supported on characters of order dividing 8. Its indicator is constant by log residue mod 8, and its size forces exactly one coset. The tile −6·{1,…,8} fixes which coset.

For the resulting unique disjoint minimum, the prefix absorbs one complete tile and one mark from each of eight other tiles. Thus the private-group sizes are **443 groups of eight and eight groups of seven**, for this ratio. The small replay uses the already-defined `modpow` and `offs`.
```js
{
 const p=3617,N=p-1,L=new Int32Array(p).fill(-1);
 for(let j=0,x=1;j<N;j++,x=3*x%p){if(L[x]!==-1)throw Error('generator');L[x]=j;}
 const E=Array.from({length:8},(_,i)=>L[i+1]);
 if(String(E)!=='0,18,1,36,2085,19,2055,54'||new Set(E.map(x=>x%113)).size!==8)throw Error('log mask');
 const B=Array.from({length:8},()=>[]),f=x=>modpow((x+p)%p,2595,p);
 for(const x of offs)B[L[x+p]%8].push(x);
 if(Array.from({length:8},(_,i)=>f(i+1)).reduce((a,b)=>a+b,0)%p)throw Error('tile power');
 const wins=[];let n=0;
 function walk(i,S,h){
  if(i===8){n++;if(h%p===0)wins.push(S.slice().sort((a,b)=>a-b));return;}
  for(const x of B[i])walk(i+1,S.concat(x),h+f(x));
 }
 walk(0,[],0);
 if(n!==96||JSON.stringify(wins)!=='[[-48,-42,-36,-30,-24,-18,-12,-6]]')throw Error([n,wins]);
 let hist=Array(9).fill(0);const start=L[p-6]%8;
 for(let j=start;j<N;j+=8)
  hist[8-offs.filter(x=>E.includes((L[p+x]-j+N)%N)).length]++;
 if(hist[0]!==1||hist[7]!==8||hist[8]!==443)throw Error(hist);
}
```
