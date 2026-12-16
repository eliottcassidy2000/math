# At p=241 the exact maximum is 118 indispensable full continuations

This closes the [116–119 interval](gilbreath-full-wheel-sharp-half-minus-one-private-cap.md) for the width-eight alternating/full prefix, allowing its filler-to-scale ratio to vary. The maximum at this wheel is **118**, and the corresponding family can be made admissible at every other prime. The argument excludes 119 without enumerating large mark sets.

## A near-maximum bank must choose one quadratic shore

Keep the notation S, P, D_j from the upper-cap proof, and now write d_j=|D_j| and δ=240−2|S|. The unused multiplier-k bank has δ+d_k edges. The same disjoint routes, using only banks 1 and 8, give
```
δ+d₁ ≥ d₄+2d₆+2d₈,
δ+d₈ ≥ 2d₁+d₂+2d₃.
```
Add them to obtain Σ_{j∈J} d_j≤2δ, where J={1,2,3,4,6,8}. Thus |JS∩P|≤2δ. Since |Pᶜ|=|S|+δ, it follows that |JS|−|S|≤3δ.

At p=241 all six multipliers in J are quadratic residues. Their logarithms in the quadratic subgroup, to base 49, are 0,95,91,70,66,45 in Z/120. For every nonempty set X in either quadratic coset,
```
|JX|−|X| ≥ min(5,120−|X|).
```
Indeed in subgroup logs use [Kneser's addition theorem](https://arxiv.org/abs/1303.3539): if the stabilizer has order t<120, the growth is at least t times the number of noninitial cosets occupied by the six log marks. For every proper divisor t of 120 this is at least five (checked below). If the stabilizer is the whole subgroup, JX fills the whole coset.

If |S|=119, δ=2, so its two cosets together can grow by at most six. If both are nonempty, the smaller one grows by at least five; the larger one has at most 118 elements and grows by at least two. This is impossible. Thus all 119 marks would have to be in a single quadratic coset. In that case no private hole is in that same coset, because the tile has seven quadratic multipliers and all but one mark in the coset are selected. The only private multiplier is 7. But for every prefix ratio each quadratic shore already contains at least two nonzero prefix addresses, leaving at most 118 private holes on the opposite shore.

## Exact attainment and short replay

Take C/K=8 mod 241, e.g. physical C=8,K=242 before adding a common dilation. This satisfies 0<C<3K and the compatible ternary condition C≡K≠0 mod 3. The visited square residues after normalizing by K are exactly 120 and 150. Select all nonsquare marks except their two preimages under multiplication by 7. Every missing square then has exactly one owner, and all nonsquares are hit by one of their seven possible parents since only two were deleted. This yields 118 indispensable marks. CRT selects large full third letters with these marks mod 241. A common scale divisible by every other relevant prime except 3 collapses those wheels, while the unit ternary phase stays valid. Increasing the letters gives the second local first hit. The counting cap is therefore attained in the all-prime synthetic model.

```js
const p=241,J=[1,2,3,4,6,8],D=[],Q=new Set();
for(let x=1,i=0;i<120;i++,x=x*49%p){Q.add(x);if(J.includes(x))D.push(i);}
if(Q.size!==120||Q.has(7)||!Q.has(5)||D.length!==6)throw Error("cosets");
for(let t=1;t<120;t++)if(120%t===0)
 if(t*(new Set(D.map(x=>x%(120/t))).size-1)<5)throw Error("stabilizer");
function prefix(c){
 let A=[0],x=0;
 for(let t=0;t<16;t++)A.push(x=(x+c+(t<8?(t%2?0:1):5))%p);
 return [...new Set(A.map(y=>(y-x+p)%p))].filter(Boolean);
}
for(let c=0;c<p;c++)for(let side of [false,true])
 if(prefix(c).filter(x=>Q.has(x)===side).length<2)throw Error(c);
if(String(prefix(8).filter(x=>Q.has(x)))!=="120,150")throw Error("witness");
```
The result concerns synthetic wheel admissibility, not consecutive primes.
