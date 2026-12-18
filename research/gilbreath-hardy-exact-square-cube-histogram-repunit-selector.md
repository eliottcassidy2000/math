# Exact repunit-wheel selector with two radices and all marked carries fixed

[Weil’s one-base selector](https://github.com/eliottcassidy2000/math/blob/2a5113782edfa2fc00830d4f7ad107955237a256/research/weil-hardy-littlewood-fixed-histogram-periodic-wheel-cube-and-mass.md) gives full support on repunit divisors with an exact histogram. This note combines it with the [common square/cube radix trade](https://github.com/eliottcassidy2000/math/blob/0f8e1acb3d99387e2c0ef9fdd890a57c5f17116e/research/hardy-littlewood-simultaneous-square-cube-base-histogram-crt.md): a single family hits every permitted start on the cap-42 nine-root wheel while keeping **both** digit histograms of **all sixteen** marked integers fixed.

## Two-scale selector, including at power-sized m

Let b≥2, B=b⁶ and D=(b+1)(b³−1). Keep a fixed leading prefix and a suffix absorbing every prescribed shift, and record the complete base-b² and base-b³ digit histograms before and after all shifts. Let m divide B^j−1 and set G=gcd(m,B−1), g=gcd(m,D), q=G/g. Suppose one representative B-histogram in the joint fiber has every chunk digit at least j times, with digits 1 and b occurring at least j+q−1 times. Then the joint record reaches every residue mod m allowed by its forced class mod g. There is an explicitly parametrized subfamily of q(B^j−1) distinct words with **exactly uniform** readout on that coset. This is support and a deliberately balanced subfamily, not a relative-uniformity claim for the whole fiber.

1. Reserve q−1 adjacent pairs initially holding (1,b) in increasing position order, and another j copies of every B-digit for one disjoint B-by-j slab. Put the unused chunks in fixed positions. Reordering that representative histogram before building the family does not alter any reported radix histograms.
2. Switch the first t pairs, for t=0,…,q−1, to (b³,b⁴). All the recorded histograms are unchanged. Since B=1 mod G, each switch adds D modulo G, so the t choices sweep every lift of the fixed class mod g to mod G.
3. In the disjoint slab apply the one-base selector with chunk base B: group phase i has one position i in the first row and phase i+1 mod j in all B−1 other rows. Give it one copy of every B-digit. Choose d_i for the distinguished position and place the other digits in increasing order. With t fixed the change from the all-zero distinguished choice is (1−B)B^a U, where a is the slab's offset from the units place and U=Σ d_i B^i. This coefficient generates the subgroup of step G modulo m, as B is a unit. Keeping precisely U=0,…,B^j−2 gives each residue on that mod-G coset equally often, since m/G divides B^j−1. Over all t the cosets are disjoint and equally weighted. Omitting the last all-(B−1) choice removes the spurious repeated address rather than retaining a tiny point mass.

The resource condition holds on some representative of every joint fiber of mass at least exp(−c k), for j≤(1−ε)k/B−(B−1)/D and any fixed ε>0, by Chernoff for each of the B chunk counts and a union bound. This permits selected moduli of power size in the full integer range, but says nothing about typical probability at that size. Both this assertion and the explicit selector coexist with the [repunit obstructions to pointwise mixing](https://github.com/eliottcassidy2000/math/blob/13f619c772f75e22d21c4127271648546246b512/research/hardy-littlewood-histogram-crt-nearly-exponential-range-sharp.md).

## The cap-42 Gilbreath pair at spacing 150

Use the [sharp cap-42 tied shapes](https://github.com/eliottcassidy2000/math/blob/a5b619f5ca08ee9cac8de1edead7dec7da88bc7b/research/weil-gilbreath-actual-prime-sharp-tied-gap-cap-42.md), orient both lists with first half-gap 1, and place the second start 150 ordinary units after the first. All sixteen shifts are between 0 and 294. In B=64 take j=2, m=4095, G=63, g=21 and q=3. Use a two-chunk suffix equal to 1 and leading chunk 1. The two baseline toggle pairs contribute 6 to the digit sum mod 21, the slab contributes 0, and the leading chunk and fixed suffix add 2. The forced residue is therefore 8 mod 21, exactly the common residue of the nine allowed start classes on this wheel. The selector is exactly uniform on the 195 residues in that coset.

The replay checks all nine wheel starts and compares all 32 exact histograms (sixteen sites, two bases), with carries and actual leading lengths fixed. The finite address table gives (start residue, switch count t, distinguished word U):
```
449    0  62
659    1   8
1289   1  63
1814   2   4
2024   0  37
2654   0  27
3179   1  33
3389   2  44
4019   2  34
```
This keeps both formal absolute-difference tapes and their apices, since the shifts never change. It does **not** make the sixteen sites prime or force every interloper composite. The earlier actual cap-42 pair has a different start separation. The [short-order deletion result](https://github.com/eliottcassidy2000/math/blob/84a61e7675ade89b1befbe8a19ffae57e8790010/research/hardy-littlewood-delete-short-order-mersenne-radices.md) also explains why this kind of repunit-period family is not the missing Hardy–Littlewood prime-weighted main term.

## Archive draws

- [April A000568 vectorized CRT](https://github.com/eliottcassidy2000/math/blob/4c088de5b50f9aa5d5fe1415eb932acdd4030cc5/04-computation/a000568_vectorized_crt.c) uses the same partition work for all CRT reads. Here a shared digit word has to serve every marked read, but Burnside residues do not supply actual prime hits.
- [August factorial carry-face resets](https://github.com/eliottcassidy2000/math/blob/883162e758f4d3cc3b6db7f929ade78574362380/01-canon/theorems/THM-3467-factorial-seven-exit-newton-barcode-extension-after-r2498.md) motivated checking the carry boundary before treating the upper digit data as unchanged. Here a frozen suffix, not the factorial recursion, proves that condition.
- [October Fibonacci digital-root half-period check](https://github.com/eliottcassidy2000/math/blob/f38a9fb64a372a0340dfac241c3d1d4b951f5ac7/05-knowledge/results/preprint_connections_checks_20261017.out) separates a phase rotation from its residue output. Here the coarse phase switch moves mod G, and the short-period selector stays in one G-coset.
- [The residue-tree precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) supplies the reason to retain the lifted residue class as a named intermediate, not merely combine two image sizes.

## Exact replay

```js
const B=64n,j=2,m=B**2n-1n;
const A=[0,1,21,27,34,40,60,72], C=[0,1,22,25,36,39,60,72];
const H=[...A.map(x=>2*x),...C.map(x=>150+2*x)];
const wheel=Array.from({length:Number(m)},(_,x)=>x).filter(x=>[3,5,7,13].every(p=>H.every(h=>(x+h)%p!==0)));
const byResidue=new Map(), hist=(n,b)=>{const H=new Array(Number(b)).fill(0);while(n){H[Number(n%b)]++;n/=b;}return H.join(",");};
for(let u=0;u<3;u++)for(let x=0;x<Number(m);x++){
 const chunks=[1,0];
 for(let i=0;i<2;i++)chunks.push(...(i<u?[8,16]:[1,2]));
 const S=new Array(128).fill(0);
 for(let i=0;i<2;i++){
   const d=(x>>(6*i))&63;S[i]=d;
   for(let r=0,t=1;r<64;r++)if(r!==d)S[2*t+++(i+1)%2]=r;
 }
 chunks.push(...S,1);
 const N=chunks.reduceRight((n,z)=>n*B+BigInt(z),0n);
 const k=Number(N%m),cell=byResidue.get(k)??{count:0,N,u,x};cell.count++;byResidue.set(k,cell);
}
const U=[...byResidue.keys()].sort((a,b)=>a-b);
if(U.length!==195||U.some(x=>x%21!==8))throw Error("coset");
const F=[...byResidue.values()].map(x=>x.count);
if(F.some(n=>n!==63))throw Error("mass");
const words=wheel.map(w=>byResidue.get(w));if(words.some(x=>!x))throw Error("wheel miss");
for(const t of H)for(const b of [4n,8n])
 if(new Set(words.map(({N})=>hist(N+BigInt(t),b))).size!==1)throw Error("named hist");
if(H.some(z=>z+1>=4096))throw Error("carry");
console.log(JSON.stringify({wheel,labels:wheel.map((w,i)=>[w,words[i].u,words[i].x]),histograms:H.length*2}));
```
