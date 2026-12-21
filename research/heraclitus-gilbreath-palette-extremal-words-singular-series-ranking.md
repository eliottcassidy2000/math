# The 256 maximal prime-gap words have 128 distinct singular-series weights

Use [Cauchy's all-wheel maximum](https://github.com/eliottcassidy2000/math/blob/5a9a385d6bceb3a1be3fde4d1c214f768840fee4/research/cauchy-gilbreath-2-10-18-all-wheel-exact-run-length.md) for the alphabet {2,10,18}: there are 256 admissible 39-gap words, and above 17 an actual run cannot be longer. Ranking the entire finite bank by the Hardy–Littlewood singular series gives **128 distinct weights**, with equality exactly for word reversal. The largest weight exceeds the smallest by the exact factor
```
32438844170206969856 / 1140477141669490625 = 28.44322168765…
```
This compares the arithmetic weights, not observed occurrence rates. Reversal pairs agree because reflecting the offset set preserves each occupied residue count.

There are 96 words of span 390 (13 copies of each gap) and 160 of span 398 (13 short, 12 middle, 14 long). Ranking does not discard the span-398 bank, but the maximum is attained by a span-390 word and its reverse. Below are representatives of the largest and smallest weights respectively:
```
10,2,10,18,2,18,18,10,2,18,10,2,10,2,18,10,2,10,18,18,2,18,10,18,2,18,10,2,10,18,2,18,10,2,10,2,10,18,2
18,2,10,2,18,10,2,10,18,2,18,18,10,2,18,10,2,10,2,18,18,10,2,10,2,18,10,18,18,2,18,10,2,10,18,2,10,18,2
```

## Exact comparison and conditional interpretation

Each word gives 40 even offsets including zero. For every p>199 they occupy 40 distinct residues: a difference divisible by an odd p would have magnitude at least 2p, greater than either observed span. The p=2 factor is common. At every prime the singular series factor is (1−ν(p)/p)/(1−1/p)^40, where ν(p) counts occupied residues. Consequently it suffices to compare exactly the integer products Π_(p≤199)(p−ν(p)); there is no truncation error or numerical division deciding the rank. The formula is the ordinary fixed-pattern singular series (see the [prime k-tuple formulation](https://arxiv.org/pdf/1208.2419#page=2)); the finite ranking is independent of the conjecture.

If the Hardy–Littlewood asymptotic holds for these 40-tuples and each admissible one-site extension, the same ranking holds for the leading constants of *consecutive* occurrences. The finitely many potential intermediate even offsets only contribute O(X/log^41 X) under that assumption, and an inadmissible extension can be prime only at exceptional bounded starts (some entry must equal the obstructing prime). Thus the conditional ratio is 28.443… even after requiring no intervening primes. This is stronger as a rate prediction than conditional occurrence from CRT and Dickson alone, but not unconditional evidence for a 39-gap example.

## Replay

Run the source code up to the first line beginning `const N=10000000`; the `words` variable already contains the complete admissible bank. Feed its decoded rows into this exact comparison:
```js
function compare(words){
const ps=Array.from({length:199},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;});
const D=new Map;
for(const word of words){
 const O=[0];for(const x of word)O.push(O.at(-1)+x);
 const V=ps.map(p=>new Set(O.map(x=>x%p)).size);
 const k=V.join();
 let d=D.get(k);if(!d){d={span:O.at(-1),V,weight:ps.reduce((z,p,j)=>z*BigInt(p-V[j]),1n),words:[]};D.set(k,d);}
 d.words.push(word);
}
const groups=[...D.values()].sort((a,b)=>(a.weight<b.weight)-(a.weight>b.weight));
return {groups,ps};
}
const {groups}=compare([...words].map(w=>w.split(",").map(Number)));
const marks=groups.map(x=>x.weight);
const gcd=(a,b)=>b?gcd(b,a%b):a;
if(groups.length!==128 || new Set(marks).size!==128 ||
   groups.some(x=>x.words.length!==2||String(x.words[0])!==String(x.words[1].slice().reverse())))
 throw Error("not exactly one reversal pair per weight");
const hi=marks[0],lo=marks.at(-1),g=gcd(hi,lo);
if(hi/g!==32438844170206969856n || lo/g!==1140477141669490625n)throw Error("ratio");
console.log(groups[0].words[0],groups.at(-1).words[0]);
```
