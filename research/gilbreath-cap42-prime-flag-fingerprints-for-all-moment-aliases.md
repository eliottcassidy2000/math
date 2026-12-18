# Three primes and seven named shifts fingerprint every cap-42 moment alias

For the [113 colored-first-moment aliases](https://github.com/eliottcassidy2000/math/blob/f21398c69d3248e934aacd78d64b5bf5cdb5b69f/research/gilbreath-cap42-rectangle-path-distances-and-mixed-octal-defect.md) in the fixed 576-word profile, a prime p reads the set of the sixteen offsets where p is a proper divisor of the marked integer. We seek to **distinguish** each pair by its prime masks, not to veto both words, and not to rule out coverage of all nine residue addresses.

Exactly **three** prime names are necessary, even without a ceiling. The least usable ceiling is **17**, with the unique triple {11,13,17}. With that bank the exact minimum is **seven common named shifts**, achieved by exactly two sets:
```
{0,2,54,150,152,228,270}
{0,2,54,150,152,270,294}.
```
Thus fixing all same-base histogram and colored first-moment reads still leaves prime-mask information that needs its own names.

The best two-prime banks distinguish 112 of 113 aliases. Exactly {17,23} and {23,43} attain that bound; they miss (25819383227,25920021947) and (60184495547,60448478651), respectively. In the uncapped factor inventory 3,689 labels distinguish at least one pair, and the strongest single label, 23, distinguishes only 103. Consequently an optimal pair could not involve a label distinguishing fewer than nine pairs: such a union would have size at most 111. This justifies the bounded pair-count cutoff without imposing a prime ceiling.

## Wheel explanation and surviving pairs

Primes 2,3,7 are intrinsically blind here. The fixed low chunk locks parity; exact colored base-four counts and first moments give divisibility of the difference by (4−1)^2; the exact octal digit count vector gives divisibility by 8−1. Exact start residues imply identical marked flags at these three primes. Prime 5 does distinguish 36 pairs in the full pre-wheel profile. The pooled counts for the first four live primes 5,11,13,17 are 36,106,111,113.

Already prime 11 distinguishes **all three** aliases that pass the original wheel on both ends. The corresponding masks are
```
31141365179 → 31272969659   {54,120} → {80}
32080659899 → 32111625659   {42,152} → {228,294}
43070064059 → 46441461179   {0}      → {228,294}.
```
The first rectangle nevertheless preserves prime 17 exactly, including flags {42,144}; its steps include 4, the order of 4 mod 17, so its jump is divisible by 17. This is one genuine preserved later prime mark, as distinct from two starts merely having no veto. For the third pair [both locked paths](https://github.com/eliottcassidy2000/math/blob/f9921cee98ebd69d9145c6734c3171b2e0f93c38/research/gilbreath-cap42-rectangle-paths-with-wheel-residue-gates.md) have different intermediate prime-11 masks.

## Exact replay

Use the 576-vector full from the [profile census](https://github.com/eliottcassidy2000/math/blob/b1874f75f2f459c6e23a481f475b0fdfa5c12b49/research/riemann-gilbreath-six-chunk-full-profile-prime-veto.md). Use the List G of moment fibers from the [rectangle census](https://github.com/eliottcassidy2000/math/blob/f21398c69d3248e934aacd78d64b5bf5cdb5b69f/research/gilbreath-cap42-rectangle-path-distances-and-mixed-octal-defect.md) and the sieve list P and shifts H from the [factor replay](https://github.com/eliottcassidy2000/math/blob/95d58782c67202496b5c99b970cc872dd80d0f75/research/gilbreath-six-chunk-veto-global-prime-and-shore-minima.md). In this block G maps each signature to its list of words, and P contains the primes through 262144.
```js
const A=[];for(const L of G.values())for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)A.push([L[i],L[j]]);
const U=(1n<<BigInt(A.length))-1n,S=new Map();
for(const n of new Set(A.flat())){
 const map=new Map();
 for(let j=0;j<H.length;j++){
  let x=n+H[j];
  for(const p of P){if(p*p>x)break;if(x%p)continue;map.set(p,(map.get(p)||0)|(1<<j));do{x/=p;}while(x%p===0);}
  if(x>1&&x<n+H[j])map.set(x,(map.get(x)||0)|(1<<j));
 }
 S.set(n,map);
}
const M=new Map();for(const [i,[n,m]] of A.entries()){
 const a=S.get(n),b=S.get(m);for(const p of new Set([...a.keys(),...b.keys()]))
   if((a.get(p)||0)!==(b.get(p)||0))M.set(p,(M.get(p)||0n)|(1n<<BigInt(i)));
}
const pc=x=>{let s=0;for(;x;x&=x-1n)s++;return s;};
const C=[...M].map(([p,m])=>[p,m,pc(m)]).sort((a,b)=>b[2]-a[2]||a[0]-b[0]);
let best=0,B=[];
for(let i=0;i<C.length-1;i++){if(C[i][2]+C[i+1][2]<best)break;
 for(let j=i+1;j<C.length;j++){if(C[i][2]+C[j][2]<best)break;
  const x=pc(C[i][1]|C[j][1]);if(x>best){best=x;B=[];}
  if(x===best)B.push([C[i][0],C[j][0]].sort((a,b)=>a-b));
 }}
if(best!==112||B.length!==2||M.size!==3689||C[0][2]!==103||A.length!==113)throw Error("uncapped result");
if((M.get(5)|M.get(11)|M.get(13))===U||(M.get(11)|M.get(13)|M.get(17))!==U)throw Error("least ceiling");
const labels=[5,11,13,17],choices=[];
for(const p of labels){const b=labels.filter(q=>q!==p).reduce((v,q)=>v|M.get(q),0n);if(b===U)choices.push(p);}
if(choices.join()!=='5')throw Error("unique triple");
const L=H.map(h=>A.reduce((v,[n,m],i)=>[11,13,17].some(p=>((n+h)%p===0)!==((m+h)%p===0))?v|(1n<<BigInt(i)):v,0n));
let k=17,X=[];
for(let s=1;s<65536;s++){let m=0n,t=0;for(let v=s;v;v&=v-1){m|=L[31-Math.clz32(v&-v)];t++;}if(m!==U||t>k)continue;
 if(t<k){k=t;X=[];}X.push(H.filter((_,i)=>s>>i&1));}
if(k!==7||X.length!==2)throw Error("shift count");
```
This is a finite fingerprint result; it neither proves primality nor settles the infinite Gilbreath wall.
