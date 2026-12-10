# Finite Collatz word sampling in a signed modular wedge

**Status: PROVED for finite prefixes and seed progressions.** This does not model a fixed long orbit as independent. It refines [the paired tiling and signed wedge](paired_tilings_multiplication_wedge_20261209/README.md) and [the half-board carry slices](hardy_tiling_rank_and_deep_wedge_period_20261210/README.md).

For a positive seed x use shortcut branches x/2 when even and (3x+1)/2 when odd. Sample uniformly from the K seeds a+Mj, 0≤j<K, with M≥1 and a≥1. Let h be the observed length, k=v₂(M), and L=2^max(h−k,0).

## Exact finite word law

If h≤k the entire word is fixed. Otherwise exactly the first k parity bits are fixed as a common prefix, and every length-h extension of it appears once in each complete L-block of j. If K=QL+r, the words meeting the first r indices have count Q+1 and all others count Q. The total variation distance to uniform on the L permitted words is exactly

    r(L−r)/(KL).

Reason: each word is one residue modulo 2^h. To see the prefix bijection, a legal length-i word with o odd steps has affine iterate (3^o x+B)/2^i. The two lifts of its seed residue to modulus 2^(i+1) then differ by 3^o at the next input, so they take opposite branches. Induction proves the bijection, and gcd(M,2^h) gives the progression period. Summing the excess mass of the r larger fibers gives total variation. The exact vanishing at K a multiple of L means a finite window cannot be summarized by its length alone; the position of the last complete period matters.

## Endpoint cosets and the second clock

Fix one observed word w, with s odd steps. Its seeds have indices j₀+Lt, and its output at time h is an arithmetic progression with step

    D_w = 3^s M / 2^min(h,k).

Indeed M L is the input step and the affine slope is 3^s/2^h on that cylinder. Modulo any endpoint modulus B≥1, the outputs visit a single coset of the multiples of gcd(D_w,B), with the exact least period P=B/gcd(D_w,B). If K_w is the number of sampled seeds for w and τ=K_w mod P, the conditional total variation from uniform on this output coset is τ(P−τ)/(K_w P) whenever K_w>0. This follows from the same complete-period argument. If an observed prefix of length m≤h is imposed first, it simply restricts the original sampling index to one progression of step 2^max(m−k,0); apply the word law to that shorter progression. The endpoint step for a fully determined w is unchanged.

There are two different reasons for irreversible projection: powers of 2 in M fix initial branch bits, while powers of 3 in D_w can shrink the odd output coset. For example take input modulus M=5 and odd endpoint modulus B=9. An empty prescribed word fixes no parity bits; at positive lengths, words with zero, one, or at least two odd steps have endpoint periods 9, 3, 1, respectively, if those cases occur. Thus odd input-sheet freedom does not entail uniform endpoint residues for each word.

## What one reflection on the wedge forgets

A folded input address may forget the sign of a mod M. Compare the two sheets of seeds with a and −a mod M, using positive representatives. Let m=min(h,k). These sheets give the same prescribed prefix of length m iff a≡−a mod 2^m, or equivalently 2^m divides 2a. Otherwise they give disjoint prefix cylinders. The criterion is immediate from the parity-prefix bijection. At odd M this fold never changes a prescribed initial bit (m=0); at even M it can hide a real prefix choice. Distinct sheets can also have the same prefix, e.g. a=2, −a=10 mod 12 at any h≥2. This assertion concerns one input-sign coordinate, not the unrelated seam or the product-sign reflection tie of a pair.

The count-versus-mass distinction is in the spirit of [the seminar's Farey cell law](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796941482600259), and the finite-prefix error keeps exactly the incomplete block, as opposed to a limit theorem with a truncation error. No assertion about long-orbit behavior follows.

## Replay

Node.js. Expected `{ progressions: 2496, endpointFibers: 140304 }`. Direct shortcut iteration and residue counts, up to h=7 and M=12.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function run(x,h){let w=0,s=0;for(let i=0;i<h;i++){let o=x%2;w|=o<<i;s+=o;x=(o?3*x+1:x)/2;}return [w,s,x];}
let progressions=0, endpointFibers=0;
for(let M=1;M<=12;M++)for(let a=1;a<=M;a++)
for(let h=0;h<=7;h++)for(const K of [1,7,29,135]){
 const L=2**h/gcd(M,2**h), words=new Map();
 for(let j=0;j<K;j++){
   const [w,s,y]=run(a+M*j,h);
   if(!words.has(w))words.set(w,{j,s,ys:[]});
   words.get(w).ys.push(y);
 }
 const r=K%L,Q=(K-r)/L;
 if(words.size!==Math.min(K,L)||[...words.values()].filter(x=>x.ys.length===Q+1).length!==r)
   throw Error(['word multiplicity',M,a,h,K]);
 for(const {j,s,ys} of words.values()){
   const D=3**s*M/gcd(M,2**h);
   for(let i=0;i<ys.length;i++)if(ys[i]!==ys[0]+D*i)throw Error('incorrect endpoint step');
   if(j>=L||ys.length!==(j<r?Q+1:Q))throw Error('incorrect first occurrence');
   for(const b of [2,3,5,8,9,12]){
     const g=gcd(D,b),p=b/g,k=ys.length;
     const counts=Array(b).fill(0);
     for(const y of ys)counts[y%b]++;
     const tail=k%p, base=(k-tail)/p;
     const expected=Array(b).fill(0);
     for(let t=0;t<p;t++)expected[(ys[0]+D*t)%b]=base+Number(t<tail);
     if(String(counts)!==String(expected))throw Error('endpoint frequencies');
     endpointFibers++;
   }
 }
 progressions++;
}
console.log({progressions,endpointFibers});
```
