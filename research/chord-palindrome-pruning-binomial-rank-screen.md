# Exact adjacent conflict counts without generating any addresses

Extend the [fixed-scale screen](./chord-palindrome-pruning-polynomial-fixed-scale.md) and [interval certificates](./chord-palindrome-fixed-scale-linear-component-screen.md). For pivot type (a,b) and unchanged prefix L, write z for L stripped of its first one and d for its last bit. The adjacent balanced gap is exactly
```
gap(a,b,L)=K(a,b) z+C(a,b)+2d,
K(a,b)=6 + 2^(a+2)(4^b−1) + 2^(b+3)(4^(a−1)−1).
```
The constant C is the Hamilton drop between the two generally unbalanced half-words using the fixed prefix L=10. Thus two short Horner reads at length a+b+3 supply it. Except for the one-bit prefix L=1, d equals z mod 2. The one-bit prefix has z=0 and d=1 and is checked separately.

## Sum the elementary carries before enumerating prefixes

Use the [elementary positive drop](./chord-disk-palindromic-intercept-binary-monotonicity.md) 6 floor(y/2^(r+1))+2+2d, with y the address minus its initial power of two, r the number of trailing ones, and d the final unchanged bit of that increment. A fixed-weight step changes L 0 1^a 0^b to L 1 0^(b+1) 1^(a−1). Its low coordinate ranges over [2^(a+b)−2^b, 2^(a+b)+2^(a−1)−2] before elementary increments; the unchanged prefix contributes z·2^(a+b+1).
At the pivot r=a+b once, so the term is 6z plus the pivot constant and 2d. Elsewhere r<a+b and the extra bit depends only on the low coordinate. On the left there are 2^(b−r−1) increments of type r for r=0,...,b−1, on the right 2^(a−r−2) for r=0,...,a−2. Each has z coefficient 6·2^(a+b−r), and summing gives K. In L=10 both z and d vanish, giving C.

## Exact edge counts and output-sensitive listing

For each pivot type and D>C, at prefix length p>1 first put Z=floor((D−1−C)/K). If the parity correction makes Z fail, decrement once; K≥6. Clip to width p−1=2m−a−b−2. The only admissible z are now those in [0,Z] with weight m−a−1. This population is an ordinary binomial prefix rank: for each 1 of the bound, count the remaining suffixes after choosing 0 there, then continue the equality prefix. Finally include Z if its weight fits. Reverse the branching comparisons to unrank individual edges on demand.

At fixed T and D≤T·2^(m−2), the existing cutoff bounds a+b independently of m. So O_T(m) binomial/prefix steps count every *adjacent* conflict before materializing any addresses. The count alone cannot price pruning: the third-band plateau still requires merging named endpoints, and the linear interval screen handles nonadjacent conflicts after that.

- [Prime span trit](./gilbreath-cap14-span-mod3-fiber-noisy-recovery.md) retains a different local register. Here the extra bit is literally the marked prefix parity.
- [Frobenius affine clock](./absolute-shtuka-trace-compatible-normal-basis-affine-orbits.md) is an independent way for different levels to share the same operator; this is not an arithmetic identification.
- [Chord multiplication shells](./outer-chord-multiplication-shells-and-tournament-triangles.md) count without listing all cells by periodic roots and intervals; here the counting mechanism is binomial rank.

```js
function* words(h,k,s=""){if(!h){if(!k)yield s;return}if(h>k)yield*words(h-1,k,s+"0");if(k)yield*words(h-1,k-1,s+"1");}
const rev=s=>[...s].reverse().join("");const comp=s=>s.replace(/./g,d=>1-d);
function H(s){let a=0n,r=0n,p="0";for(const c of s){if(c==="0")r+=a+BigInt(p==="1");a=2n*a+BigInt(c==="1");p=c}return r;}

const drop=(v,w)=>H(v+rev(v))-H(w+rev(w));
function cert(a,b){
 const v="0"+"1".repeat(a)+"0".repeat(b),w="1"+"0".repeat(b+1)+"1".repeat(a-1);
 const K=6n+(1n<<BigInt(a+2))*((1n<<BigInt(2*b))-1n)+(1n<<BigInt(b+3))*((1n<<BigInt(2*(a-1)))-1n);
 return [v,w,K,drop("10"+v,"10"+w)];
}
for(let a=1;a<=5;a++)for(let b=0;b<=5;b++){
 const [v,w,K,C]=cert(a,b);
 for(let p=1;p<=8;p++)for(let x=2**(p-1);x<2**p;x++){
  const L=x.toString(2),z=BigInt(x-2**(p-1)),d=BigInt(L.at(-1));
  if(drop(L+v,L+w)!==K*z+C+2n*d)throw [a,b,p,x];
 }
}
```
The replay checks prefix lengths 1 through 8 and all a=1,...,5, b=0,...,5 against ordinary palindrome scores.
