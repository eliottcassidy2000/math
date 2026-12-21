# The first unit-scale 0001 ternary prime tape

[Shannon's unit-scale witness](https://github.com/eliottcassidy2000/math/blob/eb3247918e6498120a12ceb16c8adbe526ddac7b/research/shannon-gilbreath-all-31-actual-ternary-words-uniform-unit-scale.md) for `0001` is the **first** one. Its six primes are
```
1441274839  1441274869  1441274899  1441274929  1441274959  1441274987
```
The half-gaps are 15,15,15,15,14, with the last one changed by a single binary step from the common drift 15.

Any literal `0001` occurrence on the unit-scale carrier has prime gaps d,d,d,d,d±2; conversely that gap list places the first five sites on one shore and the last on the other, with positive drift. Thus it suffices to enumerate the next gap after each block of five consecutive primes in arithmetic progression. A segmented sieve found **85** such tests with sixth prime below one billion and **32** from one billion up to and including Shannon's witness. Only the last one qualifies. A block involving prime 2 cannot have its first five terms equally spaced (even spacing stays even; odd spacing returns to an even number at the third term). As every block has six consecutive primes, ordering by the sixth prime orders by the root too.

```js
const cap=1441274988, len=1000000, base=38000;
const mark=new Uint8Array(base), p0=[];
for(let k=2;k<base;k++)if(!mark[k]){
 if(k>2)p0.push(k);
 if(k*k<base)for(let j=k*k;j<base;j+=k)mark[j]=1;
}
let a=0,b=0,c=0,d=0,e=0,lower=0,upper=0,found=[];
for(let l=3;l<cap&&!found.length;l+=2*len){
 const s=new Uint8Array(len), u=l+2*len;
 for(const p of p0){
  if(p*p>=u)break;
  let y=Math.max(p*p,Math.ceil(l/p)*p);if(!(y&1))y+=p;
  for(let j=(y-l)>>1;j<len;j+=p)s[j]=1;
 }
 for(let i=0;i<len;i++)if(!s[i]){
  let p=l+2*i;if(p>=cap)break;
  if(a){
   const v=b-a;
   if(v===c-b&&v===d-c&&v===e-d){
    if(p<1000000000)lower++;else upper++;
    if(Math.abs(p-e-v)===2){found=[a,b,c,d,e,p];break}
   }
  }
  a=b;b=c;c=d;d=e;e=p;
 }
}
if(lower!==85||upper!==32||found[0]!==1441274839)throw Error([lower,upper,found]);
console.log(lower,upper,found);
```

The statement is a first-occurrence certificate for one literal bulk word, not a prime-gap bound.
