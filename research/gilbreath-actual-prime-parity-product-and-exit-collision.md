# Actual prime windows can collide in both parity products and diverge on the exit

[Gauss’s width-35 binary example](https://github.com/eliottcassidy2000/math/blob/49aa85ba0a2a27639297cf9ce011fc910180a7df/research/gilbreath-product-collars-future-apex-information-lower-bound.md) admits a partial upgrade to consecutive primes. The upgrade keeps **both exact products of the parity supports**, the first and last three **parity** bits, the exact unsigned apex, and the parity of the actual next gap. The next exact apices differ. It does **not** keep the full integer collars, the literal next gap, or the span.

The two windows start at 26,292,551 and 84,578,393. Their successive half-gaps, including one actual append, are:
```
9,9,3,4,15,15,3,5,10,6,5,7,12,12,8,3,7,11,7,24,3,8,10,12,8,7,6,5,6,3,1,5,6,9,9,6
3,1,11,27,10,3,18,26,13,6,5,19,5,3,4,9,5,30,19,3,15,2,12,10,14,6,28,5,16,17,9,3,28,29,1,2
```
At each odd half-gap at position i=0,…,34 use factors 4i+2 and 4i+4. The exact product pair on either old window is
```
46843196043644668023226529218560000
294726952582890839015495168950272000
```
Both old unsigned apices are 1. The actual next half-gaps are 6 and 2, both even, and yield exact apices 1 and 0. Moreover each of 2 and 6, when used as the *same test append* on both old words, also yields apices 1 and 0. That last statement tests actual old windows with a common probe; it does not claim that the probe is an actual continuation of both.

## Where the pair comes from

Cancel every common odd address. The two residual supports are {4,6,7,17,25} and {3,8,12,13,19}. Their two product equalities are exact. Enumerating signed differences on the tiny prime-tag-pruned width-35 fiber isolates this alternate trade in addition to the originally displayed one. A parity-mask scan of successive windows through 90 million gave the pair above. The certificate below directly verifies consecutive primality, products, both parity collars, and all stated integer apices. There is no claim that the listed witness is first or that the scan proves impossibility with a common literal continuation.

```js
const starts=[26292551,84578393];
const H=[[9,9,3,4,15,15,3,5,10,6,5,7,12,12,8,3,7,11,7,24,3,8,10,12,8,7,6,5,6,3,1,5,6,9,9,6],[3,1,11,27,10,3,18,26,13,6,5,19,5,3,4,9,5,30,19,3,15,2,12,10,14,6,28,5,16,17,9,3,28,29,1,2]];
function isp(n){if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;}
function apex(a){a=[...a];while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0];}
const words=H.map(h=>h.slice(0,35)), next=H.map(h=>h[35]);
for(let j=0;j<2;j++){
 let p=starts[j],list=[p];for(const x of H[j]){p+=2*x;list.push(p);}
 const actual=Array.from({length:p-starts[j]+1},(_,i)=>i+starts[j]).filter(isp);
 if(actual.join()!==list.join())throw Error('not consecutive');
}
const bits=words.map(h=>h.map(x=>x%2));
if(bits[0].slice(0,3).join()!==bits[1].slice(0,3).join()||bits[0].slice(-3).join()!==bits[1].slice(-3).join())throw Error('collars');
for(const c of [2,4]){const r=bits.map(w=>w.reduce((p,b,i)=>b?p*BigInt(4*i+c):p,1n));if(r[0]!==r[1])throw Error('products');}
if(words.map(apex).join()!=='1,1'||H.map(apex).join()!=='1,0'||next.map(x=>x%2).join()!=='0,0')throw Error('actual append');
for(const x of next)if(words.map(w=>apex([...w,x])).join()!=='1,0')throw Error('matched probe');
```

The [two literal prime collars](https://github.com/eliottcassidy2000/math/blob/d254b59ddd0a9da17a55f37948766d9ee8ed5b49/research/gilbreath-exact-two-collars-and-equal-first-drop-height.md) fix a different observation, exact end values and first-drop height. [Euler’s exact append collision](https://github.com/eliottcassidy2000/abstract-structures/blob/422d42aef51055ae295514b56192f0d1ac4d4d6f/abstract-concepts/gilbreath-two-collar-actual-prime-exit-alias.md) keeps a common literal next half-gap but not both parity products. [Hadamard's repaired guard](https://github.com/eliottcassidy2000/math/blob/8ca675c1795a73971603ece4d04db85db6ea6202/research/gilbreath-guarded-products-two-ended-stop-and-terminal-height.md) changes the product rows and is not tested by the pair above. Combining all those marks on one actual-prime pair is a further task, not part of this result.
