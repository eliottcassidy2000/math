# The first OR tape needs one joint sign bit at the next fold

This extends [the prime mod-three depth-one OR projection and sieve](https://github.com/eliottcassidy2000/math/blob/dadb2497ff48f319b324d62ba05886511f7ac8f2/research/gilbreath_prime_mod3_depth_one_ap_projection_and_fifty_million_scan.md). Take four consecutive primes p₀,…,p₃ above 3. Let h_i=(p_(i+1)−p_i)/2 be the raw half-gaps, d_i=h_(i+1)−h_i the two signed first differences, and H=||d₀|−|d₁|| the next absolute fold.

Each d_i is divisible by three exactly when the corresponding input triple is monochromatic mod 3. Then:

- If both are divisible, H is divisible by 3.
- If exactly one is divisible, H is not divisible by 3.
- If neither is divisible, H is divisible by 3 **exactly when** “the two d_i have the same sign” and “p₀≡p₃ mod 3” have the same truth value.

**Proof.** In F₃, the three coefficients in 2d_i=(p_i−2p_(i+1)+p_(i+2)) become 1,1,1. On the two-letter prime alphabet a triple sum is zero iff all three letters agree. For two nonzero sums, their difference is p₃−p₀, so the sums are equal iff the two endpoint residues agree, and otherwise they are negatives. Taking absolute values multiplies each residue by the sign of its corresponding d_i in the integers. Those products agree exactly in the claimed case.

**Sharpness on actual primes.** There are ten raw mod-three words with both triples nonmonochromatic. Every one admits *all four* strict sign pairs on genuinely consecutive primes below 4,392. Thus for each of those words separately, raw residues alone are insufficient; retaining either one of the two named signs still fails. The one joint sign bit suffices. This is the smallest number of bits in that chart with the raw word supplied; it does not certify a narrower observer built from an unrelated arithmetic read.

For a compact check, index each pair by (left sign, right sign). The earliest first primes, in order ++,+−,−+,−−, are:

- 1121: 1621, 331, 733, 31.
- 1122: 4357, 541, 73, 4177.
- 1211: 3037, 313, 67, 709.
- 1212: 397, 109, 7, 919.
- 1221: 79, 19, 1951, 2311.
- 2112: 569, 29, 317, 743.
- 2121: 107, 5, 389, 89.
- 2122: 17, 239, 113, 2039.
- 2211: 1187, 353, 23, 2447.
- 2212: 677, 83, 131, 467.

The sieve checks all four-prime windows in the prefix and recomputes the bit against the actual integer apex. The identity remains true at all sizes from the residue calculation. It gives an exact second-layer observer for future rare-window comparisons, not an independent bit tape and not a bound on Gilbreath at the prime-2 wall. Compare the earlier [short-span mod-three obstruction](https://github.com/eliottcassidy2000/math/commit/9e5029a0), where a span restriction can force the sign instead of supplying it as a read.

```js
console.log((()=>{
const L=100000, bad=new Uint8Array(L+1), P=[];
for(let d=2;d*d<=L;d++)if(!bad[d])for(let z=d*d;z<=L;z+=d)bad[z]=1;
for(let i=5;i<=L;i++)if(!bad[i])P.push(i);
const W={};let firstPairAny=Infinity,count=0,skip=0;
for(let i=0;i+3<P.length;i++){
 const A=P.slice(i,i+4),h=A.slice(1).map((x,j)=>(x-A[j])/2),v=[h[1]-h[0],h[2]-h[1]],p=A.map(x=>x%3),w=p.join('');
 const activity=[!(p[0]===p[1]&&p[1]===p[2]),!(p[1]===p[2]&&p[2]===p[3])];
 const test=(!activity[0]&&!activity[1])||(activity[0]&&activity[1]&&((v[0]*v[1]>0)===(p[0]===p[3])));
 const actual=Math.abs(Math.abs(v[0])-Math.abs(v[1]))%3===0;
 if(test!==actual)throw Error([A,h,v]);
 if(!activity.every(Boolean)){skip++;continue;}
 if(v.some(x=>x===0))throw Error('tie');
 const s=v.map(x=>x>0?'+':'-').join('');
 (((W[w]??={})[s])??=A);count++;
}
if(Object.keys(W).length!==10||Object.values(W).some(x=>Object.keys(x).length!==4))throw Error('incomplete');
return {W,total:count,skip,largest:Math.max(...Object.values(W).flatMap(x=>Object.values(x).flat()))};
})());
```
