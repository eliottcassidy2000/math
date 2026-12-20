# Odd-depth reflection roofs and a moving-prime palindrome atlas

[Hadamard's even-depth reflection roof](https://github.com/eliottcassidy2000/math/blob/71ff3dbd4c555b07562807f7aa2bb67ec7d08629/research/hadamard-gilbreath-all-depth-sharp-reflection-roof.md) also protects a **pair of central gaps at odd depth**. Let D be absolute differences. At depth d≥2, with d+1 inputs and reflected mismatches e_j=|a_j−a_(d−j)| for 0≤j<ceil(d/2), the jointly sharp roof is

    D^d(a) ≤ Σ_j [binom(d−2,j)−binom(d−2,j−2)] e_j.

At d=1 the statement is just the outer mismatch. For d odd there is no fixed central input: the innermost pair may be replaced by two copies of *any* nonnegative value without contributing to the roof. This allows coherent uncertainty, not two independently unread gaps.

The backward walk from the two-cell row first has a unique live predecessor in the three-cell row. Its center is absorbing, and the remaining d−2 steps end at an index j with 2j−(d−2)≤1. Thus just as in the even case the first boundary crossing is at height 2, and subtracting the reflected paths gives the displayed kernel. For sharpness start from the palindrome a_i=B^min-distance-to-center-exponent, where the exponent is |n−i| for d=2n and min(|n−i|,|n+1−i|) for d=2n+1. In particular the odd-depth central pair is 1,1 and folds to zero. On either side, the exteriorward input dominates the inward input for sufficiently large B, in every comparison producing a reflected pair. Perturb one side by signed mismatches (−1)^j e_j, choose B large enough to keep these signs, and the alternating signed discrepancy propagates by addition of its magnitudes up to the absorbing axis. Hence all coefficients can saturate simultaneously.

If the interior is exactly palindromic and the endpoints differ by one, the roof is one. Modulo two, all equal reflected pairs cancel in the Pascal row, and both endpoint coefficients are one, so the apex is exactly one. This is why the matched center can stay entirely unmeasured. It connects the ballot/Ferrers boundary, the Rule 90 parity read, and the marked pair-of-ancestries test: neither an unmatched central mark nor a shifted endpoint is interchangeable with the named reflection.

## Locate the protected centers without checking every triangle

Run Manacher's palindrome-radius scan on consecutive half gaps, once for each type of center. For each center take the maximal exact palindrome and check its next exterior reflected pair. It supplies the desired certificate iff those two gaps exist and differ by one. No shorter interval at that center can have outer mismatch one and an exact palindrome inside. The scan is linear in the number of gaps; enumeration of the primes uses the ordinary sieve.

Through 20,000,000 (1,270,606 odd primes), the largest depth for a single center is 12, at four prime windows: 131–197, 55,763–55,871, 1,150,631–1,150,757, and 8,750,843–8,750,969. The largest depth for a paired center is 7, at five windows. One is **1,056,271–1,056,361**, with half-gap word

    (5,3,12,z,z,12,3,4).

Every nonnegative integral z gives apex one. The other paired-center start primes are 1,100,213; 4,746,289; 10,009,003; and 19,755,259. These maxima are for the **exact palindrome plus outer mismatch-one screen**, not all possible reflection screens. All nine maximal witnesses were directly replayed at replacements 0 through 128, and the radius algorithm was independently compared with direct expansion through 200,000. These are local prime windows, not results on where a matching pattern occurs on the leading wall.

## Sieve and linear radius replay

```js
console.log((()=>{const limit=20_000_000, comp=new Uint8Array(limit+1); for(let i=3;i*i<=limit;i+=2)if(!comp[i])for(let j=i*i;j<=limit;j+=2*i)comp[j]=1;
const p=[];for(let i=3;i<=limit;i+=2)if(!comp[i])p.push(i);
const g=p.slice(1).map((x,i)=>(x-p[i])/2),n=g.length;
const ans=Array.from({length:2},()=>({count:0,max:0,w:[],hist:{}}));
for(let type=0;type<2;type++){const d=new Int32Array(n);let l=0,r=-1;
for(let i=0;i<n;i++){let k=(i>r)?1-type:Math.min(d[l+r-i+type],r-i+1);while(i-k-type>=0&&i+k<n&&g[i-k-type]===g[i+k])k++;d[i]=k;if(i+k-1>r){l=i-k+1-type;r=i+k-1;}
const a=i-k-type,b=i+k;if(a<0||b>=n||Math.abs(g[a]-g[b])!==1)continue;
const depth=b-a,z=ans[type];z.count++;z.hist[depth]=(z.hist[depth]??0)+1;if(depth>z.max){z.max=depth;z.w=[];}if(depth===z.max)z.w.push([p[a],p[b+1],g.slice(a,b+1)]);}
}
return {limit,primes:p.length,...ans};})());
```
