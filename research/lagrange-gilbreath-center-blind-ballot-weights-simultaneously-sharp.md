# Euclid's first-row ballot weights are simultaneously sharp

[Euclid's center-independent bound](https://github.com/eliottcassidy2000/math/blob/6a043403fcc5dd08d15d20e50e351db4821ce9db/research/euclid-gilbreath-center-blind-ballot-bounds.md) prices reflected **first difference row** mismatches, except its innermost price uses a raw reflected pair. That differs from [Hadamard's raw-row roof](https://github.com/eliottcassidy2000/math/blob/71ff3dbd4c555b07562807f7aa2bb67ec7d08629/research/hadamard-gilbreath-all-depth-sharp-reflection-roof.md). Every nonnegative integer vector E=(E_0,…,E_(m−1)) of Euclid's retained mismatches can attain equality at depth 2m. Thus those mismatches alone cannot supply an improved universal bound.

Build the first row b at paired sites j and 2m−1−j, j<m, as
`b_j=L B^(m−j)+(−1)^j E_j,    b_(2m−1−j)=L B^(m−j)`,
where L>max E and B=2^(2m+4). Build the raw row from its central entry 1 by adding b outward on both sides. Then b is its first difference row, and the raw innermost mismatch equals the actual innermost first-row mismatch E_(m−1).

For a left noncentral child in any later row, the outer parent's far endpoint in b has scale L B^h; every other input to that parent, and every input to the inner parent, has scale at most L B^(h−1) before the E perturbation. This is because the outer parent's far endpoint lies strictly farther from the global center than the mirrored shore of the child cone. The outer parent is within 2^r(L B^(h−1)+max E) of its far endpoint value, where r is its depth in b: replace all other inputs by zero and use the 2^r-Lipschitz bound for D^r. The isolated endpoint propagates unchanged. The inner parent is bounded by its largest input since b is nonnegative. Our B forces outer minus inner on the left and also on the right by the identical dominance argument. This includes comparing against a centered inner parent.

If δ_j is the signed left-minus-right mismatch, indexed outside to inside, the update is therefore δ'_j=δ_j−δ_(j+1), with δ_(j+1)=0 when the inner parent is centered. Since δ_j at the start is (−1)^j E_j, signs alternate at every step and the mismatches add with no cancellation except killing the center. Hence the apex is exactly
`sum_j [binom(2m−2,j)−binom(2m−2,j−1)] E_j`.
The anchor grows exponentially and is deliberately not prime-derived; what remains to improve on actual primes is to restrict span, comparison signs, or the permitted mismatch vectors.

```js
const C=(n,j)=>{if(j<0||j>n)return 0n;let u=1n;for(let i=1;i<=j;i++)u=u*BigInt(n-i+1)/BigInt(i);return u};
let seed=827,tests=0;
for(let m=1;m<=18;m++)for(let test=0;test<64;test++){
 const E=Array.from({length:m},()=>BigInt(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>14)%20));
 const L=21n,B=1n<<BigInt(2*m+4),b=Array(2*m),a=Array(2*m+1);a[m]=1n;
 for(let j=0;j<m;j++){const h=L*B**BigInt(m-j);b[j]=h+(j%2?-E[j]:E[j]);b[2*m-1-j]=h;}
 for(let j=m-1;j>=0;j--)a[j]=a[j+1]+b[j];
 for(let j=m;j<2*m;j++)a[j+1]=a[j]+b[j];
 let r=a;while(r.length>1)r=r.slice(1).map((x,i)=>x>=r[i]?x-r[i]:r[i]-x);
 const q=E.reduce((s,e,j)=>s+e*(C(2*m-2,j)-C(2*m-2,j-1)),0n);
 if(r[0]!==q)throw Error([m,test]);tests++;
}
console.log(tests);
```
