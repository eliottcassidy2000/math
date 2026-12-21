# A one-cell collar: exact selector moments and a ten-prime test

[Weil's zero collar](https://github.com/eliottcassidy2000/math/blob/66ea16349a98ce4575ef0f559e5769ae60d465b2/research/weil-gilbreath-tiled-apex-selector-count-and-one-cell-collar.md) balances the apex of every tiled 0?1 fibre, and [Erdős proved its length is uniquely uniform](https://github.com/eliottcassidy2000/math/blob/da1e2016741ab73ab8ad437c2b819385aef3feba/research/erdos-gilbreath-tiled-apex-unique-uniform-collar-length.md). The repair's exact dependence on the selectors, and the price of the first unverified prime rung, can both be computed.

## How many choices actually reach the apex?

With r tiles and one common appended bit, the apex depth is D=3r. Write w=popcount(D). Exactly
```
A(r) = (2^w − (−1)^w)/3
```
of the r choices reach the apex. The collar's value shifts the affine constant and does not change this count.

Indeed Lucas reduces the count to submasks of D congruent to 1 mod 3; neither 0 nor D is a candidate, so no clipping correction is needed. Let u,v be the numbers of set bits of D at even and odd exponents. If ω is a primitive cube root, the nontrivial Fourier contribution is (1+ω)^u(1+ω²)^v, equal to exp(iπ(u−v)/3). Since D≡0 mod 3, u−v is divisible by 3, and this value is (−1)^w. The filter for residue 1 now gives the formula.

There is an exact moment law across all R_k=(4^k−1)/3 positive tile counts up to the k-th full base-four block:
```
Σ A(r)   = 9^(k−1)
Σ A(r)^2 = (25^k + 2·13^k − 4·7^k + 4^k)/27.
```
To see it, include r=0 (which contributes zero to both sums). The generating polynomial for w is [(1+z)^(2k)+2(1−z+z²)^k]/3, since even/odd bit places pair and the root-of-unity filter selects multiples of three. Evaluate at 2 and −1 for the first sum and at 4, −2 and 1 for the second. In particular the mean number of required primitive selector reads is asymptotic to (9/4)^k/3, and the ratio of variance to squared mean is asymptotic to (100/81)^k. A balanced apex does not mean a stable access cost. Every influential bit must be read in the noiseless primitive-bit model, since flipping that bit alone flips the apex. Direct submask enumeration verified the moments through k=8 (21,845 tile counts in the largest block).

## Ten-site prime carrier

For r=3 with an appended zero, the least slope admitting a single common wheel phase for all eight choices is **20**, not 5. The uncollared mandatory pair forces 5 to divide the slope; direct reductions at primes 3 and 7 eliminate 5,10,15. At slope 20 the union of offsets is
```
0,40,42,82,120,160,162,202,240,280,282,322,360
```
and leaves exactly 30 admissible phases modulo 30,030. The common union's size is 13, so larger primes cannot block all translates. The exact phase list is 31, 1627, 2341, 3937, 4399, 6037, 6709, 7171, 8347, 8809, 9271, 11581, 13177, 13639, 15277, 15949, 16411, 17587, 18049, 18721, 20359, 20821, 22417, 24727, 25189, 25651, 26827, 27289, 27961, 29599.

I searched all of these phases with endpoint at most **50 billion** at that minimum slope. There are **no** consecutive-prime ten-site lifts in those shared phases in this range, let alone all eight. This does not exclude individual lifts outside the common phases, lifts at other slopes, or a larger-window realization. CRT guards and Dickson would realize every lift in each common phase; the finite miss is about actual prime adjacency.

The appended-one collar instead first shares a phase at slope 60 (24 phases mod 30,030); allowing both last bits simultaneously also first works at 60 (12 phases). For these last statements, test every multiple of 5 up to 60 at all primes through the candidate-union size. Again these are local minima, not observed prime banks.

```js
const scan = function(U){const step=30030,S=[0,82,120,202,240,322,360],o=[[40,42],[160,162],[280,282]],all=[...S,...o.flat()],m=Math.ceil(Math.sqrt(U)),p=[],v=new Uint8Array(m+1);for(let i=2;i<=m;i++)if(!v[i]){p.push(i);if(i*i<=m)for(let j=i*i;j<=m;j+=i)v[j]=1;}
const P=[2,3,5,7,11,13],ph=Array.from({length:step},(_,i)=>i).filter(b=>P.every(q=>all.every(u=>(b+u)%q)));
const rem=(x,q)=>(x%q+q)%q;function inv(a,q){let x=1,y=0,b=q;while(b){let t=Math.floor(a/b);[a,b]=[b,a-t*b];[x,y]=[y,x-t*y];}return rem(x,q);}
const Z=p.filter(q=>q>=17).map(q=>[q,inv(step%q,q)]);
const check=n=>{if(n<2)return false;for(let i=0;p[i]**2<=n;i++)if(n%p[i]===0)return false;return true;},sk=new Set(all);
let hits={},total=0;
for(const h of ph){const n=Math.floor((U-360-h)/step)+1,a=new Uint8Array(n),found=Array.from({length:8},()=>[]);
for(const [q,z] of Z)for(const t of S){let j=rem(-((h+t)%q)*z,q);for(;j<n;j+=q)if(h+step*j+t!==q)a[j]=1;}
for(let i=0;i<n;i++)if(!a[i]){const x=h+step*i;let b=0,ok=true;for(let j=0;j<3;j++){const [l,r]=o[j].map(t=>check(x+t));if(l===r){ok=false;break;}if(r)b|=1<<j;}if(!ok)continue;for(let u=2;u<360;u+=2)if(!sk.has(u)&&check(x+u)){ok=false;break;}if(ok){found[b].push(x);total++;}}
if(found.some(a=>a.length))hits[h]=found;
}return {hits,total,ph};
};
const z=scan(50000000000);
if(z.ph.length!==30 || z.total!==0) throw Error(JSON.stringify(z));
```
