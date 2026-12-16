# Seven exact full-mask wheel minima with the prefix ratio free

**Finite exact.** In the [full-continuation width-eight model](https://github.com/eliottcassidy2000/math/blob/84f8d114bb9ea179fcd29bcec6ec5e2f78530d6b/research/littlewood-gilbreath-full-wheel-minimum-all-prefix-ratios.md), allow arbitrary common positive even filler and scale with unit filler modulo three and require both local first hits. At the seven additional primes below, the exact minimum number of full branches that can obstruct the wheel is **(p−1)/8−1**, even with the prefix ratio free.

| Prime | Ratios after eight-coset balance | Absolute minimum branches | Auxiliary field(s) |
|---:|---:|---:|---|
| 6,257 | 10 | 781 | 17 |
| 15,377 | 40 | 1,921 | 1,303 |
| 21,377 | 50 | 2,671 | 257, 25,601 |
| 22,193 | 62 | 2,773 | 17, 229 |
| 25,577 | 60 | 3,196 | 47, 139 |
| 42,257 | 86 | 5,281 | 557 |
| 73,673 | 185 | 9,208 | 73,673 |

The first two cases are the examples where [every coset-balanced ratio passed the tests taken in the distinguished prime field](https://github.com/eliottcassidy2000/math/blob/47a1104f1348f03c89781e63d55e98b84cc06291/research/gilbreath-width-eight-balanced-prefix-ratio-asymptotic.md). Changing the field of the character test removes all 10 and 40 respectively.

## Exact sieve

Let p=8n+1. The arms add at most eight addresses each, so n−2 is the possible minimum, and equality requires a disjoint partition of the p−17 holes and 17 distinct prefix addresses. If K=0 modulo p, every full arm has the same trace and cannot fill a wheel of these sizes. Otherwise divide by K and enumerate all c=C/K in F_p. In every listed case the small integers 1,…,8 represent all eight cosets; hence each tile contributes once per coset. The nonzero prefix must have exactly two representatives in each coset.

Now use the [auxiliary finite-field exact-cover test](https://github.com/eliottcassidy2000/math/blob/1cdbb3b32e024bd86e37e0dff3ca05dae8c3201c/research/gilbreath-full-continuations-multiplicative-tiling-exact-minimum-helly.md#addendum-the-two-remaining-primes-are-also-exact). For a generator 3 of the multiplicative wheel, send it to a nontrivial z in F_ℓ with z^(p−1)=1. Over this field the sum of the character over all nonzero wheel residues is zero. If the eight-point tile sum is zero but a ratio's prefix sum is nonzero, that ratio cannot admit an exact partition. The certificate list in the replay exhausts all the balanced ratios. In these counts the equal-weight sum is over the actual offsets after translation to the seam, not independently shifted traces.

The upper bound follows by taking c=1: the common prefix already contains the tile with step −6, so a multiplicative coset tiling may omit it. Lift each step using CRT with modulus three, raise the letters as needed to obtain the second first hit, and choose the common scale to collapse all other relevant wheels, leaving the distinguished wheel and the shared ternary phase. The witness never uses more than n−1 tiles; the lower bound makes their number exact. This is joint wheel admissibility of proper subfamilies, not realization by consecutive primes.

```js
const rows=[[6257,10,[[17,12,10]]],[15377,40,[[1303,1182,40]]],[21377,50,[[257,9,49],[25601,11193,1]]],[22193,62,[[17,12,52],[229,104,10]]],[25577,60,[[47,16,59],[139,106,1]]],[42257,86,[[557,264,86]]],[73673,185,[[73673,20628,185]]]];
function pow(x,n,p){let r=1;while(n){if(n%2)r=r*x%p;x=x*x%p;n=Math.floor(n/2);}return r;}
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1;}
for(const [p,expected,cert] of rows){
 const N=p-1,L=new Int32Array(p).fill(-1);
 if(!prime(p))throw Error('prime');
 for(let i=0,x=1;i<N;i++,x=x*3%p){if(L[x]!==-1)throw Error('generator');L[x]=i;}
 const A=Array.from({length:8},(_,i)=>L[i+1]);
 if(new Set(A.map(x=>x%8)).size!==8)throw Error('tiling');
 let R=[];
 for(let c=0;c<p;c++){
  const offsets=[0];for(let j=0;j<16;j++)offsets.push((offsets.at(-1)+c+(j<8?1-j%2:5))%p);
  if(new Set(offsets).size!==17)continue;
  const ex=offsets.slice(0,16).map(x=>L[(x-offsets[16]+p)%p]),count=new Uint8Array(8);
  for(const x of ex)count[x%8]++;
  if(count.every(x=>x===2))R.push([c,ex]);
 }
 if(R.length!==expected)throw Error('balance');
 for(const [ell,z,veto] of cert){
  if(!prime(ell)||z===1||pow(z,N,ell)!==1||A.reduce((s,x)=>s+pow(z,x,ell),0)%ell)throw Error('character');
  const before=R.length;
  R=R.filter(([c,ex])=>ex.reduce((s,x)=>s+pow(z,x,ell),0)%ell===0);
  if(before-R.length!==veto)throw Error('veto');
 }
 if(R.length)throw Error('open ratio');
}
```
