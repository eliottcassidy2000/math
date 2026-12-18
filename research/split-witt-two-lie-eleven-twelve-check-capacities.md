# Exact two-lie parity-feedback capacities at eleven and twelve checks: 52 and 77

Continues the [ten-check 34-bit capacity](https://github.com/eliottcassidy2000/math/blob/b18d9dd9df1bd40c37bf93fbe357c12c3f1c9f91/research/split-witt-ten-check-two-lie-capacity-thirty-four.md) and fills [Euler's 77-bit upper frontier](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0f086bc54a5416755df01354a9f5aeb430bac774/sources/split-witt-two-lie-first-split-twelve-check-obstruction.md).

**Eleven adaptive fresh-prime checks suffice through exactly 52 native bits; twelve suffice through exactly 77.** Thus the minimum is eleven for dimensions 35–52 and twelve for 53–77. These statements allow two arbitrary lies total across the native and added reports. The bit alphabet and fresh-prime interpretation are the same as in the previous certificates.

| Native bits | Added checks | First parity weight | Distinct terminal answer paths | Padded paths |
|---:|---:|---:|---:|---:|
| 52 | 11 | 27 | 1951 | 2017 |
| 77 | 12 | 49 | 3914 | 4006 |

## Lower bounds and the imperfect sphere

With m=n+r total read slots, full legal leaf demand is 1+m+binom(m,2). At n=53,r=11 this is 2081>2048. At n=78,r=12 it equals 4096 exactly; the two branches of a first parity must each carry 2048. If the parity has k native coordinates, the fourfold signed deviation of one branch from half the total is
```
(m−1) − (2k−(m−1))².
```
This is obtained by counting unit vectors and pairs with exactly one endpoint in the parity support, weighted by remaining lie allowance. At n=78,r=12, m−1=89 is not square, so no first parity balances the perfect sphere. The same integer identity gives the arithmetic comparison with [Hadamard's imperfect 78-bit subcube sphere](https://github.com/eliottcassidy2000/math/commit/bdd458e42330aa97554ba2b67037f43faed5fbb4), though subcube tests and parity tests are distinct. Padding with known truthful native zeroes gives monotonicity; no first-split obstruction is applied to dimension 77.

## Certificates and an independent verifier

The two policies are fixed lists of parity masks in a binary query heap. Use [52-bit heap](https://github.com/eliottcassidy2000/math/blob/50ae2cd568c821993e5f2f6183d39e606f4859f4/research/certificates/witt-two-lie-determinant-52.base36.txt) and [77-bit heap](https://github.com/eliottcassidy2000/math/blob/3fadaa88a3bfa5e8a14c1ac6f983e0cb4ee69f32/research/certificates/witt-two-lie-determinant-77.base36.txt). A dash marks a terminal or unused position, and children 2j,2j+1 answer 0 and 1. Signed answers are translated by the parity of the observed native vector, so the candidate universe starts at zero, units, and pairs. Run the following with Node and the desired certificate path as argument. It uses BigInt accumulation for every base-36 mask, including the bits above 53, and checks every legal lie transcript separately. The search itself is not trusted by the verifier. Hash-free heap encoding keeps all named checks explicit.

```js
const fs=require('node:fs');
const file=process.argv[2], n=file.includes('-77.')?77:52, r=n===77?12:11;
function b36(s){let z=0n;for(const c of s)z=z*36n+BigInt(parseInt(c,36));return z}
const Q=[null,...fs.readFileSync(file,'utf8').trim().split(/\s+/).map(s=>s==='-'?null:b36(s))];
const X=[0n];for(let i=0;i<n;i++)X.push(1n<<BigInt(i));
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)X.push((1n<<BigInt(i))|(1n<<BigInt(j)));
function pop(v){let n=0;for(;v;v&=v-1n)n++;return n}
const leaf=new Map();let cnt=0,padded=0;
function walk(x,j,l,k){
  let a=Q[j];
  if(a==null){
    if(leaf.has(j)&&leaf.get(j)!==x)throw Error('ambiguous leaf '+j);
    leaf.set(j,x);cnt++;
    const t=r-l;padded+=1+(k>=1?t:0)+(k>=2?t*(t-1)/2:0);return;
  }
  if(l>=r||a<=0n||a>=(1n<<BigInt(n)))throw Error('invalid query');
  const b=pop(a&x)&1;
  walk(x,2*j+b,l+1,k);
  if(k)walk(x,2*j+(b^1),l+1,k-1);
}
for(const x of X)walk(x,1,0,2-pop(x));
const [paths,total,root]=n===77?[3914,4006,49]:[1951,2017,27];
if(cnt!==paths||leaf.size!==paths||padded!==total||pop(Q[1])!==root)throw Error('wrong summary');
console.log({n,r,paths:cnt,padded,root});
```

Archive lenses: [two affine discriminants and Pell lifts](https://github.com/eliottcassidy2000/math/commit/e22b120cfaa536f282ffd0d8d10904f0ae03b8fe) motivate testing the exact square discriminant rather than a real-root feasibility surrogate; [short-overlap Chowla syndromes](https://github.com/eliottcassidy2000/math/commit/ef6a46c7e2febc9dc192a2f7bd75d33cd33741ba) distinguish additional parity budget from individual prime cost; [three-cut Ferrers packing](https://github.com/eliottcassidy2000/math/commit/f3720f33fcd5bbcfbc0d4e2f037c812acfcb2918) motivates monitoring exact residual parity support rather than substituting total volume for a named packing. This is local determinant-register recovery, not full-frame gluing.
