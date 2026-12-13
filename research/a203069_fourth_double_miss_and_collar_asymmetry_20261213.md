# The fourth A203069 double miss and unequal collar failure rates

The fourth pair of consecutive primes never queried for primality by A203069 is **2,722,857,425,033 and 2,722,857,425,039**. As in the [prior exhaustive checkpoint](hardy_a203069_third_double_miss_20261213.md), the primes do occur in the permutation. This extends that checkpoint from its last center 724,266,510,287.

Use the previous necessary and sufficient criterion: the center x is 47 mod 210, all x+a are prime for A={-30,-28,-24,-18,-16,-10,-6,-4,0,6,12}, and both x-36 and x-34 are composite. After that checkpoint only two full 11-prime cores occur through the new center:

* x=2,356,607,730,797 is blocked: x-36=2,356,607,730,761 is prime, though x-34=11*13*16,479,774,341.
* x=2,722,857,425,027 succeeds: x-36=11*17*97*113*263*5051 and x-34=167*34327*474977. Its residue is 27767 mod 30030, different from each of the previous three centers.

## Why the two failed collars do not have the same rate

Let C(X) count 11-prime cores; M(X) count double misses by center. Up to the finite prefix, inclusion-exclusion gives C-M = B36+B34-Bboth, where each B counts completions extending the core by the indicated extra prime(s). For a fixed integer tuple H, let nu_p(H) count its occupied residues mod p. The Hardy–Littlewood singular series is the product of (1-nu_p(H)/p)/(1-1/p)^|H|. For the two 12-prime completions the ratio cancels every Euler factor except 13,17,23:

    p    allowed residues for A U {-36}    allowed for A U {-34}
    13                3                              2
    17                6                              7
    23               11                             12

Indeed one only needs to check primes through 47 since the whole set has diameter 48. The ratio is exactly (3/2)(6/7)(11/12)=33/28. All these tuples (including the 13-prime union) are admissible. The fixed-tuple Selberg upper bound gives C-M=O(X/log^12 X) unconditionally, and Bboth=O(X/log^13 X). See [Maynard's presentation of Selberg's sieve](https://wiki.epfl.ch/tan-tnt/documents/TNT%202014-2015/Maynard_Chap_4.pdf). If Hardy–Littlewood holds for the two 12-prime extensions, the prime -36 collar causes 33/61 of rejected cores asymptotically, and the prime -34 collar 28/61; simultaneous failures have lower order. If Hardy–Littlewood holds for the base core alone, almost every core succeeds. These conditional results do not require confining the search to the one congruence progression that forces both collars composite.

## Exhaustive replay

```js
const A=[-30,-28,-24,-18,-16,-10,-6,-4,0,6,12], ps=[];
for(let p=2;p<=1499;p++)if(ps.every(q=>p%q))ps.push(p);
const mask=p=>{const t=new Uint8Array(p).fill(1);
  for(const a of A)t[((-a%p)+p)%p]=0;return t;};
let R=[47], M=210;
for(const p of [11,13,17,19,23,29]){
  const t=mask(p), S=[];
  for(let j=0;j<p;j++)for(const r of R)if(t[(r+j*M)%p])S.push(r+j*M);
  R=S; M*=p;
}
R.sort((a,b)=>a-b);
const T=ps.filter(p=>p>29).map(p=>[p,mask(p)]);
function composite(n,a){
  let d=n-1n,s=0,x=1n;
  while(!(d&1n)){d>>=1n;s++;}
  for(;d;d>>=1n){if(d&1n)x=x*a%n;a=a*a%n;}
  if(x===1n||x===n-1n)return false;
  while(--s){x=x*x%n;if(x===n-1n)return false;}return true;
}
const filter=n=>[2n,3n,5n,7n,11n,13n,17n].every(a=>!composite(BigInt(n),a));
function factor(n){
  const out=[];
  for(let d=2;d*d<=n;d+=d===2?1:2)while(n%d===0){out.push(d);n/=d;}
  if(n>1)out.push(n);return out;
}
const lo=724266510288, hi=2722857425027;
let visits=0,survive=0,found=[];
for(let base=Math.floor(lo/M)*M;base<=hi;base+=M)for(const r of R){
  const p=base+r;if(p<lo)continue;if(p>hi)break;visits++;
  if(!T.every(([q,t])=>t[p%q]))continue;
  survive++;
  if(A.every(a=>filter(p+a))&&A.every(a=>factor(p+a).length===1))
    found.push([p,factor(p-36),factor(p-34)]);
}
if(visits!==33629815||survive!==7140||
  JSON.stringify(found)!=='[[2356607730797,[2356607730761],[11,13,16479774341]],[2722857425027,[11,17,97,113,263,5051],[167,34327,474977]]]')throw Error("replay");
console.log(found);
```
