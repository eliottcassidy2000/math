# Seven and eight pure omissions cannot have quartic integer height

Every pure seven- or eight-omission failure on an integer absolute-difference tape has integer multilinear degree **at least five**. A pure failure is binary on every proper deletion subset at the named exit and has height at least two on the full subset. This is a universal obstruction, not a census of primes, and does not settle whether degree five is realizable.

The [ordered Pascal carrier and its square filtration](https://github.com/eliottcassidy2000/math/blob/9b74545257016601b0ad785cc036eb9baec21ae3/research/shannon-gilbreath-omission-filtered-square-rank-universal-six-cubic-obstruction.md) reduce both cases to 25 parity bits. The [prefix–suffix mod-four pairing](https://github.com/eliottcassidy2000/math/blob/e7737c93e159e6f97783211fec91c41a64fe390c/research/heraclitus-gilbreath-top-omission-prefix-suffix-modfour-pairing.md) is a top-layer necessary test; the following tests the full integer lift. For each coefficient vector in the low-degree carrier, apply the Boolean zeta transform to obtain its parity-value table b. All proper-mask height values are then forced to be b. If the integer degree is at most four, the full-mask Newton coefficient is zero, which forces the full height H = b(full) minus the full Newton coefficient of b. Also, at every proper mask of weight >4 the integer Newton coefficient must already vanish. We test those proper constraints before computing H.

| Marks | Target degree | Carrier dimension | Words passing proper integer constraints | Words with H≥2 |
|---:|---:|---:|---:|---:|
| 6 | 3 | 16 | 40 | 0 |
| 7 | 4 | 25 | 100 | 0 |
| 8 | 4 | 25 | 96 | 0 |

In the last two rows the search covers all 33,554,432 carrier words per row. Complementing the parity-value table preserves the carrier (it adds the constant), preserves all proper high-degree constraints, and replaces the forced H by 1−H. Consequently *all* surviving words in these rows lift to genuinely Boolean tables, not just to sub-threshold nonnegative heights.

### The surviving width-eight words use only outer sites

An additional classification of the 96 survivors finds 48 with H=0 and 48 with H=1. By integer degree 0,1,2,3,4 the counts are 2,4,10,24,56. Each essential support is a union of an initial run of r sites and a terminal run of s sites, with r+s≤4. Every such support occurs. For an exact support of size m>0 the number of words is 2^m if all sites are on one end, and 2^(m−1) if both ends are represented. In particular all 96 are insensitive to any site not in the indicated outer runs. This last shape is an exact width-eight observation; it is not asserted at larger widths.

To replay the classification, save the packed word z whenever the proper subsets pass, then for each surviving z mark index j as essential exactly when some bit at mask a differs from the bit at a xor 2^j. Check the cardinalities for the 15 supports, including the empty support. Group by maximum nonzero integer Newton coefficient order.

## Exact standalone JavaScript

High-degree Newton coefficients are signed subset sums: intersect the packed truth table with each of its positive and negative masks and subtract population counts. Gray order changes only one packed generator between consecutive candidates. All arithmetic in the low-basis calculation and the parity transform is binary; the signed population-count differences are integer. No statistical sample or prime search enters.

```js
function lowBasis(k,d){
 const N=1<<k,pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
 let high=0n;for(let u=0;u<N;u++)if(pop(u)>d)high|=1n<<BigInt(u);
 let B=new Map(),L=new Map();
 for(let j=0;j<=k;j++){let F=Array(k+1).fill(0n);for(let u=0;u<N;u++){let r=pop(u>>j),z=k-pop(u);for(let t=0;t<=k;t++){let q=t-r;if(q>=0&&q<=z&&(q&z)===q)F[t]|=1n<<BigInt(u);}}
 for(let x0 of F){let x=x0;while(x&high){let i=(x&high).toString(2).length-1;if(B.has(i))x^=B.get(i);else{B.set(i,x);x=0n;break;}}
 while(x){let i=x.toString(2).length-1;if(L.has(i))x^=L.get(i);else{L.set(i,x);break;}}}}
 return [...L.values()];
}
function census(k,d){
const N=1<<k,pc=new Uint8Array(N);
for(let i=1;i<N;i++)pc[i]=pc[i>>1]+(i&1);
const B=lowBasis(k,d);
const pop32=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const base=B.map(c=>{let a=Uint8Array.from({length:N},(_,i)=>Number(c>>BigInt(i)&1n));for(let j=0;j<k;j++)for(let i=0;i<N;i++)if(i>>j&1)a[i]^=a[i^(1<<j)];let m=new Int32Array(N/32);for(let i=0;i<N;i++)m[i>>5]|=a[i]<<(i&31);return m;});
let masks=[];
for(let U=1;U<N;U++)if(pc[U]>d){
 let e=new Int32Array(N/32),o=new Int32Array(N/32);
 for(let i=U;;i=(i-1)&U){((pc[i]^pc[U])&1?o:e)[i>>5]|=1<<(i&31);if(!i)break;}
 let z=[];for(let j=0;j<e.length;j++)if(e[j]|o[j])z.push(j,e[j],o[j]);masks.push([pc[U],U,z]);
}
masks.sort((a,b)=>a[0]-b[0]||(a[1]===N-1?1:b[1]===N-1?-1:a[1]-b[1]));
let z=new Int32Array(N/32),counts={},survivors=0,max=0,ex={};
main: for(let i=0;i<2**B.length;i++){
 if(i){let a=base[31-Math.clz32(i&-i)];for(let j=0;j<z.length;j++)z[j]^=a[j];}
 for(let j=0;j<masks.length-1;j++){let m=masks[j][2],s=0;for(let r=0;r<m.length;r+=3){let b=z[m[r]];s+=pop32(b&m[r+1])-pop32(b&m[r+2]);}if(s)continue main;}
 survivors++;let m=masks.at(-1)[2],s=0;for(let r=0;r<m.length;r+=3){let b=z[m[r]];s+=pop32(b&m[r+1])-pop32(b&m[r+2]);}
 let H=(z.at(-1)>>>31)-s;if(H>=2){counts[H]=(counts[H]||0)+1;ex[H]??=Array.from(z);max=Math.max(H,max);}
}
return {dim:B.length,counts,survivors,max,ex};
}
for(const [k,d,want] of [[6,3,40],[7,4,100],[8,4,96]]){const r=census(k,d);console.log(k,r);if(r.dim!==(d+1)**2||r.survivors!==want||Object.keys(r.counts).length)throw Error('census');}
```
