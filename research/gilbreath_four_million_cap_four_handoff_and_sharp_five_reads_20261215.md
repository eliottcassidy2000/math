# Four million primes: direct cap-four handoff, five conditional wall reads

This extends [Euler's million-prime cap-six fixture](https://github.com/eliottcassidy2000/each-problem/blob/e191a1e7eef56032a68ebe0fbff791156b892a36/gilbreath/cap-six-wall-million-prime-prefix-four-witnesses.md) and [Schnirelmann's aligned-block audit](https://github.com/eliottcassidy2000/each-problem/blob/2aaf961fdd5fe1691f5ae4e794b7d874a58a3d97/gilbreath/cap-six-wall-dyadic-parity-blocks-and-thue-morse-obstruction.md). Depth zero is the prime row, prime 2 is included, and caps measure the undivided off-wall row. Each row's leading 1 is checked directly through the handoff.

| Prime count | Last prime | First cap ≤8 | First cap ≤6 | Actual cap at handoff | Longest handoff zero run | Aligned 16-zero blocks | Aligned 32-zero blocks |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10000 | 104729 | 54 | 56 | 6 | 13 | 0 | 0 |
| 1000000 | 15485863 | 139 | 141 | 6 | 21 | 3 | 0 |
| 2000000 | 32452843 | 159 | 161 | 4 | 24 | 3 | 0 |
| 4000000 | 67867967 | 159 | 161 | 4 | 24 | 4 | 0 |

At both longer prefixes the first row at cap ≤6 is actually at cap 4. Depths 159 and 160 have maximum 8 and 161 has maximum 4. Hence no row anywhere in those prefixes has maximum exactly 6: the off-wall maximum is nonincreasing. The divided seed at depth 161 starts `0,0,0,0,0,1,1,1,0,1`. 

## Sharp cap-four criterion

Write the handed-off row as `(1,2X_0,2X_1,...)` with each X in {0,1,2}. A driver of height 2 at the apex of an off-wall cone forces its entire seed interval to use only 0 and 2. Indeed, if a child is 2 its parents are 0 and 2. In the parent row this places a 2; given that all entries of that row on the cone use only 0 and 2, the one ancestor 2 and the neighboring edge differences of 0 or 2 propagate the same two-symbol restriction to all entries of the next wider row. Induct down to the seed.

Let k be the first index with X_k odd, or the seed length if there is none. Every driver before k lies over an entirely even seed interval. The first nonzero among X_0,...,X_{k-1}, if at j, is 2 and gives driver 2 at time j (each earlier cone contains only zeros). Conversely, if the k entries are all zero, all earlier drivers vanish. Every time t ≥ k has X_k=1 in the cone and cannot give driver 2. Thus a cap-four wall is safe exactly when those k entries are zero. A driver 0 or 1 leaves the leading 1 unchanged; the first driver 2 changes it to 3.

Given cap 4 and the parity, exactly k fixed binary XOR reads of the high bits are necessary and sufficient to certify safety at a safe seed. Restrict to the k independent even slots 0/2 with everything else fixed: a kernel vector of any rank-deficient read bank changes a safe seed to an unsafe one. The same lower bound holds along a deterministic adaptive safe transcript. For the two- and four-million fixtures this is exactly five reads. No wide parity scan is needed for *verification* of this certificate: the six raw heights `0,0,0,0,0,2` directly establish the same condition, given the already verified cap 4.

## Parity not supplied: the exact clean price

Allow XORs of arbitrary low and high bits of the divided heights, under the cap-four promise only. At a safe nonzero seed with first nonzero at k, exactly **k+1** reads certify safety. Read the k earlier high bits as zero (those entries may now be 0 or 1) and the low bit at k as one. No resulting completion can have 2 as its first nonzero. For the lower bound, vary independently the k earlier zeros between 0 and 2 and the first 1 between 1 and 2. In bit coordinates this is an affine cube of dimension k+1: the last toggle flips both bit positions. Every nontrivial move yields an unsafe seed. The safe transcript must therefore be injective on this cube, even if queries are adaptive. At an all-zero safe seed, the analogous exact price is the seed length.

This is **six** bit reads at depth 161 on the two- and four-million fixtures, not five unless parity is already supplied. The independent [five-million replay by Lagrange](https://github.com/eliottcassidy2000/math/blob/af327b694ff62e649212d1824721c5bbb4390e86/research/gilbreath_cap_four_five_million_prime_prefix_and_all_prefix_certificates.md) confirms the supplied-parity result. Applied to [Fermat's eight-million replay](https://github.com/eliottcassidy2000/math/blob/aa0658523d0cab5ccf483a7c4583e9875e23c787/research/gilbreath-eight-million-prime-cap-handoff-and-first-failure.md), it is **one** bit at depth 172, rather than zero with parity supplied. All these prices assume the cap itself.

## Fixed-anchor diagnosis

Let u_j=(p_{j+1}−1)/2 mod 2 with zero-based primes p_0=2, and T the binary submask transform. At depth d, the normalized off-wall row parity is (1+S)^d u, so its left Pascal diagonal at tick t is exactly (Tu)_(d+t). This follows from absolute values disappearing modulo two and the binomial convolution. The 24-zero run in both longer replays starts at t=1,451,679, or raw t=1,451,840 at anchor 3, independently matching [Ramanujan's prime-rank replay](https://github.com/eliottcassidy2000/math/blob/b156bbe7021284588b618dda9ed27d92d4f73ebb/research/ramanujan_gilbreath_fixed_anchor_dyadic_prime_seams_20261215.md). Its surrounding odd ticks are 25 ticks apart. The run is irrelevant to the late cap-four proof. Thus the arithmetic jobs split: find the smallest global cap at the handoff, then choose a parity certificate only if that cap needs one. No uniform cap, bounded fixed-anchor gaps, or infinite Gilbreath proof follows.

## JavaScript replay

```js
function primes(n,lim){
 const S=new Uint8Array((lim>>1)+1),p=new Int32Array(n);p[0]=2;let k=1;
 for(let x=3;x<=lim&&k<n;x+=2)if(!S[x>>1]){p[k++]=x;if(x*x<=lim)for(let y=x*x;y<=lim;y+=2*x)S[y>>1]=1;}
 if(k!==n) throw Error("prime limit");return p;
}
function pas(a){a=a.slice();for(let h=1;h<a.length;h*=2)for(let lo=h;lo<a.length;lo+=2*h)
 for(let j=lo;j<Math.min(lo+h,a.length);j++)a[j]^=a[j-h];return a;}
function stats(q){let best=0,at=-1,l=0;const counts=Array(9).fill(0);
 for(let j=0;j<q.length;j++){if(q[j])l=0;else{++l;if(l>best){best=l;at=j-l+1;}for(let k=3;k<=8;k++){const B=1<<k;if(l>=B&&(j&(B-1))===B-1)counts[k]++;}}}
 return {length:q.length,best,at,counts:counts.slice(3)};}
function run(n,lim){
 const P=primes(n,lim),z=P.slice(1);
 for(let i=0;i<z.length;i++)z[i]-=P[i];let L=z.length,d=1,hit8=0,hit6=0,last=[];
 while(L>0&&d<2000){if(z[0]!==1)throw Error("wall "+d);let max=0,ix=-1;
 for(let j=1;j<L;j++)if(z[j]>max){max=z[j];ix=j;}
 if(!hit8&&max<=8)hit8=d;
 if(max<=10)last.push([d,max,ix]);
 if(max<=6){hit6=d;break;}
 for(let j=0;j<L-1;j++)z[j]=Math.abs(z[j]-z[j+1]);--L;d++;
 }
 if(!hit6)throw Error("no cap six");
 const k=z.subarray(1,L).findIndex(x=>x%4===2);
 if(z.subarray(1,L).every(x=>x<=4)){
  if(k!==5 || z.subarray(1,1+k).some(Boolean))throw Error('cap-four seed');
 }
 const q=pas(Uint8Array.from(z.subarray(1,L),x=>(x>>1)&1)),raw=pas(Uint8Array.from(P.subarray(1),x=>(x>>1)&1));
 for(let i=0;i<q.length;i++)if(q[i]!==raw[i+d])throw Error("parity "+i);
 return {n,lastPrime:P[n-1],hit8,hit6,last:last.slice(-10),q:stats(q),raw:stats(raw)};
}
for(const [n,lim] of [[10000,104729],[1000000,15485863],[2000000,32452843],[4000000,67867967]]) console.log(run(n,lim));
```
