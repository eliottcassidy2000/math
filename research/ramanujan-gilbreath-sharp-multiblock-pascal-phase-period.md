# The exact phase period of the multiblock Pascal window

**PROVED.** For k≥2 consecutive high addresses q,…,q+k−1, the family of nonzero columns of their binary subset matrix has least period in q equal to the **least power of two at least 2k−2**. This also is the least period of the unweighted shortest XOR cost table: its distance-one syndromes are exactly the columns. Thus a three-block read needs four phases, a four-block read needs eight, and a five-block read still needs only eight. The generic [finite-phase reduction](https://github.com/eliottcassidy2000/math/blob/f99ad96caf38081f63f8b14036f90e7718ae42f3/research/gilbreath-deep-three-block-pascal-and-finite-phase-lemma.md) gives an upper bound of twice the next power of two at least k. The difference here is sharpness and the exceptional one-extra-block case.

## Proof of the exact period

Let B be the least power of two at least k. Each column is the intersection of the membership tests for the set bits of its high driver address v: row q+j is admitted iff all those bits are set in q+j. Write the interval of rows in low B-digit blocks. It crosses at most one B-boundary. Lower bit tests depend only on q mod B. Higher bit tests restrict a column either to all rows, just the old side, or just the new side. The new-side test exists whenever there is a crossing; the old-side test exists exactly when the old high quotient is odd. Hence 2B is a period.

If k=B/2+1, each side of a crossing has at most B/2 rows. The largest low bit already tests exactly the old side (the left rows all have that bit and the right ones do not). Thus the old-side test is redundant and B is a period. It cannot halve again: the interval starting at 0 has only the all-rows column containing its first row. Starting at B/2 instead, the column for v=B/2 contains the first row but not the last one. This handles k=2 as well.

If k>B/2+1, take q=B/2−1. The old side contains B/2+1 rows and the new side is nonempty. The bitwise AND of the old rows is zero (they contain B/2−1 and B/2), so no nonzero v includes all of them, and v=0 cannot exclude the new side. At q+B the old-only mask is available by testing bit B. Therefore B is not a period. Since the gcd of two periods of a periodic sequence is also a period, ruling out half the known power-of-two period establishes minimality.

This is a column-family and total-mass statement. At an arbitrary deep cutoff, the least numerical representative of a column can depend on the carry length. The cited finite-phase lemma gives a lower bound in that setting, not an assertion that the full priced family is periodic at every cutoff. At depth k₀M with k₀≤B, the cheap columns are precisely those represented by v<k₀, so their pattern set depends only on the low B-phase. The same period bound is valid there.

## Four-block application to actual primes

Use M=8,192 and the actual odd-prime prefix through **492,619**. By the [aligned three-block setup](https://github.com/eliottcassidy2000/math/blob/cd24833619921bb9d1ea7a05a71343a2cf4db0b0/research/gilbreath-three-block-exact-pascal-syndrome-73087.md), the four observations in a low lane u are sums of driver bits indexed vM+u with v a submask of q+j at observation j. Price each column at one, or zero if its index lies before the depth cutoff. XOR distance gives the exact minimum for these observations alone, not the actual mass of the full right edge. Count each low lane once and use the same phase in every lane.

| Inclusive depth | 0 | 8192 | 16384 | 24576 |
|---|---:|---:|---:|---:|
| Guaranteed odd drivers after the anchor | 12085 | 9006 | 5998 | 3933 |

The high carry bit really matters. For initial high phase q≡1 mod 8 the total guarantee is **12,593**, whereas q≡5 mod 8 gives **12,085**. Treating both as phase 1 mod 4 loses the first sharper bound. At the same low offset 5,448, the two costs differ by 621. This anchor is illustrative, not a replacement for the deeper [multiblock parity budget](https://github.com/eliottcassidy2000/math/blob/e41b0f1a1160f4bb123c8d9e387f634159504cad/research/hardy-gilbreath-multiblock-pascal-tail-mass.md) or an upper bound on the actual next gap. The older [annular support argument](https://github.com/eliottcassidy2000/math/blob/7423efa7834a4d16c5e5e8abf2d62e252cb0a165/05-knowledge/results/gilbreath_prime_pascal_annular_support_erdos_20261212.md) uses disjoint high masks to force positions qualitatively; this test prices several constraints at one low address using the shared physical phase.

## Replay

```js
function g(q,k){let s=new Set;for(let j=0;j<q+k;j++){let m=0;for(let e=0;e<k;e++)if((j&(q+e))===j)m|=1<<e;if(m)s.add(m);}return [...s].sort((a,b)=>a-b)}
function table(q,k,skip=0){const d=new Uint8Array(1<<k).fill(100);d[0]=0;for(const v of g(q,k)){const t=d.slice();for(let x=0;x<d.length;x++)d[x]=Math.min(t[x],1+t[x^v]);}for(let j=0;j<skip;j++){let v=0;for(let e=0;e<k;e++)if((j&(q+e))===j)v|=1<<e;const t=d.slice();for(let x=0;x<d.length;x++)d[x]=Math.min(t[x],t[x^v]);}return d;}

function four(M=8192,L=500000){
 const sz=new Uint8Array(L+1),P=[];
 for(let i=3;i<=L;i+=2)if(!sz[i]){P.push(i);if(P.length===5*M)break;for(let j=i*i;j<=L;j+=2*i)sz[j]=1;}
 if(P.length!==5*M)throw Error("not enough primes");
 const x=Uint8Array.from(P.slice(1),(z,i)=>((z-P[i])/2)&1).reverse();
 const A=new Uint8Array(M), W=new Uint32Array(A.buffer), H=new Uint32Array(16);
 const D=Array.from({length:8},(_,q)=>Array.from({length:5},(_,k)=>table(q,4,k)));
 const minima=Array.from({length:8},()=>new Int32Array(5).fill(1<<30));let gain=[-1];
 function direct(s){let a=new Uint8Array(M);for(let j=0;j<M;j++)for(let h=0;h<4;h++)a[j]|=x[s+h*M+j]<<h;
 for(let k=1;k<M;k*=2)for(let j=0;j<M;j++)if(j&k)a[j]^=a[j-k];return a;}
 A.set(direct(0));
 for(let s=0;s<M;s++){
  H.fill(0);for(const y of A)H[y]++;
  let cost=(q,k)=>D[q][k].reduce((a,b,i)=>a+b*H[i],0);
  for(let q=0;q<8;q++)for(let k=0;k<5;k++)minima[q][k]=Math.min(minima[q][k],cost(q,k));
  const delta=cost(1,0)-cost(5,0);if(delta>gain[0])gain=[delta,s,cost(1,0),cost(5,0)];
  if(s%997===0||s===M-1)if(!direct(s).every((x,i)=>A[i]===x))throw Error("update");
  if(s===M-1)break;
  let hi=A[M-1];for(let j=0;j<4;j++)hi^=(x[s+j*M]^x[s+(j+1)*M])<<j;
  for(let j=0;j<W.length-1;j++)W[j]^=(W[j]>>>8)|(W[j+1]<<24);
  W[W.length-1]=((W[W.length-1]^(W[W.length-1]>>>8))&0x00ffffff)|(hi<<24);
 }
 const floor=Array.from({length:5},(_,j)=>Math.min(...minima.map(x=>x[j])));
 return {prime:P.at(-1),floor,phases:minima.map(x=>[...x]),gain};
}

for(let k=2;k<=10;k++){
 let p=1;while(p<2*k-2)p*=2;
 for(let q=0;q<256;q++)if(g(q,k).join()!==g(q%p,k).join())throw Error("period");
 if(!Array.from({length:p/2},(_,q)=>q).some(q=>g(q,k).join()!==g(q+p/2,k).join()))throw Error("minimal");
}
const r=four();
if(r.prime!==492619||r.floor.join()!=="12085,9006,5998,3933,0"||
   r.phases[1][0]!==12593||r.phases[5][0]!==12085||r.gain.join()!=="621,5448,12804,12183")
 throw Error(JSON.stringify(r));
```
