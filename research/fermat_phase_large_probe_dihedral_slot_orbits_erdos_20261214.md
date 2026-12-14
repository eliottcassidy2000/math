# The large Fermat phase probe has exactly dihedral response symmetry

At the prime 274177 in the [two-prime phase decoder](https://github.com/eliottcassidy2000/math/blob/1f0b14377aef44453e1610abb91c94a95929fd05/research/fermat_quadratic_probe_masks_exact_minimal_period_20261214.md), erase the phase and raw-slot labels from the full binary response table. **The 64 phase rows recover their cyclic order up to dihedral symmetry, and every raw slot has a different 64-bit response word.** The exact row-and-column automorphism group therefore has order 128. This gives an exact symmetry quotient for the large-prime part of the fixed-bank search. It does not improve the [20 adaptive reads on the original 31 slots](https://github.com/eliottcassidy2000/math/blob/5f1f16b8c3f3e43eca69ae608d954a940086eb63/research/ramanujan_fermat_phase_twenty_adaptive_reads_20261214.md) or prove that 19 reads are impossible.

## A multiplicative rotation and a reciprocal reflection

Write t=n−8 modulo 64, c=2^19 modulo p, and x=c·4^t k for raw slot k. Since 2 has order 128, the other coefficient in the probe is already 1. The response is the square test on g(x)=x²+4x+2, with zero counted as a square. Multiplying the slot by 4 advances t by one. At a nonzero x,
```text
g(2/x) = (2/x²) g(x).
```
The factor 2/x² is a nonzero square in this field (p≡1 mod 8), so this identity preserves the response, including zeros. Thus raw slot k maps to K/k, with K=2/c²=129002, to reflect phase t to −t. The constant slot 0 is fixed separately. These are symmetries of the whole probe, not assumptions about an individual selected slot bank.

There are 4,284 nonzero rotation orbits, each of length 64. For each of the 64 reflections 4^j K/k there are exactly two fixed slots (solve k²=4^j K); a slot cannot be fixed by two different reflections. Hence the nonzero slots split into 2,141 dihedral orbits of size 128 and two orbits of size 64. The replay also verifies that these are the word orbits: no two of all 274,177 slots collide as binary columns. Every nonzero column has temporal period 64; the nonzero weights range from 17 to 47.

## The cyclic order is intrinsic

Rotations imply that the Hamming distance of two full phase rows depends only on the difference modulo 64 up to sign. The exact computation of the 32 possible nonzero distances gives 137152 at difference ±1, and never at any other difference. Joining exactly the row pairs at that distance therefore recovers the 64-cycle. Any row permutation respecting the response table is in its dihedral group; column injectivity makes the extending column permutation unique. The two displayed moves realize all 128 possibilities. Even if global per-row bit flips are permitted, none can accompany such a coordinate permutation: every row has the same strict majority, (p+1)/2 ones, and flipping that row reverses its majority.

This uses the [pair-shell reconstruction distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/6818b86591ea555450f05c0f7b5658c44a85256d/abstract-concepts/pair-shell-two-trace-certificate.md): a distance can recover an intrinsic graph even where the raw incidence labels have been erased. The reciprocal move is elementary here; it does not transfer a finite phase result to primality.

## Quotient for the 21+10 fixed-bank problem

Against the existing 21 small-prime slots, the [distance matrix](https://github.com/eliottcassidy2000/math/commit/9a622e315a5211d636b1107b7a64351f76156ce4) requires distance three inside each mod-four class on the large-prime side, at least two across the weak pair {1,3}, and at least one across other pairs. Even phase shifts and their compositions with reflection preserve these requirements. Their subgroup has order 64. Any odd-sized bank of nonzero slots has subgroup orbit size **64 or 32**: its stabilizer cannot contain a nonidentity even rotation since that would partition the bank into even cycles, and it cannot contain two reflections since their product is such a rotation. Only the 64 nonzero raw slots fixed by some reflection in this subgroup can supply the fixed slot of an odd reflection-invariant bank. This quotient concerns the fixed-bank distance criterion with the small bank held fixed; it does not assert an automorphism of the full two-prime adaptive game.

## Exact replay

```js
function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}

const p=274177,C0=sqpow(2,19,p);
const sq=new Uint8Array(p);for(let x=0;x<p;x++)sq[x*x%p]=1;
const G=Array.from({length:64},(_,t)=>sqpow(4,t,p));
const L=new Uint32Array(p),H=new Uint32Array(p);
for(let t=0;t<64;t++){let q=C0*G[t]%p,T=t<32?L:H;for(let k=0,z=2;k<p;k++,z=(z+q)%p)if(sq[(z*z%p-2+p)%p])T[k]|=1<<(t%32);}
const inv=new Uint32Array(p);inv[1]=1;for(let k=2;k<p;k++)inv[k]=(p-Math.floor(p/k)*inv[p%k]%p)%p;
const mul=2*inv[C0]%p*inv[C0]%p;
const bit=(k,t)=>((t<32?L[k]:H[k])>>>(t%32))&1;
const seen=new Set(), weight=new Map(),period=new Map();
let fixed=0;
for(let k=0;k<p;k++){
 const key=L[k]+":"+H[k];
 seen.add(key);const w=pop(L[k])+pop(H[k]);weight.set(w,(weight.get(w)||0)+1);
 let d=1;for(;d<64;d*=2){let good=true;for(let j=0;j<64;j++)if(bit(k,j)!==bit(k,(j+d)&63)){good=false;break;}if(good)break;}
 period.set(d,(period.get(d)||0)+1);
 if(k){
  const u=4*k%p,v=mul*inv[k]%p;
  if(k===v)fixed++;
  const l=((L[k]>>>1)|(H[k]<<31))>>>0,h=((H[k]>>>1)|(L[k]<<31))>>>0;
  if(L[u]!==l||H[u]!==h)throw Error("rotation");
  for(let t=0;t<64;t++)if(bit(v,t)!==bit(k,(-t)&63))throw Error("reflection");
 }
}
let orbits=new Map(),mark=new Uint8Array(p);
const canon=new Map();
for(let k=1;k<p;k++)if(!mark[k]){
 let v=k,n=0,C=new Set();
 do{const r=mul*inv[v]%p;for(const i of [v,r])if(!mark[i]){mark[i]=1;n++;}
    C.add(L[v]+":"+H[v]);C.add(L[r]+":"+H[r]);v=4*v%p;}while(v!==k);
 orbits.set(n,(orbits.get(n)||0)+1);canon.set(n,(canon.get(n)||0)+C.size);
}

const dists=Array.from({length:33},(_,i)=>{let d=0;for(let k=0;k<p;k++)d+=bit(k,0)^bit(k,i);return d;});

if(C0!==250111||mul!==129002||seen.size!==p||fixed!==2||
   period.size!==2||period.get(1)!==1||period.get(64)!==p-1||
   orbits.size!==2||orbits.get(64)!==2||orbits.get(128)!==2141||
   weight.get(17)!==128||weight.get(47)!==128||
   dists[1]!==137152||dists.filter(x=>x===137152).length!==1)
 throw Error('unexpected response geometry');
console.log({dists,orbits:[...orbits],distinct:seen.size});

```
