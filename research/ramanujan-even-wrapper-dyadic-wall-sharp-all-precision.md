# The even nested reflected selector has exactly two dyadic ordinary-H residue classes

Start from the empty tournament and build nested mate pairs from inside out. At a step add x,y with x→every old vertex→y. The flag f=0 means x→y, f=1 means y→x. Pairing outer, inner labels gives a self-converse tournament. This is the transitive-recipient **even** reflected selector, not the odd-order center-contact selector. All counts below are ordinary Hamilton paths H, not reflection-fixed H_J.

**Theorem.** At every precision b≥4, the reachable ordinary Hamilton residues modulo 2^b are EXACTLY all residues that reduce to 1 or 5 modulo 16. Thus the known mod16 wall is the only dyadic restriction on this family when the number of pairs is allowed to grow. A constructive, finite (not just limiting) word reaches each permitted residue. This does not claim that every positive integer in those residue classes is an ordinary Hamilton count.

## 1. Integer shift compiler
Let P_r denote the unordered covers by r nonempty directed paths. Put
    F(q)=sum_r (q)_r P_r
for integer q≥0: assign all vertices to q **labeled path slots**, each allowed empty, and order each slot as a directed path. For the empty board F≡1. For a nonempty board F(0)=0, F(1)=H. The new source and sink can each be attached to any of the q slots, giving q² F(q). Reversing the outer arc x→y removes covers containing that domino as a slot by itself (q F(q-1)); covers containing y→x instead can have an old path before and after it, separately allowed empty, with the remaining q-1 slots unchanged (q F(q+1)). Therefore the exact compiler is
    U F(q)=q²F(q), V F(q)=q²F(q)+q[F(q+1)-F(q-1)].
This is the Stirling-coordinate transform of the complete differential path-cover compiler, not a claim that the ordinary H scalar closes alone.

Both U,V preserve the ring of even polynomials with integer coefficients; after a nonempty step F is divisible by q². For any even integer polynomial F, F(3)-F(1) is divisible by 8. Since F(2) is divisible by 4, both steps give F_new(2) divisible by 16 after at least two pairs. At q=1, a flag changes H by F(2) (once nonempty), an unflagged step leaves H unchanged. After the first pair H=1 and F(2)=4, so the second flag determines 1 or 5 mod16 forever. This proves necessity independently of any finite-state census.

## 2. Constructive 2-adic block
Fix b≥5, M=2^b. Treat polynomial evaluations as functions on integer residues modulo M. Padding by d=M-2 unflagged pairs is multiplication by q^(2d): it kills every even evaluation modulo M. On odd q, q^(2d+4)=1 modulo M by Euler's theorem (2d+4=2M). A preceding initial pad of M unflagged pairs also kills even q and preserves every odd evaluation. Hence starting with a seed and that initial pad gives an odd evaluation function F whose even values are zero.

Apply two successive flagged pairs and then d unflagged pairs. At odd q the first flag gives q² F(q) because its two even evaluations were zero. At even q it gives q[F(q+1)-F(q-1)]. Substituting into the second flag and multiplying by the padding factor yields the odd-function operator T=I+E:
```
E F(q)= q^-3 [(q+1)(F(q+2)-F(q))+(q-1)(F(q-2)-F(q))].
```
It resets even evaluations to zero again, so can be repeated arbitrarily with an actual physical two-flag-plus-padding word. The denominator q³ is a unit in the 2-adic integers. This formula is exact modulo M, not an approximation to the true compiler.

## 3. Lifting lemma
On odd integers considered 2-adically, E increases uniform divisibility by at least one (all coefficients q±1 and 2q even). For every even integer polynomial F we have the much stronger first-step fact
    E F(q) ≡ E F(1) (mod 128) for all odd q,
    E F(q) ≡0 (mod16).
To prove it suffice F=q^(2a). Expand both shifted powers by the binomial theorem. Contributions from powers of the shift 1 and 2 combine to 16 a² q^(2a-4). Higher odd powers j have coefficients 2^(j+1) binom(2a,j), and higher even powers likewise 2^(j+1) binom(2a,j), multiplying even (possibly negative) powers of q. For j=3 the binomial is even; hence every higher coefficient is divisible by 16. All even Laurent powers of an odd q are 1 mod8. Thus every such term is constant mod128, including the combined first two terms. Constant monomial gives zero identically. Linearity proves the claim.

As E kills constants, E²F is divisible by 256 uniformly; consequently E^j F divisible by 2^(j+6) for j≥2. Suppose v=v2(E F(1)) is 4 or 5. For t≥0 and d0>0, let s=v2(d0). In the binomial expansion of (T^d0-I)F, the first term d0 E F has value at 1 of valuation s+v, while j≥2 terms have uniform valuation at least
    s-v2(j)+j+6 >= s+7
using binom(d0,j)=d0/j * binom(d0-1,j-1). Applying T^t preserves these higher divisibilities and changes E F only by a function divisible by 256, since E²F has that divisibility. Therefore
    v2( (T^(t+d0) F)(1) - (T^t F)(1) ) = s+v.
This is a 2-adic isometry on the orbit coordinate up to the scale 2^v. For any b>v, the 2^(b-v) consecutive t=0,...,2^(b-v)-1 give pairwise different residues, all congruent to F(1) mod 2^v. They fill that entire residue class. For b≤v the seed suffices. The argument works with exact 2-adic functions; modulo M its T is physically realized by the block in section 2.

## 4. Three seeds give both residue classes
Use seed words inside-out:
```
word     F(1)    E F(1)=2(F(3)-F(1))     valuation
0        1       16                      4
01       5       224                     5
010110   2741    11926304                5
```
The first is q²; second is q⁴+4q². The last follows by six exact applications of U or V (F(3)=5965893). Its H≡21 mod32. Thus the first orbit fills 1 mod16, and the second and third fill separately 5 and 21 mod32, whose union is 5 mod16. This proves sufficiency at every dyadic precision b≥5; b=4 follows from the first two seeds. All steps are finite and realizable; padding and repetitions use at most O(4^b) mate-pair steps. Repeated long padding is a compiler for residues, not a claim about enumerating small positive Hamilton counts.

## 5. Exact replay
For b=5,...,13 numerically replay the whole finite odd-evaluation register modulo 2^b, compare T once directly against two literal flagged steps and d unflagged steps, and check injectivity of the respective complete seed orbits. Counts for seed 0 / 01 / 010110 are:
- b=5: 2 / 1 / 1
- b=6: 4 / 2 / 2
- b=7: 8 / 4 / 4
- b=8: 16 / 8 / 8
- b=9: 32 / 16 / 16
- b=10: 64 / 32 / 32
- b=11: 128 / 64 / 64
- b=12: 256 / 128 / 128
- b=13: 512 / 256 / 256
All are exact modular arithmetic. At b=13 every permitted residue (1024 of 8192) is attained by this compiler. The proof for arbitrary b is the uniform divisibility/lifting argument, not an extrapolation of these checks.

Replay code:
```js
function liftcheck(b){const M=2**b,N=M/2,mod=x=>((x%M)+M)%M;function inv(q){let a=q,x=1,r=M,y=0;while(r){let t=Math.floor(a/r);[a,r]=[r,a-t*r];[x,y]=[y,x-t*y]}return mod(x)}let iq=Array.from({length:N},(_,i)=>mod(inv(2*i+1)**3));function pow(q,a){let x=1;while(a){if(a&1)x=mod(x*q);q=mod(q*q);a>>=1}return x}function get(w){let f=Array(M).fill(1);for(let bit of w)f=f.map((v,q)=>mod(q*q*v+(bit?q*(f[(q+1)%M]-f[(q+M-1)%M]):0)));return f}
let result=[];for(let [w,tar,v] of [[[0],1,4],[[0,1],5,5],[[0,1,0,1,1,0],21,5]]){let f0=get(w),f=f0.filter((_,i)=>i%2),H=new Set(),T=2**Math.max(0,b-v),K=2**Math.min(b,v);for(let t=0;t<T;t++){if(f[0]%K!==tar%K||H.has(f[0]))throw Error('saturation');H.add(f[0]);f=f.map((z,i)=>{let q=2*i+1;return mod(z+iq[i]*mod((q+1)*(f[(i+1)%N]-z)+(q-1)*(f[(i+N-1)%N]-z)))})}
 // verify literal two flags and exponent padding as operator once; even reset, pad d=2^b-2
 let a=f0.map((v,q)=>q%2?v:0);for(let c=0;c<2;c++)a=a.map((z,q)=>mod(q*q*z+q*(a[(q+1)%M]-a[(q+M-1)%M])));a=a.map((z,q)=>mod(z*pow(q,2*(M-2))));let prev=f0.filter((_,i)=>i%2);for(let i=0;i<N;i++){let q=2*i+1,z=prev[i],out=mod(z+iq[i]*mod((q+1)*(prev[(i+1)%N]-z)+(q-1)*(prev[(i+N-1)%N]-z)));if(a[q]!==out||a[q-1])throw Error('literal block')}result.push({seed:w.join(''),count:H.size,base:tar,v})}
return {b,M,result}}
```

## Archive synthesis
- [Reflected-selector two-cut and packing formula](https://github.com/eliottcassidy2000/math/commit/31aafba64b4b1e915b016eb2e0e00e99d21079f9) separates ordinary H from H_J, and gives the mirror-overlap mod8 statistic on all even self-converse boards. Here the stronger nested-wall residue image is fully saturated at every higher dyadic level.
- [All-copy Stirling gap bank](https://github.com/eliottcassidy2000/each-problem/commit/6515ee7ca79dd9f1dc2026709b1b69363f62d864) uses falling-factorial moments to preserve labeled path allocations. The same coordinate transform here turns a differential path-cover operator into a finite shifted-evaluation operator.
- [Self-converse center selector](https://github.com/eliottcassidy2000/math/blob/main/research/tournament-odd-self-converse-center-linear-mod4-selector.md) retains a separate odd-center contact sidecar. The present even construction cannot be blindly transferred there.
- [Reflected tiling information law](https://github.com/eliottcassidy2000/math/commit/3aeb5edf0aa533ec6b349db91a2c0c5357431c92) describes a probability law for reflected paths, whereas this is a pointwise ordinary-H residue realization.

No unrestricted Chan–Pak, nontrivial ordinary count coverage within intervals, or prime infinitude follows.

## 6. Improvement: logarithmic padding, two seeds, common order O(b 2^b)

It is unnecessary to make the odd-sample multiplier **exactly** the identity. Choose initial pad L0=2 ceil(b/4) (even and at least b/2); after each two-flag block choose L=4 ceil((ceil(b/2)+2)/4)-2 (at least b/2 and L+2 divisible by 4). Thus even values are killed mod 2^b at each boundary, but the odd-sample operator is now
    T'=R(I+E), R(q)=q^(2L+4), D=R-1, Delta=T'-I=D+R E.
Since 2L+4 is a multiple of 8, D is uniformly divisible by 32 on odd q. Delta increases uniform divisibility by at least one. For any even integer polynomial F with v2(E F(1))=4, Delta F(1)=E F(1) (R(1)=1), and Delta²F is uniformly divisible by 64:
- D²F divisible by 1024;
- D R E F divisible by 32*16;
- R E D F divisible by 64 because E gains at least one;
- R E R E F = R E² F + R E D E F, divisible by 256 by the preceding E² estimate and the D and E factors.

Consequently Delta^j F is divisible by 2^(j+4) for j≥2. As before, for d0>0 with s=v2(d0), every term beyond the linear one in the binomial expansion has valuation ≥s-v2(j)+j+4≥s+5. Applying earlier iterates to the linear term changes it only by the more divisible Delta² F. Thus
    v2( (T'^(t+d0)F)(1)-(T'^t F)(1) )=4+v2(d0).
This is the same exact isometry with only O(b) physical padding, not O(2^b).

Use the simpler two seeds 0 and 010. Before padding their (F(1),F(3)) are (1,9) and (5,1053): for 010 the polynomial is q^6+4q^4. Both E F(1)=2(F(3)-F(1)) have valuation 4. Multiplication by q^(2L0) does not alter F(1) and preserves F(3) modulo 16 since L0 is even; hence the padded seed still has valuation exactly 4. Each sequence of 2^(b-4) iterates covers its entire allowed mod16 class. Append unflagged outer pairs to any shorter board, which leaves H unchanged, to put both families at a common order. The number of mate pairs needed is at most
    3+L0+(2^(b-4)-1)(L+2)=O(b 2^b).
This improves the initial O(4^b) construction for all precisions. The unpadded repeated-flag search [finite replay through 2^19](https://github.com/eliottcassidy2000/each-problem/commit/c6d66459c7ec2b5d60edaa65636e91df07e57e56) suggests a further O(2^b) order without padding, but does not prove the eventual lift; the current logarithmic-padding theorem is unconditional.

Replay of the short block, checking both full seed orbits and comparing the first block against literal U,V:
- b=5: initial pad 4, repeat pad 6, attained 2+2 residues, common bound 15 pairs.
- b=6: initial pad 4, repeat pad 6, attained 4+4 residues, common bound 31 pairs.
- b=7: initial pad 4, repeat pad 6, attained 8+8 residues, common bound 63 pairs.
- b=8: initial pad 4, repeat pad 6, attained 16+16 residues, common bound 127 pairs.
- b=9: initial pad 6, repeat pad 6, attained 32+32 residues, common bound 257 pairs.
- b=10: initial pad 6, repeat pad 6, attained 64+64 residues, common bound 513 pairs.
- b=11: initial pad 6, repeat pad 6, attained 128+128 residues, common bound 1025 pairs.
- b=12: initial pad 6, repeat pad 6, attained 256+256 residues, common bound 2049 pairs.
- b=13: initial pad 8, repeat pad 10, attained 512+512 residues, common bound 6143 pairs.

```js
function lift(b){let M=2**b,N=M/2,mod=x=>((x%M)+M)%M, L0=2*Math.ceil(b/4),L=4*Math.ceil((Math.ceil(b/2)+2)/4)-2;function inv(q){let a=q,x=1,r=M,y=0;while(r){let t=Math.floor(a/r);[a,r]=[r,a-t*r];[x,y]=[y,x-t*y]}return mod(x)}function pow(q,a){let x=1;while(a){if(a&1)x=mod(x*q);q=mod(q*q);a>>=1}return x}let iq=Array.from({length:N},(_,i)=>mod(inv(2*i+1)**3)),R=Array.from({length:N},(_,i)=>pow(2*i+1,2*L+4));let ret=[];for(let [word,target] of [[[0],1],[[0,1,0],5]]){let a=Array(M).fill(1);for(let flag of word)a=a.map((z,q)=>mod(q*q*z+flag*q*(a[(q+1)%M]-a[(q+M-1)%M])));a=a.map((z,q)=>mod(z*pow(q,2*L0)));let f=a.filter((_,i)=>i%2),h=new Set();function step(f){return f.map((z,i)=>{let q=2*i+1;return mod(R[i]*mod(z+iq[i]*mod((q+1)*(f[(i+1)%N]-z)+(q-1)*(f[(i+N-1)%N]-z))))})}let next=step(f);for(let c=0;c<2;c++)a=a.map((z,q)=>mod(q*q*z+q*(a[(q+1)%M]-a[(q+M-1)%M])));a=a.map((z,q)=>mod(z*pow(q,2*L)));for(let i=0;i<N;i++)if(a[2*i]||a[2*i+1]!==next[i])throw Error('literal');for(let t=0;t<M/16;t++){if(f[0]%16!==target||h.has(f[0]))throw Error('bad lift');h.add(f[0]);f=step(f)}ret.push(h.size)}return {b,L0,L,ret,pairBound:3+L0+(M/16-1)*(L+2)}}
```
