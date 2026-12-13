# The two-rotation prime-cofactor window through 14,859,700

**Scoped all-order result.** Suppose a tournament has H=7p directed Hamilton paths, with p≥11 prime and p≤14,859,700. If an order-seven automorphism has at least two nontrivial orbits, then it has exactly two. The following complete list gives the possible strong component containing the moving vertices (the rest is transitive padding):

| Size of strong component | Possible p |
|---:|---|
| 14 | 2,158,693; 2,163,467; 3,513,421; 3,520,009; 3,550,843 |
| 15 | 9,777,541; 11,532,043; 11,559,307 |
| 16 | 9,960,169 |

In particular the least prime quotient with a fixed vertex distinguishing the two moving blocks is 9,777,541 **even allowing larger boards**. The new 16-vertex pair is p=9,960,169 and 7p=69,721,183. This extends the [4,375,255 all-order window](https://github.com/eliottcassidy2000/math/blob/4a952c0e8805c69be9e06fd88e2e01cf83e78b82/research/fermat_chan_pak_five_cofactors_two_moving_orbits_all_order_20261213.md). The five bare values originate in the [mixed-seam archive](https://github.com/eliottcassidy2000/math/blob/f16281faad9c430dd66f9fc121fedc9c39c9dfd8/05-knowledge/results/paley21_quintic_ports_20261203/paley_orbits.cpp); [the earlier paired enumeration](https://github.com/eliottcassidy2000/math/commit/d72bbf49b2292bc2b9bd80a458663aed708840de) gives their lower endpoints. This makes no claim on unrestricted Chan–Pak.

## Proof: retain the first nonuniform contact

Call the two rotating blocks A and B. A fixed vertex is uniform to each separately. If every cross-bank between moving orbits is uniform, two independent rotations give 49 automorphisms acting freely on ordered paths, impossible. A mixed pair U is strong and has H≥4,698,337 by the bare census. If a third rotating block exists, its induced path count is at least 175. The [path-shuffle product bound](https://github.com/eliottcassidy2000/math/blob/f16281faad9c430dd66f9fc121fedc9c39c9dfd8/session196/orbit-spectrum/PROOF.md) gives H≥822,208,975. Thus there are just two moved orbits. The strong component W containing U is invariant under the rotation, and H(W)/7>1 is an integer. Since Hamilton counts multiply over ordered strong components and p is prime, every other component has count one, hence is a singleton.

If every fixed vertex sees A and B alike then U is homogeneous. Its contracted vertex lies on no directed triangle precisely when its strong component is a singleton: absence of a centered triangle forces every in-neighbor to beat every out-neighbor. If the contracted vertex does lie on a directed triangle, the 16-vertex induced host contains at least [147,145,481 paths by the complete two-run comparison](https://github.com/eliottcassidy2000/math/commit/879d29002788388de442b19796e4fc05335d0144), already beyond the cutoff. So the homogeneous cases simply give the archived 14-vertex row.

Otherwise let x be a fixed vertex that distinguishes the two blocks. Then V=U+x is strong, and its cofactor has minimum 2,916,837 by the one-fixed-vertex census. To enlarge it inside W, retain the first vertex y with both an incoming and an outgoing arc to V. Then Y=V+y is strong. The older [positive induced-extension gap](https://github.com/eliottcassidy2000/math/blob/a89fb92bd5dc05b2d1bd8d96ae47a1144d1ee938/05-knowledge/results/session214_chan_pak_combined_proof_20261107/README.md#1-a-constructive-shuffle-closes-the-general-extension-bound) gives H(Y)≥(3H(V)+1)/2. The strict-growth hypothesis holds for proper strong enlargement by the [induced strong-extension result](https://github.com/eliottcassidy2000/math/blob/f16281faad9c430dd66f9fc121fedc9c39c9dfd8/session196/orbit-spectrum/PROOF.md). It follows that any Y in range must have base H(V)/7≤9,906,466. Of the 576 choices for V up to the first normalization below, 64 pass this filter. Since y is fixed, it gives one sign for each of A,B,x. The all-same masks are not strong enlargements; the other six yield 384 tests. The exact minimum H(Y)/7 of these tests is 9,906,467. In particular, if W properly contains Y then another use of the induced-extension gap forces H(W)/7≥14,859,701. Thus W=Y in this case.

It remains to show we did not miss a large W by insisting on an intermediate strong Y. If W properly contains V but no added vertex has mixed arcs to V, each added vertex is entirely before or entirely after V in the arc relation. Strong connectivity requires both classes, and an arc from the class beaten by V to the class beating V. Those endpoints with V form a directed triangle with V as a homogeneous 15-vertex module. Concatenating in its three one-run skeletons gives 3H(V), and cutting at any of the 14 gaps of a Hamilton path of V gives 14H(V) different two-run skeleton realizations. So H(W)≥17H(V)≥347,103,603, exceeding the cutoff. This is the needed alternative to the intermediate strong Y.

## Witness encoding and reproduction

Within a bank use Z/7 differences chosen one each from ±1,±2,±3, and let an internal mask flip the indicated positive differences. Independently shifting the two origins rotates the cross mask, so only the least binary rotation of the cross mask is needed. A common nonzero multiplier of coordinates normalizes the first bank to one of the masks 0 (carousel) and 4 (Paley); all eight possibilities are kept in the second bank. The cross bit d denotes A_i→B_(i+d). A 15-vertex mask has mode true for A→x→B, false for B→x→A. The three bits for the 16th vertex y encode y→A, y→B, y→x, respectively.

| p | first mask | second mask | cross | mode | y mask |
|---:|---:|---:|---:|:---:|---:|
| 9,777,541 | 0 | 0 | 1 | true | – |
| 11,532,043 | 4 | 3 | 3 | false | – |
| 11,559,307 | 0 | 4 | 3 | false | – |
| 9,960,169 | 4 | 6 | 63 | true | 3 |

The older [F1 separator formula](https://github.com/eliottcassidy2000/math/blob/acd0a9d8bd7e05640060f71fb3bcaa4c2208c162/05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/POLYGON_COMPLETION_AND_PRIME_COUNTS.md#compressed-digit-witnesses) supplies separate lower witnesses at addresses (1,8628156), (53,209456), (7,1215999), (1,6455087) in the displayed order. This uses the actual algebra of two-apex path addresses, not an assumption that dividing by the rotation gives a smaller tournament.

The exact replay below uses ordered-endpoint subset DP. For the first two stages the diagonal rotation lets us count single-start representatives at A₀ and B₀, plus one seventh of the fixed-start paths when x exists. At most 16! permutations enter any count, so the Float64 arrays represent all integers exactly. The final comparisons additionally check the arithmetic of the lower witnesses.

```js
function bare(){

const skew=b=>[1,2,3].map((x,j)=>b>>j&1?7-x:x);
const necklace=b=>Array.from({length:7},(_,i)=>((b<<i)|(b>>(7-i)))&127).every(c=>b<=c);const n=14,F=(1<<n)-1,all=new Float64Array((F+1)*n);
const pop=a=>{let c=0;for(;a;a&=a-1)c++;return c};
function ht(A,i){
 all.fill(0);all[(1<<i)*n+i]=1;
 for(let s=1;s<F;s++){if(!(s>>i&1))continue;
  for(let mm=s;mm;mm&=mm-1){const j=31-Math.clz32(mm&-mm),z=all[s*n+j];if(!z)continue;
   for(let m=A[j]&~s;m;m&=m-1){const b=m&-m;all[(s|b)*n+31-Math.clz32(b)]+=z}
  }
 }return all.slice(F*n).reduce((a,b)=>a+b);
}
const build=(D,innerA,innerB)=>Array.from({length:n},(_,i)=>{
 let a=0;for(let j=0;j<n;j++)if(i!==j){
  const d=(j-i+14)%7, s=i>=7, t=j>=7;
  if(s===t?(s?innerB:innerA).includes(d):!s?D>>d&1:!(D>>((7-d)%7)&1))a|=1<<j;
 }return a;
});
const prime=x=>{if(x<=1)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true};
const results=[];
for(const a of [0,4])for(let b=0;b<8;b++)for(let D=1;D<127;D++)if(necklace(D)){
 const A=build(D,skew(a),skew(b)),q=ht(A,0)+ht(A,7);
 results.push({a,b,D,q,prime:prime(q)});
}
return results;
}
function one(){

const skew=b=>[1,2,3].map((x,j)=>b>>j&1?7-x:x);
const necklace=b=>Array.from({length:7},(_,i)=>((b<<i)|(b>>(7-i)))&127).every(c=>b<=c);const n=15,F=(1<<n)-1,all=new Float64Array((F+1)*n);
const pop=a=>{let c=0;for(;a;a&=a-1)c++;return c};
function ht(A,i){
 all.fill(0);all[(1<<i)*n+i]=1;
 for(let s=1;s<F;s++){if(!(s>>i&1))continue;
  for(let mm=s;mm;mm&=mm-1){const j=31-Math.clz32(mm&-mm),z=all[s*n+j];if(!z)continue;
   for(let m=A[j]&~s;m;m&=m-1){const b=m&-m;all[(s|b)*n+31-Math.clz32(b)]+=z}
  }
 }return all.slice(F*n).reduce((a,b)=>a+b);
}
const build=(D,innerA,innerB,mode)=>Array.from({length:n},(_,i)=>{
 let a=0;for(let j=0;j<n;j++)if(i!==j){
  if(j===14){if((i<7)===mode)a|=1<<j;continue;} if(i===14){if((j>=7)===mode)a|=1<<j;continue;} const d=(j-i+14)%7, s=i>=7, t=j>=7;
  if(s===t?(s?innerB:innerA).includes(d):!s?D>>d&1:!(D>>((7-d)%7)&1))a|=1<<j;
 }return a;
});
const prime=x=>{if(x<=1)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true};
const results=[];
for(const a of [0,4])for(let b=0;b<8;b++)for(let D=1;D<127;D++)if(necklace(D)){
 for(const mode of [true,false]){
 const A=build(D,skew(a),skew(b),mode),q=ht(A,0)+ht(A,7)+ht(A,14)/7;
 results.push({a,b,D,mode,q,prime:prime(q)});
 }
}
return results;
}
function two(base){

function run(base){
const n=16,N=1<<n,F=N-1,d=new Float64Array(N*n);
const skew=b=>[1,2,3].map((x,j)=>b>>j&1?7-x:x);
function build(o,k){
 const A=new Uint16Array(n),a=skew(o.a),b=skew(o.b);
 for(let i=0;i<7;i++){
 for(const j of a)A[i]|=1<<((i+j)%7);
 for(const j of b)A[i+7]|=1<<(7+(i+j)%7);
 for(let j=0;j<7;j++)if(o.D>>j&1)A[i]|=1<<(7+(i+j)%7);else A[7+(i+j)%7]|=1<<i;
 if(o.mode){A[i]|=1<<14;A[14]|=1<<(i+7);}else{A[i+7]|=1<<14;A[14]|=1<<i;}
 }
 for(let i=0;i<15;i++){let x=i<7?0:i<14?1:2;if(k>>x&1)A[15]|=1<<i;else A[i]|=1<<15;}
 return A;
}
function H(A){
 d.fill(0);for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let s=1;s<F;s++)for(let m=s;m;m&=m-1){
 const i=31-Math.clz32(m&-m),v=d[s*n+i];if(!v)continue;
 for(let t=A[i]&~s;t;t&=t-1){const e=t&-t,j=31-Math.clz32(e);d[(s|e)*n+j]+=v;}
 }
 let h=0;for(let i=0;i<n;i++)h+=d[F*n+i];return h;
}
const prime=x=>{if(!Number.isInteger(x)||x<=1)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true};
const out=[];
for(const o of base)for(let k=1;k<=6;k++){let q=H(build(o,k))/7;out.push({...o,baseQ:o.q,k,q,prime:prime(q)});}
return out;
}
return run(base);
}

const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const assert=(b,m)=>{if(!b)throw Error(m)};
const r14=bare(),r15=one(),cap=14859700, eligible=r15.filter(o=>o.q<=9906466);
const r16=two(eligible);
const lows=rows=>Math.min(...rows.map(o=>o.q));
const primes=rows=>[...new Set(rows.filter(o=>o.prime&&o.q<=cap).map(o=>o.q))].sort((a,b)=>a-b);
assert(r14.length===288&&lows(r14)===671191,"bare range");
assert(r15.length===576&&lows(r15)===2916837,"one fixed");
assert(eligible.length===64&&r16.length===384&&lows(r16)===9906467,"two fixed");
assert(same(primes(r14),[2158693,2163467,3513421,3520009,3550843]),"bare prime row");
assert(same(primes(r15),[9777541,11532043,11559307]),"15-vertex prime row");
assert(same(primes(r16),[9960169]),"16-vertex prime row");
const F=n=>n<=0?1:n%2?F((n-1)/2):F(n/2)+n/2+(n/2)%2;
for(const [p,b,e] of [[9777541,1,8628156],[11532043,53,209456],[11559307,7,1215999],[9960169,1,6455087]])
 assert(b*e+F(b-1)*F(e-1)-((b%2&&e%2)?1:0)===p,"F1 lower");
console.log(primes(r14),primes(r15),primes(r16));

```
