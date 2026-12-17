# A 64-phase Frobenius clock separates deep repair from universal repair

This extends the [32-phase 97² census](https://github.com/eliottcassidy2000/math/blob/a7a661e4d5848da60da896ccbcb7e015233270ef/research/lonely-runner-32-phase-97-square-hidden-defect-law.md), the [32-phase cubic repair](https://github.com/eliottcassidy2000/math/blob/9908d7563445c9a473a4cca73c5b4c889c9ba524/research/lonely-runner-32-phase-universal-cubic-span-five.md), and the [Kleene/CRT certificate work](https://github.com/eliottcassidy2000/math/blob/7c3f57b6122e36780b9c27986fcacb132ccd58e0/research/lonely-runner-kleene-crt-tensor-certificate-and-rank-obstruction.md).

**Result.** At width n=64D, D a power of two, the 193-primary pair-bank defect has exponent at most 193³, and this is attained at every width. For independent uniform half-signs the *entire group* on the exponent-193³ event is either
```
(Z/193³)^D ⊕ (Z/193)^D   with probability 32 (64 / 2^32)^D,
(Z/193³)^D               with probability 32 [(384 / 2^32)^D − (64 / 2^32)^D].
```
Both are unconditional probabilities summed over the 32 primitive roots. The adjacent triple (0,D,2D) repairs the whole 193-primary defect whenever 193³ occurs. But **no single stride-D triple** repairs every mask at 193, not even on the short clock. These are statements about the signed-bank model, not physical runner speeds, and not a margin theorem.

## Local ring and recursive certificate

Write f(X)=sum eps_j X^j, j<n/2, for the first half of the antiperiodic mask eps_(j+n/2)=-eps_j. The [pair-bank presentation](https://github.com/eliottcassidy2000/math/blob/860b65c2936249ef1f35962f7d26f5f9033c26f0/research/lonely-runner-dyadic-pair-cokernel-and-escaping-primes.md) identifies the odd cokernel as the quotient presented by multiplication by f in the primitive clock factor. Here that factor is X^(32D)+1. Over Z_193 it splits as the product of the 32 rings Z_193[X]/(X^D−eta) for primitive 64th roots eta. Each factor is an unramified DVR of degree D: every root of X^D−eta mod 193 has order 64D, and v2(193^j−1)=6+v2(j). Thus its extension degree is D. In the free power basis, write f=sum_(r<D) X^r f_r(X^D). On the eta block its valuation is min_r v_193(f_r(eta)); independent basis vectors prevent cancellation of the first nonzero digit.

This is also a binary recursion on a marked arithmetic tensor. Split into even and odd powers at each doubling of D; taking the minimum on the two child valuations is exact. For a threshold e take a bit at each leaf recording divisibility by 193^e and contract the marked dyadic tree by AND at each internal node. Keep the root address throughout: taking AND after forgetting which root a slice lost can manufacture a defect. If the verifier is required to emit and use its own program index, [Kleene's recursion theorem](https://doi.org/10.2307/2267778) supplies that index for the total compiler. The base certificate and strict halving supply correctness and termination independently; the program fixed point does not supply integral transport or global arithmetic descent.

## Short clock census and lifting the two types

Use the root 11 mod 193. The table below is counts **at least** the indicated valuation out of 2^32 masks:
```
e        1         2       3     4
count    22253568  115712  384   0
```
Odd-power reindexing is a signed permutation of mask bits and transports the result to each primitive root. For radix 193 precision e, use m=193^e and the Hensel root z mod m. If plus positions are P, f(z)=0 iff twice the weighted sum on P equals the sum of all 32 weights. Split P into its two 16-position halves; enumerate 2^16 sums in each half and count complementary pairs with multiplicity. This check recovers the actual 384 masks at depth three and requires only two 16-bit tables per precision, not 2^32 mask trials.

Signed rotation multiplies each evaluation by a root unit and acts freely in 64-cycles (the 32nd power negates the mask, and every nontrivial subgroup of C64 contains that element). The depth-three masks at the reference root form exactly six rotation orbits. Five orbits lose only that root. The sixth, represented by the 32-bit mask 80319316, also loses root 11^13 at depth exactly one. Bits are indexed from zero and set bits mean plus. Under odd-power reindexing the shallow root is always the 13th power of the deep root. In particular the deep events at distinct roots are disjoint: a single short mask never loses two roots to depth three. At width D a deep root requires all D slices to be among the 384, and its accompanying shallow root survives exactly when all D are among the 64 in the sixth orbit. This proves both probabilities and the exact group on that event. Repeating any deep short slice realizes exponent 193³ at all widths.

## The cubic distinction

For short shift pattern (0,a,b), the cubic reads eps_j eps_(j+a) eps_(j+b), with signed wrap. A stride-D pattern takes exactly this read separately in every slice; it does not permute the address r. For (0,1,2) the finite certificate tests all six deep orbit representatives, all odd dilations of the two nonzero shifts, and both possibly lost roots. Odd dilation covers all primitive root transports, signed rotation does not change vanishing, and the cubic is a unit at every lost block in the deep event. Translation of the three shifts is only multiplication of the cubic evaluation by a unit.

For full universality, normalize the first shift to zero and take 0<a<b<64. A pair of opposite shifts differs by 32 and collapses the cubic to a signed singleton, so it cannot repair a zero. The remaining 1,860 patterns each have an explicit short-mask obstruction at the *same* root 11, found by scanning mask integers through 448294. In particular mask 2016 defeats the adjacent triple. Repeating each counterexample slice rules out universality at every width. The tetrahedral-looking change in the local exponent (one, two, three in the three published examples) therefore does not justify extrapolating either the exponent or the existence of a universal cubic to the next clock.

## Exact replay (standalone JavaScript)

```js
const p=193, root=11, B=65536;
const mod=(x,m)=>(x%m+m)%m;
function pow(x,n,m){
 let a=BigInt(x), y=1n, M=BigInt(m);
 for(;n;n>>=1,a=a*a%M)if(n&1)y=y*a%M;
 return Number(y);
}
function weights(z,m){
 const w=[1];
 for(let j=1;j<32;j++)w.push(Number(BigInt(w.at(-1))*BigInt(z)%BigInt(m)));
 return w;
}
function target(w,m){let t=mod(w.reduce((a,b)=>a+b,0),m);return (t+(t%2)*m)/2;}
function halves(w,m){
 const a=[0];
 for(let j=0;j<16;j++)for(let i=0;i<2**j;i++)a[i+2**j]=(a[i]+w[j])%m;
 return a;
}
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
function check(a,b){if(!same(a,b))throw Error(JSON.stringify([a,b]));}
function census(z,m,keep){
 const w=weights(z,m), s=target(w,m), L=halves(w.slice(0,16),m), R=halves(w.slice(16),m);
 const buckets=new Map();
 R.forEach((v,i)=>{
  if(keep){if(!buckets.has(v))buckets.set(v,[]);buckets.get(v).push(i);}
  else buckets.set(v,(buckets.get(v)??0)+1);
 });
 let n=0,masks=[];
 L.forEach((v,i)=>{
  const a=buckets.get(mod(s-v,m));
  if(a!==undefined){if(keep){n+=a.length;for(const j of a)masks.push(i+B*j);}else n+=a;}
 });
 return [n,masks];
}
const zs=[root,36295,3947440,1312355814];
zs.forEach((z,i)=>{
 const m=p**(i+1);
 check(pow(z,32,m),m-1);if(i)check(z%p**i,zs[i-1]);
});
const c=zs.map((z,i)=>census(z,p**(i+1),i===2));
check(c.map(x=>x[0]),[22253568,115712,384,0]);
const sign=(x,j)=>(x>>>(j&31)&1?1:-1)*(j&32?-1:1);
function ev1(x,w){let t=0;for(let j=0;j<32;j++)t+=sign(x,j)*w[j];return t;}
function ev3(x,a,b,w){
 let t=0;for(let j=0;j<32;j++)t+=sign(x,j)*sign(x,j+a)*sign(x,j+b)*w[j];return t;
}
const odd=Array.from({length:32},(_,i)=>2*i+1);
const w2=odd.map(r=>weights(pow(zs[1],r,p**2),p**2));
const w=w2[0].map(z=>z%p);
const reps=new Map();
for(const x of c[2][1]){
 let y=x, lo=x;
 for(let j=0;j<63;j++){y=((y<<1)|((y>>>31)^1))>>>0;lo=Math.min(lo,y);}
 const others=odd.slice(1).filter(r=>ev1(x,w2[(r-1)/2])%p===0);
 for(const r of others)if(ev1(x,w2[(r-1)/2])%p**2===0)throw Error("double");
 if(reps.has(lo))check(reps.get(lo),others);else reps.set(lo,others);
}
const list=[...reps].sort((a,b)=>a[0]-b[0]);
check(list,[[21732314,[]],[49366948,[]],[70166832,[]],[74225202,[]],[80319316,[13]],[138703624,[]]]);
for(const [x,others] of list)for(const r of [1,...others])for(const u of odd)
 if(ev3(x,u,2*u,w2[(r-1)/2])%p===0)throw Error("deep");
const todo=[];
for(let b=2;b<64;b++)for(let a=1;a<b;a++)if(a!==32&&b!==32&&b-a!==32)todo.push([a,b]);
check(todo.length,1860);
let last=-1;
for(let x=0;x<=448294&&todo.length;x++){
 if(ev1(x,w)%p)continue;
 for(let i=todo.length-1;i>=0;i--){
  const [a,b]=todo[i];if(ev3(x,a,b,w)%p===0){todo.splice(i,1);last=x;}
 }
}
check([todo.length,last],[0,448294]);
check([ev1(2016,w)%p,ev3(2016,1,2,w)%p],[0,0]);
console.log("verified");
```
