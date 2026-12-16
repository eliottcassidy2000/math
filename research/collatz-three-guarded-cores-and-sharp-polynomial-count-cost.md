# Three guarded Collatz cores at one trit each, and the polynomial cost of counting binary cores

Two separate follow-ups to the [guarded-block ternary decoder](https://github.com/eliottcassidy2000/math/blob/87920c651e502d1430c9f770790c353057257154/research/collatz-growing-ternary-mark-decodes-guarded-blocks-without-seed.md) and the [nonlinear checkpoint question](https://app.slack.com/archives/C0CR5PHT4LR/p1797394366983439). All statements apply to named finite packet families, not an escaping orbit.

## Three possible cores, one new distinguishing trit per packet

Write an odd-to-odd hop of height x on sign s as (3x+s)/2^a. Use any of three length-two cores with the same total halving depth six:
```
(1,5), (3,3), (5,1).
```
Their maps are (9x+s c)/64 with c=5,11,35 respectively. The normalized increments (c−5)/3 are 0,2,10, distinct modulo three. Every pair of cores therefore differs at valuation exactly one, with no dependence on the input. If a packet has a fixed buffer of t_i one-halving odd hops after its core, its first distinguishing slot at the end of a list is
```
1+t_i + sum of (2+t_l) over packets l after i .
```
The slots are strictly decreasing with the packet index (consecutive differences are t_i+2). The old seed begins at valuation R=sum_i(2+t_i), exactly one above the oldest slot. Hence an end read modulo 3^R distinguishes all ternary strings, without knowing the seed: peel the latest differing digit, subtract its chosen carry, and continue. Each named core uses one *distinguishing* trit; the physical register also contains the gaps between slots. One trit cannot distinguish more than three choices. Reducing to 3^(R−1) loses the oldest one, so this finite-family precision is sharp.

Both signs have positive genuine trajectories with any fixed choice list: inverse parity cylinders prescribe one residue modulo a power of two, with infinitely many large positive representatives. If the starting table has the mod-three mark, all hop depths in these cores are odd, so the mark is retained by the known persistent-seam law; the one-halving buffers also retain it. To arrange an entire finite segment above its initial bare multiplier, put a sufficient first run of one-halving odd hops and take all subsequent buffers at least five: each macro then has multiplier greater than one and a uniformly bounded initial dip. That does not force the trajectory to remain in this alphabet.

## Sharp denominator for a polynomial that presents the binary count directly

Return to the [binary A/B packet family](https://github.com/eliottcassidy2000/math/blob/595f032d0548a42157e6793d244cd3d45c1306a4/research/collatz-interior-ternary-checkpoints-exact-gap-bit-slots.md) at a checkpoint after n>=1 bits. Number the slots from shallow to deep as v_1<...<v_n. For explicit representatives the endpoint values are x_e=c+sum_i u_i·3^v_i e_i, where e_i in {0,1} and all u_i are 3-adic units. The unknown seed makes only an additional shift above v_n. Compare one polynomial F(X) over Q_3 required to return sum e_i modulo three for **every** named endpoint. (The number of broken gaps is twice this count, so an invertible factor does not change the result.)

The exact minimum degree of such a polynomial is **2^n−1**. The exact minimum D for F in 3^(−D) Z_3[X] is
```
D = sum_(i=1..n) 2^(n−i) v_i .
```
The same polynomial achieves both. This is a coefficient-denominator and degree cost for a *single polynomial direct count modulo three*, not a lower bound for general piecewise arithmetic, output encodings, or the [prime-to-six slope-one aggregation](https://github.com/eliottcassidy2000/math/blob/60196101581b2ec02bb388914d1e614b5642eae2/research/collatz-growing-wheel-aggregates-hidden-gap-count-in-one-read.md).

**Proof.** At a fixed cube point, exactly 2^(n−i) other points first differ at slot i. Hence the denominator in its Lagrange basis has valuation D. Interpolation proves the coefficient upper bound. For necessity use the monic node polynomial to reduce any proposed F to degree below 2^n without increasing its coefficient denominator. The top coefficient of the remainder is the sum of the endpoint values of F divided by the Lagrange denominators. Multiply this coefficient by 3^D and reduce modulo three. For each fixed prefix of n−1 bits, the two normalized denominators have opposite residues: signs from slots i<n occur an even number of times, and the deepest difference changes sign. Moreover the normalized unit products are the same for every prefix (each difference's leading unit is the fixed u_i up to sign). Along a deepest-bit pair the requested value increases by one; the two contributions therefore sum to the same nonzero residue for every prefix. There are 2^(n−1) prefixes, a unit modulo three, so the top coefficient has valuation exactly −D. This proves both lower bounds even when only the output modulo three is specified.

The interpolant is insensitive modulo three to any unknown shift of precision higher than v_n. At the center's own Lagrange basis element every factor becomes one plus a multiple of three. At another basis element the numerator gains the unknown shift in place of the center difference, raising the valuation by at least one. Thus this polynomial actually works on the corresponding endpoint balls, not just at one arbitrary selection of representatives. This stability does not say that evaluating a high-denominator formula by naïve reduction uses only a low-precision numerator.

The [residue-tree precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) motivates keeping the occupancies at each node. The [one-unit Vandermonde defect](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) suggests charging prefix multiplicities, the [joint Kummer and Newton-height comparison](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) suggests testing the actual leading Newton coefficient rather than an achievable bound, and [field bits versus precision bits](https://github.com/eliottcassidy2000/math/commit/17de71918c94054127340635a40dd78aac56e5e9) motivates separating output size from input precision and coefficient cost.

## Replay

```js
function inv(x,m){let a=x,b=m,u=1n,v=0n;while(b){const q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error("unit");return(u%m+m)%m;}
let ways=0;
for(let n=1;n<=6;n++){
 const t=Array.from({length:n},(_,i)=>i%3),R=t.reduce((z,x)=>z+2+x,0),m=3n**BigInt(R),vary=[5n,11n,35n];
 const I2=inv(2n,m),I64=inv(64n,m);
 for(const s of [1n,-1n]){
  const S=new Set();
  for(let e=0;e<3**n;e++){
   let w=e,x=23n;
   for(const g of t){
    x=((9n*x+s*vary[w%3])*I64)%m;w=Math.floor(w/3);
    for(let j=0;j<g;j++)x=((3n*x+s)*I2)%m;
   }
   x=(x+m)%m;if(S.has(x))throw Error("collision");S.add(x);ways++;
  }
 }
}
if(ways!==2184)throw Error("ternary census");
const vp=x=>{if(x===0n)throw Error("zero");let k=0;while(x%3n===0n){x/=3n;k++;}return [k,x];};
const mod=x=>Number((x%3n+3n)%3n);
for(let n=1;n<=8;n++){
 const v=Array.from({length:n},(_,i)=>1+3*i),u=v.map((_,i)=>i%2?2n:1n);
 const M=1<<n, a=Array.from({length:M},(_,x)=>v.reduce((s,w,i)=>s+((x>>i&1)?u[i]*3n**BigInt(w):0n),19n));
 const E=v.reduce((s,w,i)=>s+w*(1<<(n-1-i)),0);
 let lead=0,checks=0;
 for(let i=0;i<M;i++){
  let w=0,p=1;for(let j=0;j<M;j++)if(i!==j){const [h,z]=vp(a[i]-a[j]);w+=h;p=p*mod(z)%3;}
  if(w!==E||p===0)throw Error("valuation");
  const wt=i.toString(2).replace(/0/g,"").length;lead=(lead+wt*p)%3; // p^{-1}=p in F3
  checks++;
 }
 if(lead===0)throw Error("top coefficient");
}
```
