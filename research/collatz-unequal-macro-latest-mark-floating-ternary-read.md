# A variable-precision ternary read locates the latest unequal-macro mark

For the [three break-valued Collatz cores](https://github.com/eliottcassidy2000/math/blob/05a092e77c645b19b5119076e127cc750797f2b4/research/collatz-ternary-break-counter-common-modulus-unequal-macros.md), even arbitrarily padded macros retain the time and symbol of their latest nonzero core in one **valuation plus unit digit**. This is not a single fixed-precision reading: the valuation tells which digit one must reach. It is complementary to [the obstruction for preselected finite endpoint banks](https://github.com/eliottcassidy2000/math/blob/c739496ec787904876d99b44846095bbab4e240e/research/collatz-variable-macro-order-padding-obstruction.md).

Use the neutral core F(x)=(243x+s·601)/2048, slope λ=243/2048, and symbol i∈{0,1,2} adding i·s·1140/2048. Let the actual total count of elementary cores (not odd hops) be N, and let i_e be each symbol at elapsed core-time e from the end, where e=0 is the last core. All neutral padding is included in this clock; the individual macro lengths need not be supplied. Center the terminal height x_N by the neutral fixed point as follows:
```
W_N = 1805 x_N − s·601,
γ = 1805·s·1140/2048,
W_N = λ^N W_0 + γ sum_(e=0..N−1) i_e λ^e .
```
Here v₃(λ)=5, v₃(γ)=1 and both nonzero symbols are units. Every symbol occupies its own depth 1+5e, strictly below the starting term's depth at least 5N. Therefore if there is any nonzero symbol, the smallest occupied e is exactly (v₃(W_N)−1)/5. Dividing by its known marked factor, a single unit trit then reads its symbol i_e. Neither the physical seed nor a duration bound is needed for this first step, only the promise that there is a mark.

## Recover all nonzero timed symbols and the duration

If the starting valuation v₃(W_0) is supplied and is not 1 mod 5, there is an exact stopping rule. Subtract the *full* rational term γ i_e λ^e after reading each active trit, and repeat. Active terms always have valuation 1 mod 5; the eventual seed term does not. Thus one exact terminal height and the starting valuation reconstruct all nonzero **elapsed** positions, their values, and N from the residual valuation. Neutral symbols are then known on the intervening core clock. This does not partition a neutral run into its individual unspecified macro lengths.

For example arrange x_0≡0 mod 3 by CRT, independently of the finite dyadic itinerary. Then W_0 is a unit on either rail. The read needs growing precision to find deep leading digits and to subtract the exact previous contributions; its small output size alone is not a bound on physical query precision. With no known starting valuation and no promise of a marked symbol, the seed term can mimic an active depth class, so the stopping rule is not claimed in that case.

## Sharp adjacent swaps even with different unknown integer starts

Keep the two macro lengths fixed at k and l cores and swap unequal symbols, with a common later suffix of r cores. Let the two initial heights be any integers for which the two itineraries are genuine. The first differing marked core measured backward is at e=l−1+r. Its coefficient difference is a unit modulo three. Thus
```
v₃(x_end − x'_end) = 1 + 5(l−1+r)
```
for both rails. The differences of the initial seeds enter at depth at least 5(k+l+r) and cannot cancel it. This proves that the exact endpoints are **never equal** for this swap family, even though every fixed finite residue bank can be fooled by padding. The shortest sufficient ternary power is one above the displayed depth, uniformly over integer starts. That is a different answer from the [fixed mod-7 read at a named interior boundary](https://github.com/eliottcassidy2000/math/blob/f4f1133ff859e5e3057b8a4169b17e9a953f49cc/research/collatz-neutral-period-interior-order-read-optimum.md), which trades the need for precision for the need to know a physical checkpoint.

The same proof gives the first differing depth for arbitrary same-duration named nonzero core streams: if the nearest change to the end is e, it is 1+5e. For unequal durations this comparison is valid for a difference strictly before the nearer seed wall e<min(N,N'); beyond that the seed term may enter.

The [local-edit atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md) suggests reading the first changed position instead of the whole word. The [marked tournament read support](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) distinguishes seeing an edit from seeing all positions; the [odd-square nonzero transcript](https://github.com/eliottcassidy2000/math/commit/152da975103be2697f046d7608cfe7be0a319a34) suggests identifying the first nonzero report; the [shared composite fold strip](https://github.com/eliottcassidy2000/math/commit/8c4ba32ba95d9188a6a8465afd8f91b8e56bc5b9) suggests retaining the signed local mark before comparing different primes. None supplies an infinite Collatz orbit.

## Exact positive-integer replay

For swapped lengths 3 and 6, the exact separating depth is 26 (agreement modulo 3^26, disagreement modulo 3^27). The replay certifies that the finite paths have the prescribed odd-hop lengths and decodes all nonzero core positions on both signs.

```js
const A=[3,1,1,1,5],B=[2,2,3,3,1],C=[4,2,2,2,1],cores=[A,B,C];
const mod=(x,m)=>(x%m+m)%m;
const v3=x=>{if(!x)throw Error("zero");let k=0;while(x%3n===0n){x/=3n;k++;}return[k,x];};
function trail(s,macro){
 let cs=[];for(const [i,h] of macro)cs.push(i,...Array(h-1).fill(0));
 const hops=cs.flatMap(c=>cores[c]), w=hops.flatMap(k=>[1,...Array(k-1).fill(0)]);w.push(1);
 const T=x=>x%2n===0n?x/2n:(3n*x+s)/2n;
 let seed=0n;for(let i=0;i<w.length;i++){let y=seed;for(let j=0;j<i;j++)y=T(y);if(Number(mod(y,2n))!==w[i])seed+=1n<<BigInt(i);}
 const P=1n<<BigInt(w.length);while(seed<=0n||seed%3n!==0n)seed+=P;
 let x=seed;for(const k of hops){const w=3n*x+s,d=1n<<BigInt(k);if(w%d||(w/d)%2n!==1n)throw Error("wrong hop");x=w/d;}
 let p=1805n*x-s*601n,q=1n,marks=[];
 for(;;){
  const [v,u]=v3(p);if(v%5!==1){if(v/5!==cs.length)throw Error("duration");break;}
  const e=(v-1)/5, d=2048n**BigInt(e+1), c=1805n*1140n*s*243n**BigInt(e);
  const raw=mod(u*q,3n), un=mod(v3(c)[1]*d,3n);const sym=mod(raw*un,3n);
  if(!sym)throw Error("unit");
  marks.push([e,Number(sym)]);p=p*d-sym*c*q;q*=d;
 }
 const expected=cs.flatMap((v,i)=>v?[[cs.length-1-i,v]]:[]).reverse();
 if(String(expected)!==String(marks))throw Error("marks");
 return [seed,x];
}
for(const s of [1n,-1n]){
 let z=trail(s,[[0,3],[1,6]]),w=trail(s,[[1,3],[0,6]]);
 if(v3(z[1]-w[1])[0]!==26)throw Error("swap");
 console.log([String(s),...z.map(String),...w.map(String)]);
 trail(s,[[2,2],[0,4],[1,5],[0,1],[2,3]]);
}
```
