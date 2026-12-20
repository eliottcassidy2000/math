# One residue cylinder per decrement for the terminal Pascal threshold

[Gauss's sharp borrow-run threshold](https://github.com/eliottcassidy2000/math/blob/6f8b285cb0f20e1544c4c71e71d75c418771fae5/research/gauss-witt-two-jet-sharp-separation-borrow-runs.md) and [Euclid's two-term density](https://github.com/eliottcassidy2000/math/blob/4629fe7ff80d52a3d3d3626106a3211d4836f64f/research/euclid-witt-terminal-pascal-threshold-tail.md) concern the supplied two-jet model. Here the failure event reduces to a **single cylinder for each decrement**, giving an exact density sum and an exact finite count on complete radix intervals.

Let p be prime, J≥1, and N the read count minus two. The terminal row misprices at least one split iff there is an integer d with 1≤d≤N such that

    N+1 ≡ d mod p^h(d),          h(d)=Jd+1+v_p(d).

In this case d itself is a witness: v_p binom(N,d)>Jd.

## Why one cylinder is sufficient and necessary

For sufficiency, the lowest of the d consecutive factors in (N)_d is N−d+1, of valuation at least h(d). Since p^h(d)>d, each other factor N−d+1+k, 1≤k<d, has precisely the valuation of k. Hence v_p binom(N,d)=v_p(N−d+1)−v_p(d)>Jd.

For necessity, use Gauss's single-run reduction: a failing separation has a borrow interval starting at digit i and extending to j−1, with minimal decrement
    d = p^i + sum_(i≤k<j) N_k p^k
and j−i>Jd. Here N_i<p−1 so v_p(d)=i, and the digits below i in N are unrestricted. Because j≥i+Jd+1, the least residue R of N mod p^(i+Jd+1) is in [d−p^i,d−1]. This is an interval of possible *lower* residues, not a union over independent borrow-run choices. Put d'=R+1. Then d'≤d and v_p(d')≤i, so h(d')≤i+Jd+1 and N+1≡d' mod p^h(d'). Also d'≤N: the original borrow interval terminated at an actual nonzero higher digit, and its minimal decrement was at most N. This selects just the witness d' associated to the actual low residue. No claim is made that all the original working decrements persist.

## Exact density and finite count

Retain d in increasing order exactly when there is no earlier retained e with
    v_p(e)=v_p(d),          d≡e mod p^h(e).
Call the resulting set S. Different valuation groups are disjoint since N+1 and d have the same valuation. Inside one group the moduli strictly increase, so any overlap with an earlier retained cylinder means inclusion. The omission of the artificial first point N=d−1 matters: every actual cylinder starts at N=d−1+p^h(d). This first point of a later actual cylinder is beyond all earlier excluded endpoints. The retained actual cylinders therefore capture exactly the failure set. In particular the exact number on 0≤N<p^L is

    sum_(d in S, h(d)≤L) [p^(L−h(d))−1].

The natural density is sum_(d in S) p^(−h(d)). To justify natural rather than just radix-interval density, for N<X any witness has p^h(d)≤X, hence d≤log_p(X)/J. Each cylinder's count is its density times X plus at most one endpoint error; the cumulative endpoint error is O(log X). The geometric density tail is summable. If p^(J+1)>K, the first K integers are all retained, giving the expansion with a uniform explicit remainder:
    
    density = sum_(d=1..K) p^(−Jd−1−v_p(d)) + R,
    0≤R≤p^(−(K+1)J−1)/(1−p^(−J)).

The first four integers are actually retained even in the borderline case p=2, J=1: the equal-valuation pair 1,3 has distinct residues mod 4. In particular the third density contribution is p^(−3J−1) for p≠3 and 3^(−3J−2) for p=3. This is a prevalence law for *supplied* two-jet data. It neither supplies derivatives nor identifies the full Witt source.

There is a literal parallel with the [Gilbreath common-witness CRT masks](https://github.com/eliottcassidy2000/math/blob/8838a0aee662679ed3659121cbe530c9de5f54ef/research/shannon-gilbreath-inverse-wheel-exact-density-records-ten-trillion.md): keep the actual compatible residue and its mark. Here the congruences on one p-adic line nest or separate, so no cross-wheel union approximation is needed.

## Replay

```js

const vp=(x,p)=>{let c=0;while(x&&x%p===0){x/=p;c++}return c};
function borrow(n,d,p){let b=0,k=0;while(n||d){const h=(n%p<d%p+b)?1:0;k+=h;b=h;n=Math.floor(n/p);d=Math.floor(d/p)}return k}
let checks=0;
for(const p of [2,3,5,7,11])for(let N=0;N<=800;N++)for(let J=1;J<=5;J++){
 let a=false,b=false;for(let d=1;d<=N;d++){
  if(borrow(N,d,p)>d*J)a=true;
  if(vp(N+1-d,p)>d*J+vp(d,p))b=true;
 }
 if(a!==b)throw Error([p,N,J]);checks++;
}
let third=[];
for(const p of [2,3,5,7])for(let J=1;J<=4;J++){
 let q=1;
 for(let d=1;d<=4;d++){const m=BigInt(p)**BigInt(J*d+1+vp(d,p));
  if(d===4)q=m;
 }
 const kept=[];
 for(let d=1;d<=4;d++){
  const n=BigInt(p)**BigInt(J*d+1+vp(d,p));
  if(!kept.some(([a,z])=>(BigInt(d)-a)%z===0n))kept.push([BigInt(d),n]);
 }
 if(kept.length!==4)throw Error([p,J,kept.map(x=>x.map(String))]);
 third.push(kept.map(([a,z])=>[String(a),String(z)]));
}
if(checks!==20025||third.length!==16)throw Error('replay size');
```
