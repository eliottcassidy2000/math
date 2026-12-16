# Interior Newton fibers extend arbitrary pins

[Exact frozen octic onset](gilbreath-four-hole-octic-exact-onset-1048576.md), [Lagrange’s no-reserve repair](gilbreath-octic-1048576-no-reserve-coprime-lag-repair.md) and [neutral guard multiplicity](gilbreath-octic-onset-neutral-guards-876-exact-translates.md) produce many exact subsets in particular layouts. Here the stronger conclusion is a universal *projection* statement: sufficiently deep interior moments can extend arbitrary assignments at marked positions, not just independently switch chosen neutral blocks.

Let A⊆{0,…,b−1} be the available slots, v_i=(1,binom(i,1),…,binom(i,r)), Z=Σ[0,v_i], c=(1/2)Σv_i. The hidden state is a subset I⊆A with Σ_(i∈I)v_i=T. Fix the degree r.

**Theorem.** For b large and at most a sufficiently small r-dependent fraction of holes, if integer T lies in c+(1−η)(Z−c) with η≥C_r log(b)/b, then every set of at most c_r η b slots is shattered: *each* pattern of selected and unselected pins extends to an exact subset. The guaranteed shattering radius Θ_r(η b) cannot be improved in order uniformly over these targets. The logarithm of the number of exact subsets is at least Ω_r(η b log(2/η)) when η is comparable to min(T_0,|A|−T_0)/b; in particular this entropy order is sharp on low-cardinality rays.

## Exact fractional test

Let z=T−c, and let h_Q(p)=(1/2)Σ_(i∈Q)|p(i)|, where p is a polynomial of degree ≤r expressed in the binomial basis. This is the support function of the centrally symmetric zonotope from Q. Freeze the slots of P with prescribed signs σ_i∈{−1,1}; the new target relative to the remaining center is z−(1/2)Σ_(i∈P)σ_i v_i. By separating hyperplanes, *every* pin choice on P has a fractional extension exactly when
```
|p·z|+2 h_P(p) ≤ h_A(p)     for every p.
```
The first copy of h_P is the budget spent by removing those columns from the remaining zonotope. The second is the worst assignment of their signs. To test every set of t pins, replace 2h_P by the sum of the t largest values of |p(i)| over A. This is exact over the reals, not falsely positive for integers away from the boundary: if |p·z|+2h_P(p)≤h_A(p)−ρ h_(A\P)(p) for all p, every pinned fractional extension lies in the remainder's (1−ρ) contraction. For ρ≥C_r log(b)/b and sufficiently few omitted slots, the [integer saturation theorem](contracted-newton-zonotope-exact-distinct-subset-saturation.md) then lifts every one.

## Why a linear number of pins fit

For fixed degree r, supremum and integral absolute value are equivalent norms on polynomials on the normalized interval [0,1]. Uniform Riemann sums on the supremum unit sphere, with a sufficiently small fraction of holes removed, show max_(i∈A)|p(i)| ≤ (K_r/b) Σ_(i∈A)|p(i)|. Thus h_P/h_A≤K_r |P|/b. If |P|≤η b/(4K_r), then h_P/h_A≤η/(4−η). Together with |p·z|≤(1−η)h_A this gives remainder contraction at least η/2 regardless of the pinned signs. Shrink the pin constant to stay below the allowed hole fraction and take C_r sufficiently large to pay the saturation threshold after halving η.

This addresses arbitrary marked positions; trying more no-reserve searches at a fixed window does not imply such uniformity. Conversely this asymptotic theorem does not assert that the constants already work at the million-width onset.

## Sharpness and counting

Write N=|A| and m=T_0, so all exact subsets have size m. If every t-set is shattered, every t-subset is contained in an exact m-subset; every t-subset is also avoided by some exact m-subset. Counting gives
```
#exact subsets ≥ binom(N,t)/binom(min(m,N−m),t).
```
For m=Θ(η b) with m≤N/2, or its complemented case, take t=Θ_r(η b) to get log count ≥Ω_r(η b log(2/η)); the trivial upper bound binom(N,m) has matching order. Such integer targets are available on the low-density ray: with full slot stock, take weight q=Lk/b≤1/2, L=lcm(1,…,r+1), and T=q Σv_i. Its integer coordinates follow from Σ_(i<b)binom(i,j)=binom(b,j+1) and binom(b,j+1)/b=binom(b−1,j)/(j+1). It lies in the contraction with η=2q and has m=Lk, so prescribing more than m ones is impossible. This proves the claimed order obstruction for pin capacity as well.

## Exact small replay
The degree-one replay checks the support test against separate fractional feasibility for every pin pattern. It also finds the simplest gap: four slots with T=(1,1) fractionally allow either value at slot 1, but an exact singleton necessarily uses slot 1. The interior margin cannot simply be dropped.

```js
let pairs=0,counter=null;
for(let n=4;n<=9;n++){
 const U=(1<<n)-1,V=Array.from({length:n},(_,i)=>i);
 const sum=S=>V.reduce(([m,t],i)=>S>>i&1?[m+1,t+i]:[m,t],[0,0]);
 const profiles=Array.from({length:U+1},(_,s)=>sum(s));
 for(let P=1;P<U;P++){
  const A=U^P;
  if(profiles[A][0]<2||profiles[P][0]>3)continue;
  const free=new Set();for(let S=A;;S=(S-1)&A){ free.add(profiles[S].join());if(S===0)break;}
  for(let m=0;m<=n;m++)for(let t=0;t<=n*(n-1)/2;t++){
   const dirs=[[1,0],...V.map(i=>[-i,1])];
   const pass=dirs.every(([a,b])=>{
    let c2=0,h2=0,p2=0;
    for(let i of V){let w=a+b*i;c2+=w;h2+=Math.abs(w);if(P>>i&1)p2+=Math.abs(w);}
    return Math.abs(2*(a*m+b*t)-c2)+2*p2<=h2;
   });
   let brute=true,exact=true;
   for(let S=P;;S=(S-1)&P){
    let [p,q]=profiles[S],u=m-p,v=t-q,F=V.filter(i=>A>>i&1);
    if(u<0||u>F.length||v<F.slice(0,u).reduce((a,b)=>a+b,0)||v>F.slice(F.length-u).reduce((a,b)=>a+b,0)) brute=false;
    if(!free.has([u,v].join()))exact=false;
    if(S===0)break;
   }
   if(pass!==brute)throw Error('fractional mismatch');
   if(pass&&!exact&&!counter)counter={n,P,m,t};
   pairs++;
  }
 }
}
console.log({pairs,counter});
```
