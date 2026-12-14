# A sign first visible at order three: sharp depth eight, on actual primes

Start with the [mod-16 signed ledger](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md) and the atlas's [overlapping Pascal marks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md). These distinguish individual from joint effects. At mod 32, [Lagrange](https://github.com/eliottcassidy2000/math/blob/ff578f18d692313873499ec4207ed949d472957c/research/gilbreath_mod32_cubic_prime_alias_and_all_orders_20261214.md) and [Riemann](https://github.com/eliottcassidy2000/math/blob/a34a1668c24d28922c7c6b9c5e57c1434d29577c/research/gilbreath_mod32_third_order_carry_and_all_order_pascal_gadgets_20261214.md) have prime aliases agreeing on aggregate lower-order coefficients. Here we require the signs **individually** at every gate in a nonzero lower-order monomial to agree. This also differs from the [depth-13 pure three-gate cube](https://github.com/eliottcassidy2000/math/blob/836c55c92f3da2a281132bf8235070ee2cf53772/research/ramanujan_gilbreath_mod32_pure_cubic_and_three_layer_cut.md): our relay is the one hidden gate, not both supports.

## Exact local visibility at any modulus

Allow all layers in the frozen model. Fix named source i of signed value 2^(u+1)w with w odd, u≥0. For a valid gate g=(a,j), define P=C(a,j), S=C(N−a,i−j), the positive prefix and suffix path counts. A chain of r marked gates contributes 2^(u+1)w times (−2)^r times the product of ordinary segment counts, up to the fixed source gauge. This follows by expanding the product of (1−2m_g) along paths, where m_g marks a negative comparison. Nonchains have coefficient zero.

The minimum 2-adic valuation of **any** coefficient containing g is exactly
\[
u+2+\min(v_2(P),1)+\min(v_2(S),1).
\]
Each side costs its unsplit binomial valuation, or at least one extra two if another mark is inserted. If that binomial is even, both directions occur: take all steps in the first direction then all in the other, and place one mark at the turn. Both resulting segment counts are 1, so the split costs exactly one extra two. Choices on the two sides are independent. This gives an exact order test modulo 2^m: first order if u+2+v₂(P)+v₂(S)<m; otherwise second if u+3+min(v₂(P),v₂(S))<m; otherwise third if u+4<m; otherwise invisible at every order. In the second test the larger-valuation side can be split with one turn (the both-odd case would already have passed the first test). In the third test both sides have positive valuation and both turns exist. So detecting whether a single named-source gate is relevant never requires searching beyond triples, even though evaluating the whole board can require higher interactions.

At mod 32 with odd w,u=0, g is absent from every nonzero monomial of degrees one and two but cubic-visible iff both P,S are multiples of four. Each of those segments needs length at least four. Depth eight attains this with source i=2 and g=(4,1), P=S=4; the chain (1,0),(4,1),(7,2) has unit segment counts. Thus **depth eight is sharp** for one named source and all available layers. At depth at most seven, reading all signs individually that occur in a nonzero singleton or pair suffices for the named mod-32 contribution, without any assumption on physical sign dependence; aggregate sums can behave differently.

## Three actual consecutive-prime collisions, all at depth eight

- **i=2, named full gap 34:** `9482717,9482731,9482743,9482777,9482783,9482791,9482857,9482873,9482887,9482897` vs `11627537,11627549,11627557,11627591,11627593,11627597,11627647,11627653,11627663,11627687`. Integer transfer coefficients **-4, 4**; contributions **24, 8 mod 32**.

- **i=4, named full gap 6:** `693827,693829,693851,693859,693871,693877,693881,693943,693961,693967` vs `6749383,6749399,6749401,6749411,6749437,6749443,6749447,6749521,6749531,6749563`. Integer transfer coefficients **-4, 4**; contributions **8, 24 mod 32**.

- **i=6, named full gap 6:** `3094913,3094951,3094991,3095063,3095069,3095077,3095101,3095107,3095111,3095123` vs `6116443,6116489,6116491,6116567,6116573,6116603,6116623,6116629,6116633,6116647`. Integer transfer coefficients **-6, 2**; contributions **28, 12 mod 32**.

In the first fixture every sign in the source's causal support agrees except (4,1); signs outside that support can differ. Both boards have the same named source, 34, the same signed flat read 24 mod 32, degree-one read 0 and degree-two read 16. The cubic reads are 16 and 0. The only odd cubic chain through the differing sign with the other two signs active is (1,0),(4,1),(7,2). None of these fixtures is claimed to match all prime labels mod 8 or mod 16. They are interior source contributions, not the left wall.

This does not replace the [matching](https://github.com/eliottcassidy2000/math/blob/5864f422dd87594ba444493f8c0333998ea3a49a/research/ramanujan_gilbreath_mod16_all_layer_bipartite_certificates.md), [joint pair-and-cubic cut](https://github.com/eliottcassidy2000/math/blob/44f8e8cde2e108e2ec5491eb46aff9585416a41d/research/gilbreath_mod32_joint_pair_cubic_certificate_one_cut_20261214.md), or [one-XOR lift when the entire lower residue chart is given](https://github.com/eliottcassidy2000/math/blob/28f3cdab15225905425736ff6e77d33400274c77/research/gilbreath_rule90_high_bit_over_fixed_lower_chart_20261214.md): those keep different observations. The theorem here is a minimal test of whether an individual mark can enter any nonzero term. A multiple-source cancellation or a restricted layer bank may prevent the turning-point isolation.

## Replay

No exhaustive prime search is used to prove minimality. This independently checks consecutive primality by trial division, strict comparisons, equality of lower-order-visible signs, and signed integer transport.

```js

const fixtures = [{"N":8,"i":2,"h":17,"p":[9482717,9482731,9482743,9482777,9482783,9482791,9482857,9482873,9482887,9482897],"q":[11627537,11627549,11627557,11627591,11627593,11627597,11627647,11627653,11627663,11627687],"c":[-4,4],"v":[24,8],"hiddenDiff":"400","visible":"a1122"},{"N":8,"i":4,"h":3,"p":[693827,693829,693851,693859,693871,693877,693881,693943,693961,693967],"q":[6749383,6749399,6749401,6749411,6749437,6749443,6749447,6749521,6749531,6749563],"c":[-4,4],"v":[8,24],"hiddenDiff":"2800","visible":"d4c133"},{"N":8,"i":6,"h":3,"p":[3094913,3094951,3094991,3095063,3095069,3095077,3095101,3095107,3095111,3095123],"q":[6116443,6116489,6116491,6116567,6116573,6116603,6116623,6116629,6116633,6116647],"c":[-6,2],"v":[28,12],"hiddenDiff":"400","visible":"d5aa0"}];
function bin(n,k){ if(k<0||k>n)return 0; let x=1; for(let j=1;j<=k;j++)x=x*(n-j+1)/j; return x;}
function prime(n){for(let j=2;j*j<=n;j++)if(n%j===0)return false;return n>1;}
function read(p, i) {
 const all=[]; for(let j=p[0];j<=p.at(-1);j++)if(prime(j))all.push(j);
 if(all.join()!=p.join())throw Error("nonconsecutive");
 const f=p.slice(1).map((x,k)=>(x-p[k])/2),N=f.length-1,sign=[];
 let y=f.slice(); while(y.length>1){
   const d=y.slice(1).map((x,j)=>x-y[j]); if(d.some(x=>!x))throw Error("tie");
   sign.unshift(d.map(x=>x<0)); y=d.map(Math.abs);
 }
 let coeff=[1], record=[], support=[];
 for(let a=0;a<N;a++){
   const next=Array(a+2).fill(0);
   for(let j=0;j<=a;j++){
     const P=bin(a,j),S=bin(N-a,i-j);
     if(P&&S){
       support.push([a,j,sign[a][j]]);
       if(P%4||S%4)record.push(sign[a][j]);
     }
     const m=coeff[j]*(sign[a][j]?-1:1);next[j]-=m;next[j+1]+=m;
   }
   coeff=next;
 }
 return {h:f[i],v:2*f[i]*coeff[i]&31,c:coeff[i],record,support};
}
for(const x of fixtures){
 const a=read(x.p,x.i),b=read(x.q,x.i);
 if(a.h!==x.h||b.h!==x.h||a.record.join()!=b.record.join()||
    [a.v,b.v].join()!=x.v.join()||[a.c,b.c].join()!=x.c.join())throw Error("fixture");
 console.log(x.i,a.support.filter((z,k)=>z[2]!==b.support[k][2]),a.v,b.v);
}

```
