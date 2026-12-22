# Rank-two hook fingerprint: a unique 2-adic exponent root

2026-12-22. Extend [Hadamard's hook parity](https://github.com/eliottcassidy2000/math/blob/c3fb6d29561432356f0931e0e883814c44bb0b68/research/hadamard-gilbreath-cubic-defect-hook-parity-and-prime-residue-census.md) from first-bit information to arbitrary certified depth for Q=C_(2^a) x C2. Abstract recursive trees, not actual prime gaps.

## 1. Exact nonstationary transport

Write T_a for the odd normalized tree count and V_a=U_a/2, with 1-p(Q)=2V_a/T_a. From [Shannon's two-register recurrence](https://github.com/eliottcassidy2000/math/blob/c342aac6ace427104282601ea0e08bb03122ff45/research/shannon-shortest-extinction-cubic-fingerprint-2adic-group-atlas.md), a rank-two hook has one rank-two child and two cyclic children of normalized cyclic count T=U=1. Thus

    T_1=3, V_1=0,
    T_a=T_(a-1)^2+2, V_a=T_(a-1)V_(a-1)+1 (a>=2).

The map t->t²+2 on the coset 3 mod 4 contracts strictly in Z_2. Its unique fixed point tau is 11 mod 16. Since v2(T_1-tau)=3 and T_(a+1)-tau=(T_a-tau)(T_a+tau), we have exactly v2(T_a-tau)=a+2.

Put W_a=1+(tau-1)V_a. The transport is

    W_a=tau W_(a-1)+(T_(a-1)-tau)(W_(a-1)-1).

So C_a=W_a/tau^(a-1) converges to a unit C. The a=2 increment vanishes; all successive increments have valuation at least a+2. Hence C=1 mod 32, W_a=C tau^(a-1) mod 2^(a+3), and

    V_a=(C tau^(a-1)-1)/(tau-1) mod 2^(a+2).             (1)

The explicit accuracy matters: discarding the early nonstationary transport gives a different root.

## 2. The unique exponent phase

Because v2(tau²-1)=3, raising tau² to Z_2 exponents is a bijective group homomorphism onto 1+8Z_2, by the 2-adic logarithm or iterative binary lifting. There is therefore a unique odd rho in Z_2 satisfying

    C(tau²)^((rho-1)/2)=1,
    rho=1-2 log(C)/log(tau²).

Even a gives odd V_a. For odd a, (1) and v2((tau²)^j-1)=3+v2(j) give the exact clipped law

    min(v2(V_a),a+2)=min(1+v2(a-rho),a+2).

In particular, for every k>=2 and a>=max(2,k-2), V_a vanishes mod 2^k iff a=rho mod 2^(k-1). Thus each precision has one eventual phase class, rather than numerous unrelated delayed bits. The original probability has one additional factor of 2 because T_a is odd. No untruncated equality is asserted if the predicted valuation exceeds the transport accuracy.

Root residues modulo 2^(k-1) for k=2,...,12:

    1,1,1,9,25,25,25,25,281,281,281.

At k=20,40,80 the residues are 129305, 16118839577, 189140565183262762334489. For example a=25 gives v2(V)=9 and a=57 gives v2(V)=6.

## 3. Exact replay

154,995 congruence checks compare the predicted root against the true variable recurrence for 2<=a<=2000, 2<=k<=min(80,a+2). Roots are computed by stationary affine powering from a sufficiently late exact state, no gigantic tree counts.

```js
function affinePow(t,n,M){let a=1n,b=0n,c=t,d=1n;while(n){if(n&1n){b=(c*b+d)%M;a=c*a%M}d=(c*d+d)%M;c=c*c%M;n>>=1n}return[a,b]}
let rho=1n,roots=new Map;
for(let k=2;k<=80;k++){
 let M=1n<<BigInt(k),L=1n<<BigInt(k-1),base=Math.max(2,k-2),T=3n,V=0n;
 for(let a=2;a<=base;a++){V=(T*V+1n)%M;T=(T*T+2n)%M}
 let prev=1n<<BigInt(k-2),opts=k===2?[1n]:[rho,rho+prev],ok=[];
 for(let r of opts){let a=r;while(a<BigInt(base))a+=L;let [x,y]=affinePow(T,a-BigInt(base),M);if((x*V+y)%M===0n)ok.push(r)}
 if(ok.length!==1)throw [k,ok];rho=ok[0];roots.set(k,rho)
}
let T=3n,V=0n,M=1n<<80n,checks=0;
for(let a=2;a<=2000;a++){V=(T*V+1n)%M;T=(T*T+2n)%M;for(let k=2;k<=Math.min(80,a+2);k++){let l=1n<<BigInt(k-1);if((V%(2n*l)===0n)!==(BigInt(a)%l===roots.get(k)))throw[a,k];checks++}}
if(checks!==154995||rho!==189140565183262762334489n)throw Error("root");
```

## Three separate archived mechanisms

* [24-tile Mondrian free-terminal fiber plateau](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/mondrian-24-free-terminal-exact-fiber-growth.md) proves uniqueness by contracting the nonlinear remainder on the correct 2-adic ball rather than trusting repeated counts. Here contraction of t²+2 supplies the precision a+2 before using the hook's affine readout.
* [S91g formal group logarithm](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/logarithm_deep_s91g.out): use the genuine formal-log linearization mechanism, not any historical tournament reachability claims. Here the logarithm linearizes the multiplicative subgroup 1+8Z_2 and identifies the unique exponent phase.
* [October negative-cycle shadow endpoint phases](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/endpoint_shadows_path_corrections_20261030/COLLATZ.md) give an exact repeated-word budget from the valuation of the distance to a rational anchor. Our valuation law has a 2-adic exponent anchor and an explicit transport precision cutoff. This is not a transfer of the Collatz conclusion.

No all-order group separation or prime-gap realization is proved.
