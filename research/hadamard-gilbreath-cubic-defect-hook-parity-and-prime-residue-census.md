# Cubic recursive-defect fingerprint: exact first-bit classification and an odd-prime separation atlas

Use [Lagrange's cubic invariant alpha](https://github.com/eliottcassidy2000/math/blob/a8f40f2c1c57534ebd9b445c3dc0d6aeae186e2e/research/lagrange-shortest-extinction-third-order-quotient-type.md) and [Shannon's normalized recurrence](https://github.com/eliottcassidy2000/math/blob/c342aac6ace427104282601ea0e08bb03122ff45/research/shannon-shortest-extinction-cubic-fingerprint-2adic-group-atlas.md). Let p(Q) be the weighted probability of reaching elementary order four, T the odd normalized tree count, U=T(1−p), and r the rank.

## First-bit theorem in every rank and exponent

For a non-elementary group, v2(1−p)≥r−1. Equality holds **whenever at least two cyclic factors have exponent ≥2**. The sole remaining shapes are hooks Q=C_(2^a) × C2^b, a≥2. For these,

    [U/2^b] mod 2 = binom(a+b−2,b) mod 2.

Hence equality also holds exactly for hooks whose a−2 and b have disjoint binary supports, by Pascal's triangle modulo 2. This is a precise description of when the first visible bit is delayed; it extends Shannon's exponent-four result.

Proof: for a partition with rank r, normalize V=U/2^(r−1). For every lowering of d>1 the rank stays r, and the multiplicity c_d=(2^m_d−1)2^g_d is odd only at the largest exponent. The d=1 term lowers rank by one, so after dividing by 2^(r−1) its coefficient is c_1/2; it is even unless exactly one factor has exponent>1. Since T_child is odd, when at least two factors exceed 1, V modulo 2 is unchanged by lowering a largest exponent. Repeat until exactly one exponent exceeds 1; it must then equal 2. For a hook, V(a,b) satisfies Pascal's recurrence modulo two with V(1,b)=0, V(a,0)=1 for a≥2; the solution is the displayed binomial. The exponent-two hook boundary is one. This also proves the non-hook assertion.

## Four-bit hook filter

There is more exact information for the hooks. For b≥1 put x=a−2 and let F_b(z)=sum_{x≥0} V(x+2,b) z^x. Then in (Z/16)[[z]],

    F_1(z)=1/[(1−z)(1−11z)],
    F_b(z)=1/[(1−z)(1−11z)(1−7z)(1+z)^(b−2)]    (b≥2).

For verification, T(Q) mod 8 equals 2^r−1 mod8 (all child odd squares are 1 mod8). Hence mod16, a child square is 9 if rank 2 and 1 otherwise. For non-elementary rank2 this gives T=11 mod16, since c_1 is either 0 or 2, and the rest of the multiplicities total 3−c_1. For non-elementary rank≥3, T=2^r−1 mod16: only rank3 can have a rank2 child, and its c_1 is even, cancelling the extra 8. For a hook with U nonzero, the two recurrence terms consequently give V(a,b)=t_b V(a−1,b)+V(a,b−1) mod16, with t_1=11, t_2=7, t_b=−1 for b≥3 (the elementary term U=0 at a−1=1). Indeed the second coefficient is (2^b−1)T(a,b−1)=1 mod16 for every b. Summing in a gives the filter. Checked all 870 hook pairs 2≤a≤30, 1≤b≤30 by the full 96-bit recurrence.

## Odd-prime readout: exact separation through 2^45

Independently of Shannon's binary residue census, all 540633 partition types across orders 4 through 2^45 have distinct alpha within each order, witnessed by a single odd modulus P=2^61−1. At order 2^45 there are 89134 types. No gigantic exact tree count is required; this is a proof of finite rational separation, not a probabilistic hash claim: equality of rationals with denominators invertible mod P would imply equality of residues.

Let R be the anchored tree count and W=R alpha, integral. On partitions of size e, with child counts R_d,W_d:

    R=2^(e−1) sum c_d R_d²,
    W=2^e sum c_d R_d W_d       (e≥3).

At e=2, W=R²/2. The following uses only these recurrences, with R(C2)=1. It checks the modular inverse (so no primality assumption is needed for the replay). The computed residues are distinct and all R are invertible at every tested order.

```js
const P=(1n<<61n)-1n;
function inv(a){let b=P-2n,r=1n;while(b){if(b&1n)r=r*a%P;a=a*a%P;b>>=1n;}return r}
function* parts(n,max=n){if(!n){yield [];return}for(let j=Math.min(n,max);j;j--)for(let a of parts(n-j,j))yield [j,...a];}
let prev=new Map([["1",[1n,0n]]]),total=0;
for(let e=2;e<=45;e++){
 let cur=new Map(),seen=new Set(),pow=2n**BigInt(e-1)%P;
 for(let p of parts(e)){
   let s=0n,t=0n;
   for(let i=0;i<p.length;){let b=p[i],j=i+1;while(j<p.length&&p[j]===b)j++;
    let k=p.slice();k[j-1]--;if(!k[j-1])k.splice(j-1,1);
    let [R,W]=prev.get(k.join(",")),w=((1n<<BigInt(j-i))-1n)*(1n<<BigInt(i))%P;
    s=(s+w*R%P*R)%P;t=(t+w*R%P*W)%P;i=j;
   }
   let R=pow*s%P,W=e===2?R*R%P*inv(2n)%P:2n*pow%P*t%P;
   let ri=inv(R);if(R*ri%P!==1n)throw Error("nonunit");
   let A=W*ri%P;if(seen.has(A))throw Error("collision "+e);seen.add(A);
   cur.set(p.join(","),[R,W]);
 }
 total+=cur.size;console.log(e,cur.size);prev=cur;
}
if(total!==540633)throw Error("total");
```

## Three cross-session mechanisms

- [S232 subgroup path-orbit gaps](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session232_automorphisms_20261109/README.md) separates the orbit normalization from the raw Hamilton count. Here T and U divide out the same 2-primary normalization before reading the first bit.
- [S225 rooted-graft fourth-order recurrence](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S225.md) motivates replacing a large physical family by its exact register transition. Our count-plus-weighted-count recurrence transfers the statistic modulo a fixed odd modulus.
- [S218 Smith numbers, repunits and totient scaling](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session218_smith_repunit_totient_20261107/README.md) warns against identifying integer sequences by a shared prefix. The hook obstruction is exact via Pascal parity, while all-type injectivity beyond the finite modular certificate remains unproved.

The model is recursive abstract signed-extinction trees, not actual prime adjacency.
