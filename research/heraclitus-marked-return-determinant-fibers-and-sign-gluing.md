# Determinant fibers of the marked-return count and their global sign obstruction

[Euler's local GL count](https://github.com/eliottcassidy2000/math/blob/9255fbbd6c0cc890631f93296e3bdf8dadaebebf/research/absolute-shtuka-marked-return-exact-local-density.md) has an extra selection rule when each named return is required to have a given determinant. It is invisible to unrestricted counts. The rule also applies to [the denominator-depth relaxation](https://github.com/eliottcassidy2000/abstract-structures/blob/cb8f38ab8c9d7b2f13ff611210f861e40288a140/abstract-concepts/marked-return-full-p-adic-denominator-law.md).

## Exact formula at one prime

Use Smith valuations s_j for the marked block, let h≥0 be the permitted denominator depth, and write a_j=(s_j−h)_+, b=min_j a_j. The overlap conditions on B_i−B_n are columnwise congruences modulo p^a_j. The final transport condition on B_n imposes entrywise divisibility by p^max(0,s_j−s_i−h). Let P_GL(h) be the existing probability with independent unconditional Haar GL returns, or the corresponding uniform finite reductions modulo p^ell with ell≥max(1,max_j s_j).

If determinants are marked as δ_1,...,δ_n, independently uniform within those fibers, the exact conditional probability is

    0                       if some δ_i is not congruent to δ_n mod p^b;
    φ(p^b)^(n−1) P_GL(h)   otherwise.

Here p^0=1 and φ(1)=1. The same expression with all δ_i=1 gives the SL count.

**Proof.** The last-return restriction is invariant under scaling a row by a unit, so its probability is unchanged on every determinant fiber, even for h>0 where the relaxed set need not be a group. For each earlier return, change variables C=B_n^(-1)B_i. The relative overlap subgroup consists exactly of C for which the j-th column of C−I is divisible by p^a_j. It is a subgroup: the multiplication assertion follows by adding and left-multiplying such columns, and the inverse assertion follows from C^(-1)−I=−C^(-1)(C−I). Its determinant image is exactly the kernel of reduction of units modulo p^b. Containment follows from C≡I modulo p^b; for surjectivity put any such unit in the diagonal position of a column attaining b, with all other entries those of I. Hence the overlap subgroup splits evenly over precisely those determinant fibers. Relative to unrestricted GL, conditioning multiplies its probability by the index φ(p^b) if the requested fiber is present, and annihilates it if absent. Independence gives the power n−1. The finite argument proves the Haar version as well; no height ordering of integer matrices is used.

## One global sign condition across the places

For an integral marked block with smallest positive Smith invariant d_1, at depth zero the product of SL probabilities gains φ(d_1)^(n−1) over the unrestricted product over bad primes. For marked global integer determinant signs ε_i∈{−1,+1}, the product is feasible precisely when d_1 divides each ε_i−ε_n. Mixed signs therefore pass at **every** place iff d_1 divides 2. When d_1 does not divide 2, choosing independent uniform signs before sampling their allowed finite residue fibers costs a single factor 2^(1−n), **not one such factor per bad prime**: each place is testing the same global signs. For r≥2 the corresponding finite SL reduction is surjective by elementary row operations over each prime-power ring and CRT; determinant minus one is a coset via a single row sign change. This justifies the finite-product model after the sign is fixed; it does not assert equidistribution under any integral height cutoff.

At permitted depths h_p the same sign criterion uses d_eff=∏_p p^max(0,v_p(d_1)−h_p). In particular mixed signs force h_p≥max(0,v_p(d_1)−v_p(2)). This is a deterministic lower bound on denominator depth in addition to the random lattice and overlap costs.

Example A=diag(4,12) with two named returns: at 2 the SL probability is 1/48 and the opposite determinant signs are impossible; at 3 either sign pairing has probability 1/32. Thus the fixed same-sign product is 1/1536 and independently randomized global signs give 1/3072. The criterion is distinct from [the four-view residual in ordinary integral comparison](https://github.com/eliottcassidy2000/math/blob/09068a62164a31267d352396ad6372f59371ce60/research/absolute-shtuka-proper-chart-integral-return-smith-defect.md): equal ranks and named transports still do not guarantee any geometric Frobenius lift.

## Finite replay

Enumerate GL_2 over the displayed residue rings, bucket earlier returns by determinant and the two truncated columns, and sum only the stable final-return buckets. For equal determinant 1, the checks at (p; s)=(2;1,1),(2;2,2),(3;0,1),(3;1,2) give 1/6, 1/48, 1/32, 1/864 respectively. For opposite signs the second and fourth counts vanish.

```js
function verify(p,s,a){
 const M=p**a,mod=(x,m)=>((x%m)+m)%m,H=new Map(),X=new Map(),all=[];
 function inc(m,k){m.set(k,(m.get(k)??0)+1);}
 for(let x=0;x<M;x++)for(let y=0;y<M;y++)for(let z=0;z<M;z++)for(let w=0;w<M;w++){
  const d=mod(x*w-y*z,M);if(d%p===0)continue;
  const k=[x%(p**s[0]),z%(p**s[0]),y%(p**s[1]),w%(p**s[1])].join(",");
  const pass=y%(p**(s[1]-s[0]))===0;inc(H,d);inc(X,d+"|"+k);all.push({d,k,pass});
 }
 const key=new Map();for(const b of all)if(b.pass)for(const d of H.keys())key.set(b.d+"|"+d,(key.get(b.d+"|"+d)??0)+(X.get(d+"|"+b.k)??0));
 const out=[];for(const e of H.keys())for(const d of H.keys()){
  const good=key.get(e+"|"+d)??0;
  const g=(a,b)=>b?g(b,a%b):a;
  const norm=H.get(e)*H.get(d),v=g(good,norm);
  out.push([e,d,good/v,norm/v]);}
 return {p,s,M,detOne:out.find(x=>x[0]===1&&x[1]===1),oppositeSign:out.find(x=>x[0]===1&&x[1]===M-1)};
}

for(const [p,s,a,wanted,op] of [[2,[1,1],1,6,6],[2,[2,2],2,48,0],[3,[0,1],1,32,32],[3,[1,2],2,864,0]]){
 const c=verify(p,s,a);
 if(c.detOne.slice(-2).join()!=="1,"+wanted||c.oppositeSign.slice(-2).join()!==(op?"1,"+op:"0,1"))throw Error(p);
}
```
