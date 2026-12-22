# Fair inverse stacks: exact extreme-pivot leakage and sparse signed depth-20 census

2026-12-22. Extends [Hadamard's inverse-stack fair mixing classification](https://github.com/eliottcassidy2000/math/blob/22cddf7a1506af3e598b8c70727fcc2cbf07e6ba/research/fair-inverse-stack-mixing-affine-and-two-nonlinear-speedups.md) and his [square-root deterministic constant-drive reset for rule 210](https://github.com/eliottcassidy2000/math/blob/713a22bd7f051803f0a66699157ae2e1f01e016d/research/hadamard-rule210-exact-square-root-reset-pascal-staircase.md). This is a fair distributional comparison, not the deterministic impulse center or a raw common-drive coupling.

## Exact extreme-pivot law (all depths)

For a nonlinear left-permutive rule x XOR f(y,z), encode f by mask with index 2y+z. Write g for the unique middle bit for which z↦f(g,z) is a permutation. Given a chronological history x of length 2k, its physical right boundary consists of the final two bits of each successive row F(x)_i=x_(i+2) XOR f(x_(i+1),x_i), until length two. Under fair raw input the top letters are conditionally independent fair bits, by permutivity. After 2k−1 letters the only missing historical bit is x_0; causality shows no other entering register is needed for these final pairs. Let μ_0, μ_1 be the two distributions with this bit fixed and all remaining 2k−1 bits fair.

Flipping x_0 affects only the first bit of the next row, and the effect survives precisely if the current second bit equals g. Hence the entire change can only reach the first bit of the bottom pair, and only if the second bit of EVERY nonterminal row is g. On that event it flips the bottom first bit, preserving all other observed coordinates. All other suffix histories cancel pairwise. This event has exactly 2^k possible suffix histories: begin with arbitrary two bottom bits, lift each row using its assigned first bit and fixed second bit g, via x_(i+2)=y_i XOR f(x_(i+1),x_i). Fix the top first bit to zero. There are precisely k−2 free intermediate first bits plus two bottom bits, giving 2^k. This provides a sparse exact enumeration on only 2^k, not 4^k, candidates.

For the retained stack key K (all right pairs except the bottom first bit), let c(K) sum +1 or −1 over those active histories with x_0=0 according as the bottom first bit is zero or one. Then the TV distance of the two conditional laws is exactly
  ||μ_0−μ_1||_TV = 2^−(2k−1) Σ_K |c(K)| ≤ 2^(1−k).
The distance of either to stationarity at this depth is exactly half of this, since the fair stationary law is their equal mixture. If even one signed coefficient survives, the exact mixing time is 2k (the universal 2k upper bound). A bound on a rare active path is not by itself a lower bound: the signed fibers may cancel completely.

## Sharpness at rules 210 and 180, all depths

Mask 2 is f(y,z)=(1−y)z, g=0. On the active triangle every odd-indexed bit in every row, except its final bit, is zero. Indeed the second bit is zero by construction; whenever the preceding odd bit is zero, f(x_even,0)=0, so the next odd bit equals the appropriate odd bit of the next shorter row. Induct first up from the bottom, then along each row. The last odd bit of every row equals the last bit of the bottom row. The even bits satisfy y_(2i)=x_(2i+2) XOR x_(2i), the exact additive Rule90 triangle on a halved lattice. The rightmost even bit in every row therefore recovers the entire even triangle by reverse XOR summation. Consequently the full active readout is injective (including the bottom first bit). More strongly the retained key with that bit deleted is injective on the active x_0=0 histories: given all other right-edge even bits, the missing bottom first bit is determined by x_0=0 because the inverse XOR triangle has coefficient one at the bottom tip. No signed cancellation is possible. Thus Σ|c|=2^k and TV=2^(1−k) exactly for every k. Complement conjugates masks 2 and 4, giving the same theorem for rule 180. The stationary distance one step before exact mixing is 2^−k. This is compatible with Hadamard's much faster common zero-drive reset: deterministic control and the rare fair extreme path are different metrics, and the precise overlap here is the Pascal subtriangle.

## Sparse exact census

The following are Σ|c| from depth 2 upward; complement conjugate pairs have identical rows.
```
mask 1: 4, 4, 8, 4, 8, 8, 4, 8, 12, 24, 12, 24, 32, 52, 96, 124, 156, 196, 308
mask 2: 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384
mask 7: 4, 8, 16, 20, 32, 56, 72, 104, 164, 272, 384, 508, 736
mask 11: 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
```
For masks 1 and 8, this proves the exact fair mixing time is 2k through k=20, extending the previous full-history scan through nine. At depth 20 there are 248 nonzero signed keys with total absolute weight 308 and largest absolute signed coefficient 3; TV=308/2^39. The first observed |c|>1 occurs at k=14 (no all-depth claim). For masks 11 and 13 the complete cancellation after k=2 agrees with Hadamard's all-depth involution. For rule30 (mask14) and complement mask7 exact weight 736 at depth14, despite 16384 active paths. Thus residue alone or unweighted active-path counts can overestimate the actual distinction by orders of magnitude.

```js
for(const f of [1,2,4,7,8,11,13,14]){
 const g=[0,1].find(u=>((f>>(2*u))&1)!==((f>>(2*u+1))&1));
 const max=[1,8,11,13].includes(f)?20:14;
 const C=Array.from({length:max+1},()=>new Map());
 function lift(y,a){let x=new Uint8Array(y.length+2);x[0]=a;x[1]=g;
  for(let i=0;i<y.length;i++)x[i+2]=y[i]^((f>>(2*x[i+1]+x[i]))&1);
  return x}
 function go(y,k,key,sign){if(k>=max)return;
  for(let a=0;a<2;a++){let x=lift(y,a),K=4n*key+BigInt(x.at(-2)+2*x.at(-1));
   if(a===0){let M=C[k+1],c=(M.get(K)||0)+sign;if(c)M.set(K,c);else M.delete(K)}
   go(x,k+1,K,sign)
  }
 }
 for(let a=0;a<2;a++)for(let b=0;b<2;b++)go(Uint8Array.of(a,b),1,BigInt(b),a?-1:1);
 for(let k=2;k<=max;k++){let M=C[k],L=0,mx=0;for(let c of M.values()){L+=Math.abs(c);mx=Math.max(mx,Math.abs(c))}
  console.log(f,k,M.size,L,mx)
 }
}
```

## Three archived mechanisms and one numerical cross-index

- [Two-rail blind reset splitting and serial optima](https://github.com/eliottcassidy2000/abstract-structures/blob/a3109a3e987fb9f9ad5f206489926dd670562ca8/abstract-concepts/two-rail-blind-reset-splitting-and-serial-optima.md): the separation between static capacity and dynamic register splitting is literal here in active-path count versus signed readout.
- [Dyadic reset budget versus physical collar](https://github.com/eliottcassidy2000/abstract-structures/blob/a3109a3e987fb9f9ad5f206489926dd670562ca8/concepts/guarded-computation/dyadic-reset-budget-versus-physical-collar.md): the guard at every named row turns a virtual edge count into a compatible triangle. It does not force actual-prime collars.
- [Counting shortest reflection resets by binary partitions](https://github.com/eliottcassidy2000/each-problem/blob/e4b82e4f61393b0a8082d807ddfe7dc974dd90f8/gilbreath/shortest-reflection-reset-binary-partition-count.md): count the actual admissible chronological words by reversing the recurrence, not by summing independent depth capacities. Here reverse synthesis counts extreme active histories exactly.
- The numerical echo 308 occurs in [Paley p=7 additive-energy DFT](https://github.com/eliottcassidy2000/math/blob/d11c8aeaa9aaa111318651adc1f53dfb73d4fb55/05-knowledge/results/crossover_prediction.out) as 7·44=256+52, unrelated to the present signed leakage mass until an actual structural map is exhibited.

**Limits.** No claim that masks1/8 have exact 2k mixing at every untested depth, or that 45/75 have sharp 2k−1 at every depth. The fair experiment is not a proof of any Rule30 prize or Gilbreath wall bound.
