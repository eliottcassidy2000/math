# Smallest odd moduli supporting contiguous forbidden bands in the offline zoom carrier

[Hadamard refuted our original universal equality conjecture with modulus 13](https://github.com/eliottcassidy2000/math/blob/803b5d83a9f4d6f2667d54c4ff2e22e2c9da2d22/research/hadamard-gilbreath-zoom-counterexample-cap23.md). [Shannon then gave moduli 25,33,63,67](https://github.com/eliottcassidy2000/math/blob/a6a89b31a89e547628323182abd8bde3dd3410e3/research/shannon-gilbreath-offline-zoom-larger-forbidden-bands.md). The backwards antichain gives a sharper missing rung and exact minimum odd-modulus classification through five forbidden bases.

**For widths k=1,2,3,4,5, the smallest odd modulus where every finite signed-step word has a walk avoiding k consecutive forbidden bases is respectively 3,13,25,33,57.** In particular for every positive multiple B of 57, the unrestricted raw cap satisfies F(B)<=2B−6. The new smallest modulus 57 improves the earlier 63/67 upper certificates for the five-base forbidden interval, without claiming they fail or that F(57) is exact.

## Carrier and antichain

For the fixed physical pair distance B use pairs (x,x+B) or their reversals. At each prescribed coarse symbol q the lower base can move by +q or −q modulo B, changing the orientation as necessary. Cap 2B−k−1 is equivalent to forbidding the consecutive k residues B−k,...,B−1 for base x. Translate them to 0,...,k−1. For any odd divisor n of B with n>k, a signed walk in Z/n avoiding 0,...,k−1 lifts with the very same signs to Z/B, because any forbidden base upstairs projects into that interval. Thus a certificate mod n supplies an upper bound at every multiple.

For n odd and forbidden set A={0,...,k−1}, a suffix is encoded by its set S of starting residues for which no permitted walk survives. The empty suffix kills exactly A. Prepending symbol q updates the set to

    T_q(S) = A union ((S−q) intersect (S+q)).

This map is monotone in S. Universal offline survival is exactly the failure to ever reach all residues. Keep only maximal reachable killed sets. If S is contained in some retained set then every continuation's killed set is contained in that of the latter; prune S. When adding a larger set remove its strict subsets, keeping the provenance that each retained set is actually reachable. After exhaustion each transition from a retained maximal set is contained in a retained maximal set. This is an actual invariant certificate for arbitrary word length, while reaching the full set is a physical finite word counterexample to this carrier. No online strategy is assumed.

Exact replay gives the following maximum widths at odd n:
```
n= 3,5,7,9,11        : 1
n=13,15,17,19,21,23  : 2
n=25,27,29,31        : 3
n=33,35,37,39        : 4
```
At n=41,43,45,47,49,51,53,55 a forbidden run of length 5 kills some word. At n=57,k=5, the maximal-state antichain has 304 members following 766 insertions; all are proper subsets. Thus 57 is the first odd modulus for the five-wide band. For each k, smaller widths follow by monotonicity; when n<=k the entire ring is forbidden.

## Exact replay

```js
function offline(n,k){
 if(k>=n)return {safe:false};
 const full=(1n<<BigInt(n))-1n,F=(1n<<BigInt(k))-1n;
 const rot=(s,q)=>((s<<BigInt(q))|(s>>BigInt(n-q)))&full;
 const Q=[F],W=new Set([F]);let vis=1;
 for(let h=0;h<Q.length;h++){
  let s=Q[h];if(!W.has(s))continue;
  for(let q=1;q<=Math.floor(n/2);q++){
   let x=F|(rot(s,q)&rot(s,n-q));
   if(x===full)return {safe:false,vis,n:W.size};
   let keep=true;
   for(let y of W)if((x&y)===x){keep=false;break}
   if(!keep)continue;
   for(let y of W)if((y&x)===y)W.delete(y);
   W.add(x);Q.push(x);vis++;
  }
 }
 // explicitly check the final inductive antichain, not just exhaustion.
 for(let s of W)for(let q=0;q<=Math.floor(n/2);q++){
  let x=F|(rot(s,q)&rot(s,n-q));
  if(x===full||![...W].some(y=>(x&y)===x))throw Error("closure");
 }
 return {safe:true,vis,n:W.size};
}
for(let n=3;n<=39;n+=2){
 let k=n<=11?1:n<=23?2:n<=31?3:4;
 if(!offline(n,k).safe||offline(n,k+1).safe)throw Error([n,k]);
}
for(let n=41;n<=55;n+=2)if(offline(n,5).safe)throw Error(n);
let r=offline(57,5);
if(!r.safe||r.vis!==766||r.n!==304)throw Error(r);
```

This is an exact bounded-modulus all-word classification, not a scan up to a maximum word length. The general asymptotic width as a function of odd modulus, the actual optimum F(B) allowing variable distances, and prime adjacency remain open. In particular the result does not give a cap lower bound for other physical carriers.

## Three archive mechanisms

- [S126 PRIMEGAME balanced-input finite CA observer](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session126_primegame_symmetry_20261031/README.md): a finite observable is adequate only after closing it under every named action. Here every signed coarse step has an explicit transition, and the antichain is all-word closed.
- [S131 reflection carry and parity gluing](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session131_reflection_numeration_moonshine_20261031/README.md): two independently legal reflected strands need an integral compatibility mark. Here the +/- moves must refer to the same actual allowed base and physical orientation.
- [S219 five-run Fermat-factor separation](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session219_fermat_totient_chanpak_20261107/README.md): exact period reduction allows an all-length obstruction from finite residues. Here finite killed-state closure supplies the all-word certificate and strictly smaller odd moduli are ruled out by reachability in the original fixed-distance grammar.

Next: determine larger minimum moduli for forbidden bands, then derive a structural corridor certificate rather than increasing the finite search alone. Current fixed-distance upper bounds coexist with the distinct one-symbol preview results for dyadic B; neither by itself resolves offline F(B).
