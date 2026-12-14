# A Frobenius-stable alphabet is not yet an equivariant bank decoder

This sharpens [the two-bank marked compiler](https://github.com/eliottcassidy2000/math/blob/5466fe38765a6631150b059a5099126101348ea3/research/weil_one_seam_two_bank_frobenius_difference_alphabet_20261214.md). A difference basis answers every digit after choosing a coordinate frame. Here demand that the choice itself transport under Frobenius in a *fixed* bank frame.

Let F=F_(2^e), e≥2, let φ(x)=x², and let S⊆F^× be the allowed nonzero marks. A decoder with B banks assigns a tuple of marks summing to a for each a∈F. Its equivariance condition is f(φa)=ρ φ(f(a)) for a fixed permutation ρ of bank indices with ρ^e=1. Forgetting order gives an equivariant multiset. The statements concern this finite rule and its Teichmüller lifts, not a physical automorphism swapping the two classes of paths in the underlying tournament.

## The exact bank count with the full palette

The minimum B, even if only multiset equivariance is required, is:

- **2 in even residue degree.**
- **The smallest prime divisor p of e in odd residue degree e≥3.** If the architecture requires a power of two, take the least power of two ≥p+1.

A single bank cannot encode zero. If banks are individually frozen (ρ=id), at a fixed target a∈F₂ every mark would have to be in F₂^×={1}; their digit sum could only be B mod 2. Thus **no fixed length works** with frozen banks, even if the palette is unrestricted. For odd e, no orbit of φ other than {1} on nonzero marks can have fewer than p elements. If B<p then fixed digits 0 and 1 can use only the fixed mark 1 even with permutation allowed, so one of the two target sums is impossible. This also rules out the two-bank equivariant format in odd degree irrespective of the palette.

Here are explicit fixed actions attaining the bounds. In even degree let ρ be a swap. Choose one representative of each digit orbit, of size d dividing e. If d is even, φ^d acts trivially on the two chosen nonzero marks in F_(2^d), whose sum can be any digit there. If d is odd, 2d divides e and you choose x in F_(2^(2d))^× with trace x+φ^d(x)=a; use (x,φ^d(x)). A nonzero choice for a=0 exists because the trace kernel is the subfield. This tuple is fixed by (ρφ)^d, so equivariant extension around the digit orbit is consistent.

In odd degree let ρ be a single p-cycle. If p does not divide d, then pd divides e and ρ^d is a p-cycle. Fill its slots in the order of ρ^d with the successive φ^d conjugates (in the direction that gives (ρφ)^d-invariance) of a nonzero element whose trace from F_(2^(pd)) to F_(2^d) is a. Again the kernel is nontrivial. If p divides d, ρ^d=id and d≥p: choose p nonzero elements in F_(2^d) with that sum, using a triple and padding by equal pairs. For nonzero a the triple (a,1,1) works; for zero use distinct nonzero b,c and b+c. For B larger than p, give the other slots trivial action and fill them with 1, changing the target of the p-cycle by (B−p) mod 2. Thus any permissible larger power of two is achieved. In degree one no fixed-length universal decoder using only nonzero marks exists.

Equivariance of the tuple implies equivariance of its sum of Teichmüller lifts, since permuting summands leaves that integral sum alone. Thus this rule can be used at each precision stage of the marked compiler in the same Frobenius frame. It still supplies local arithmetic digit data, not a global absolute shtuka and not an exact ordinary Chan–Pak count selector.

## Exact palette cost for two swapped banks

For even e, a φ-stable palette S works with the swap **iff** it meets both conditions for every divisor d of e:
- d even: the palette restricted to F_(2^d) has every element of F_(2^d) as a sum of two members.
- d odd: the traces x+φ^d(x) with x in S∩F_(2^(2d)) cover F_(2^d).

The preceding orbit proof gives sufficiency. Necessity holds for all elements fixed by φ^d, not merely for those of exact degree d: their assigned tuple must be fixed by (ρφ)^d. In particular S must contain 1 (zero in the fixed field needs a repeated fixed mark). Merely asking for a stable difference basis misses the subfield conditions.

Using a normal basis, φ is cyclic rotation on e binary coordinates, and 1 is the unique nonzero vector fixed by that rotation. An exact orbit search gives the following counts:

| degree | minimum stable difference basis (no fixed mark required) | minimum equivariant two-bank alphabet |
|---:|---:|---:|
| 2 | 3 | 3 |
| 3 | 6 | impossible |
| 4 | 6 | 7 |
| 5 | 11 | impossible |
| 6 | 14 | 15 |
| 7 | 22 | impossible |
| 8 | 28 | 31 |

In degree eight, even a stable size-29 difference basis containing 1 need not satisfy the subfield requirements; no palette of size below 31 satisfies the full test. The code searches entire Frobenius orbits with only the elementary pair-count pruning. Normal-basis coordinates do not use multiplication; the tests are XOR, rotation, fixed spaces and trace sums.

For comparison, without stability there is a size-20 alphabet in degree seven and a size-at-most-27 alphabet in degree eight by the [linear covering-code bounds of Davydov, Marcugini and Pambianco, Table 5.1](https://arxiv.org/abs/2511.02542). Those are bounds for a different, unrestricted alphabet problem.

## Replay

```js
function exactStable(e,max,withOne){
 const n=1<<e,orb=[],seen=new Uint8Array(n),rot=x=>((x<<1)&(n-1))|(x>>(e-1));
 for(let x=1;x<n;x++)if(!seen[x]){let a=[];for(let y=x;!seen[y];y=rot(y)){seen[y]=1;a.push(y)}orb.push(a);}
 orb.sort((a,b)=>a.length-b.length||a[0]-b[0]);
 function nested(){const tick=(x,d)=>((x<<d)&(n-1))|(x>>(e-d));for(let d=1;d<e;d++)if(e%d===0){const seen=new Uint8Array(n),U=B.filter(x=>tick(x,d)===x);if(d%2){for(const x of B)if(tick(x,2*d)===x&&B.includes(tick(x,d)))seen[x^tick(x,d)]=1;}else{for(const x of U)for(const y of U)seen[x^y]=1;}for(let x=0;x<n;x++)if(tick(x,d)===x&&!seen[x])return false;}return true;}const fixed=orb[0].length===1?orb[0]:null;if(!fixed||fixed[0]!==n-1)throw Error("fixed");
 let B=withOne?fixed.slice():[],C=new Uint16Array(n),covered=0,nodes=0;
 const lower=Math.ceil((1+Math.sqrt(1+8*(n-1)))/2);
 function extend(o){for(const x of o){for(const y of B){if(!C[x^y]++)covered++;}B.push(x);}}
 function back(o){for(let j=o.length-1;j>=0;j--){let x=B.pop();for(const y of B){if(!--C[x^y])covered--;}}}
 function f(i,K){
   nodes++;if(covered===n-1&&nested())return B.slice();
   if(K<0 || n-1-covered>K*B.length+K*(K-1)/2)return null;
   for(let j=i;j<orb.length&&orb[j].length<=K;j++){const o=orb[j];extend(o);let z=f(j+1,K-o.length);if(z)return z;back(o);}
   return null;
 }
 for(let s=lower;s<=max;s++){let a=f(withOne?1:0,s-B.length);if(a)return {e,s:a.length,withOne,nodes,S:a};}
 return {e,withOne,nodes,none:max};
}
for(let e=2;e<=8;e++) {
 const regular=eval("("+exactStable.toString().replace("covered===n-1&&nested()","covered===n-1")+")");
 console.log(e,regular(e,34,false).s,e%2?"impossible":exactStable(e,35,true).s);
}
```

Atlas links: [marked Witt ghosts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/2026-12-14-witt-ghosts-and-vertex-marks.md) distinguish a scalar reading from a marked transport; [the two absolute-fold branches](https://github.com/eliottcassidy2000/math/blob/cf05a8c20d78e8e3e9d98c22084fec3ea413c54c/research/rule90_absolute_fold_gluing_and_chan_pak_dyadic_read_20261214.md) show why a 2-Frobenius self-map can drop a branch; [the Petersen physical/scalar split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-fifteen-rule90-physical-versus-scalar.md) cautions that a bank permutation should not be declared a geometric symmetry without a separate lift.
