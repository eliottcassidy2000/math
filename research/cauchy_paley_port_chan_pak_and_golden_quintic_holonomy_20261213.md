# The eight-state Paley port, a prime/7-prime pair, and two quintic holonomies

The [eight-relabeling optimum](https://github.com/eliottcassidy2000/math/commit/b7d86340f97f7462c21e2c2be9e7bdf8f086bb72) counts the moving labeled boards in a nontrivial perfect-group orbit. It is not a Hamiltonian path count, and it is not the number of covering sheets. Here is an exact arithmetic consequence for this optimal port, and a separate five-root comparison with the old solvable quintic.

## 1. A Paley-7 port needs at least three even modules to leave multiples of 3

Write H(T) for the number of directed spanning paths and F_j(T) for the number of ordered covers by j nonempty directed paths. Substitute nonempty tournaments T_i for the seven vertices i of Paley(7), with all cross-arcs inherited from the frame. Let E be the set of indices of even-order T_i. Then
```
H(Paley(7)[T_i]) ≡ c(E) · ∏ H(T_i)  (mod 3).
```
The exact factor c(E) is 1 when E or its complement is a transitive triple, and 0 otherwise. Thus exactly 42 of the 128 parity patterns can support a path count prime to 3, and changing at most two vertices to nonsingleton modules can never suffice. This restriction is for this symmetric frame, not for [unrestricted Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

**Reduction.** Project a Hamiltonian path to its sequence of maximal runs in each module. The sequence coefficients are nonnegative integers, and a module with j runs contributes F_j(T_i). Because ordered path covers have j! possible orders, all terms with a run count ≥3 vanish modulo 3. The [archived slot polynomial](https://github.com/eliottcassidy2000/math/commit/7a4c509d672e18099b88046ac0dea2b4dbbf58b0) Q(t)=∑F_j binom(t,j) is in Z[t] and satisfies Q(−t)=(−1)^|T| Q(t) by the disjoint odd-cycle formula. Consequently F_2=Q(2)−2Q(1) is 0 modulo 3 for odd |T|, and −H(T) for even |T|. The only remaining normalized module vectors (F_1,F_2)/H are represented modulo 3 by a transitive singleton and a transitive pair; no division by H is necessary because this is a polynomial identity. The exact finite check below shows their Paley substitutions give c(E) as stated. For perspective, one uniformly attached nonsingleton module preserves an order-three stabilizer, but two ports can break the symmetry and the divisibility by three still survives.

The bare Paley board has H=189=27·7. Translating vertices acts freely on paths and gives 27 orbits of size seven, not a seven-path factor gadget. Moreover, ordinary ordinal sum multiplies H and cannot supply a factor seven by attaching a fixed tournament, since seven is excluded in the Chan–Pak problem. This explains why the eight-state holonomy does not give a universal p→7p construction.

**An explicit strong pair.** Double the vertices {0,1,2} with transitive pairs in Paley(7), arcs i→j when j−i is 1,2,4 modulo 7. These three vertices are transitive and the replay gives H=12889, prime by trial division through 113. On another board take a transitive body with one apex, using the body word 011101000110000101 (bit 1 means body vertex beats apex). Both boards are strong. The one-apex odd-cycle packing formula from [THM-5151](https://github.com/eliottcassidy2000/math/commit/7a4c509d672e18099b88046ac0dea2b4dbbf58b0) gives H=90223=7·12889. This is a verified prime/7-prime pair, not a transfer applying to every prime. It differs from THM-5151's earlier clock, whose prime term and later seven-divisible term are not multiples of *the same* prime.

## 2. Same five addresses, different solvability and board orbits

The [golden quintic session](https://github.com/eliottcassidy2000/math/commit/69fa13d48790a5aab607075e98043ef0e118b217) studies D_5(x)=x^5−5x^3+5x with right sides 3 and 7, whose common splitting group is the solvable affine group F20=C5⋊C4. Fix the same cyclic five-vertex tournament with differences {1,2}. Its full stabilizer in S5 is exactly the translations C5: an automorphism fixing a vertex fixes its directed two-vertex out- and in-neighborhoods pointwise. Therefore the orbit sizes on the *same board* are:
- solvable golden-quintic affine action: 20/5=4;
- perfect horned-exterior action A5: 60/5=12;
- full symmetric action: 120/5=24.

Exactly two of the four affine phases lie in the A5 orbit. Indeed an affine permutation has even sign exactly when its multiplier is a square modulo five, and the common stabilizer C5 consists of even permutations. Equivalently F20∩A5 is the dihedral group of order ten. Reversing a board corresponds to multiplier −1, so the two affine phases in the overlap are a board and its converse; the other two affine phases are odd relabelings. The other A5 states are not recovered just by recording the affine phase. This is an exact partial overlap, not an identification of the two actions.

The four-to-five threshold for the [horned exterior's perfect quotients](https://github.com/eliottcassidy2000/abstract-structures/commit/ae6f198ed0371a0c5143f24a2ea1412b1df31649) is group-theoretic: S4 is solvable and S5 contains A5. Generic quintic monodromy can contain A5; the special golden quintics avoid that obstruction. The five-vertex topological collision and the four-phase golden carry are different phenomena. The [polarized golden pentagon](https://github.com/eliottcassidy2000/math/commit/6c00e92efa8b59e538b0d1cf8e0ab7633250a025) retains an integral lattice index even in the solvable case; it does not restore the exterior's missing commutator data. These are new finite comparison tools, not proofs of Chan–Pak, Hecke GRH, or absolute shtuka descent.

## Replay

```js
function H(mask) {
 const V=[];for(let i=0;i<7;i++){V.push([i,0]);if(mask>>i&1)V.push([i,1]);}
 const n=V.length,N=1<<n,A=V.map(([a,b])=>V.reduce((z,[c,d],v)=>z|((a===c?b<d:[1,2,4].includes((c-a+7)%7))?1<<v:0),0));
 const f=new Float64Array(N*n);for(let i=0;i<n;i++)f[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let last=s;last;last&=last-1){
  const j=31-Math.clz32(last&-last),w=f[s*n+j];if(!w)continue;
  for(let next=A[j]&~s;next;next&=next-1){const t=next&-next,i=31-Math.clz32(t);f[(s|t)*n+i]+=w;}
 }
 return f.slice(-n).reduce((a,b)=>a+b,0);
}
function transTriple(mask){
 const V=Array.from({length:7},(_,i)=>i).filter(i=>mask>>i&1);
 return V.length===3&&V.some(i=>V.filter(j=>[1,2,4].includes((j-i+7)%7)).length===2);
}
let m=0;for(let x=0;x<128;x++){const a=Number(transTriple(x)||transTriple(127^x));if(H(x)%3!==a)throw Error("parity table");m+=a;}
const p=H(7),word="011101000110000101";
let h=1;for(let a=0;a<word.length;a++)if(word[a]==="0")for(let b=a+1;b<word.length;b++)if(word[b]==="1")h+=2*2**Math.max(0,b-a-2);
if(m!==42||H(0)!==189||p!==12889||h!==7*p)throw Error("pair");
for(let j=2;j*j<=p;j++)if(p%j===0)throw Error("prime");
```

## Older archive connections

- [March Paley design](https://github.com/eliottcassidy2000/math/commit/93bc4e28126504e70c6f9ca4f5d069708016446b): classify parity by the induced triple, not simply the number of even modules. Exactly the transitive triples and their complements survive mod 3 here.
- [March golden exceptional points](https://github.com/eliottcassidy2000/math/blob/723863c754c324ae8011df893f3f98e806d28fe7/01-canon/theorems/THM-224-golden-exceptional-points.md): the golden ratio arose as a repeated eigenvalue of a **cubic** transfer. It supplies neither the five-sheet holonomy nor a radical solution to a generic quintic.
- [November prime slot-pair and seven-clock](https://github.com/eliottcassidy2000/math/commit/7a4c509d672e18099b88046ac0dea2b4dbbf58b0): the one-apex count supplies the exact second board here; hitting a multiple of seven somewhere in a clock is not the same as retaining a given prime part in a universal p→7p operation.
