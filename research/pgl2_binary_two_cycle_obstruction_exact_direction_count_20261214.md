# Exact quadratic descent obstruction count at sizes eight and nine

Let q be a power of two, K=F_(q²), σ:x↦x^q, and call a stable projective class **obstructed** if it has no σ-fixed representative. There are exactly

    q²(q−2)/32

obstructed classes at size eight and the same number at size nine. This gives the finite correction to [Erdős’s two-cycle asymptotic](https://github.com/eliottcassidy2000/math/blob/8da4bfcda0cf4f871e6fcc66c6bbf76872f348ac/research/pgl2_quadratic_descent_obstruction_sparse_two_cycles_20261214.md). The sharp classification is: normalize a translated lift to τ(x)=x^q+a with a+a^q=1. A bank of two finite τ-cycles (with or without infinity) descends exactly when the two affine four-planes have the same translation direction.

## Every two-cycle stabilizer fixes infinity

Let B be the union and H its linear stabilizer in PGL₂(K). The translation t:x↦x+1 equals τ² and lies in H, with unique fixed point infinity. Also τ normalizes H. By the characteristic-two case of [Faber’s subgroup classification](https://arxiv.org/abs/1112.1999), Theorem 6.1, either H fixes a point, is dihedral of order 2d with d odd, or is a subfield projective group. In the first case the point must be infinity. Below we exclude the others.

* **Dihedral.** On the two eigenpoints of the odd rotation group, the reflections act by swapping. Away from them, every rotation orbit has size d. Invariance of B implies |B|≡0 or 2 mod d, so the only possibilities for d>1 are 3 at size eight and 3,7,9 at size nine. The cyclic group of rotations is characteristic. Conjugation by τ induces some exponent b on it, and its square is conjugation by t, a reflection, so b²≡−1 mod d. No listed d permits this: reduce modulo 3 or 7.
* **Subfield group PGL₂(F_r).** The rational orbit has r+1 points. For every point outside the rational subline the stabilizer is either trivial or a nonsplit torus of size r+1, so every other orbit has at least r(r−1) points. To see the bound directly, a nonidentity projectivity can fix a nonrational point only if the point is quadratic over F_r (the fixed-point equation is quadratic); the projectivities fixing a quadratic point are multiplication by F_(r²)^* on an F_r-plane, modulo scalars. The r=2 case is the dihedral case already excluded. For r=4 or r≥16 there is no invariant set of size eight or nine. At r=8, B must be precisely the rational subline in a suitable coordinate. The subfield F₈ is contained in K, hence also in F_q. The conjugating projectivity to this subline can be taken over K (three points determine it). In that coordinate τ acts on the subline by a linear F₈ projectivity: σ fixes F₈ pointwise and the linear component sends three F₈ points to F₈ points. But τ has a four-cycle on B, and PGL₂(F₈) has no element of order four. This is a contradiction.

In particular adding or deleting infinity changes none of the linear stabilizer in this two-cycle layer.

## Equal directions and unequal directions

Write one finite τ-cycle as x+{0,1,u,u+1}, with u=τ(x)+x and u+u^q=1. Its direction depends on u modulo the line ⟨1⟩. The second finite cycle has a parameter v with the same trace condition.

If the directions coincide, translation by u preserves both four-planes and fixes infinity. The lift (translation by u)τ has square equal to translation by u+u^q+1=0. Its norm is trivial, so it is conjugate to pure Frobenius by finite-field projective Hilbert 90. Thus B descends.

If the directions differ, pass to the additive quotient K/⟨1⟩. The image of the eight finite sites is a set of four distinct points with sum u+v≠0 in this quotient. A nonzero translation preserving a four-set would pair its members into two pairs of the same difference and force zero sum. Thus H has translation subgroup exactly ⟨t⟩. As H fixes infinity, it consists of affine maps, and each affine slope must normalize ⟨t⟩, forcing slope one. So H=⟨t⟩, both stabilizing σ-lifts have order four, and B is obstructed.

The normalized banks have q/2 directions: the elements of trace one modulo ⟨1⟩. Each direction has q/2 different τ-cycles: for the fixed line {u,u+1}, exactly 2q starting sites produce that direction, since x↦x^q+x has fibers of size q, and each such cycle has four starts. Thus there are binom(q/2,2)(q/2)² different unordered pairs of different directions. For a fixed size (infinity bit fixed), each obstructed projective class contributes exactly q normalized banks. Indeed, for such a class the number of pairs (B',τ') with τ' conjugate to τ and preserving the bank is exactly |PGL₂(K)|, since H has two elements and both lifts are of the translated type. Divide by the number of conjugates of τ, namely |PGL₂(K)|/q. This gives q²(q−2)/32. For comparison, adding or deleting the marked point at infinity here preserves the *full* lifted stabilizer, not just the existence of an order-two lift. The general toggle for obstructions was [proved by Littlewood](https://github.com/eliottcassidy2000/math/blob/59c178d84801e641059e849d2741981126b4793e/research/grassmann_frobenius_intrinsic_involution_deletion_metagraph_20261214.md).

## Archive mechanisms and replay

- [July rational-grid certificate](https://github.com/eliottcassidy2000/math/blob/298bc6710e8f82177c04247608f20018bcd9071d/04-computation/lean/TournamentH7/TournamentH7/LRCGridValue.lean) distinguishes a finite marked exhaustion from a proof of the bound across all real inputs. Here a finite chart exhausts stabilizers in test fields only; the subgroup exclusion is what extends the result to every field.
- [July staircase Tutte referee](https://github.com/eliottcassidy2000/math/blob/5d82403d0bf6f73edd955fd2bfd7830f18531968/04-computation/tutte_staircase_referee_kps_S128c8.py) tests a closed form independently by exact enumeration. Here normalized three-point frames audit the structural count without using the subgroup classification in the replay.
- [July Lang–Weil-free deficiency](https://github.com/eliottcassidy2000/math/blob/57f3c4f72c38c906145033dfcbbbd337a509f187/04-computation/partition_deficiency_no_langweil_boxeph_S157.py) replaces a large ambient scan by a bounded structural witness. A polynomial witness and Schwartz–Zippel would only yield an asymptotic count here; passing to the four-point translation quotient is the extra exact read that keeps the finite correction.

This is a count for the two-cycle quadratic obstruction, not an absolute-shtuka comparison, and not an Erdős problem solution.

```js
function layer(q,mod){
 const Q=q*q, V=Array.from({length:Q},(_,i)=>i);
 function mul0(a,b){let x=0;for(;b;b>>=1){if(b&1)x^=a;a<<=1;if(a&Q)a^=mod;}return x;}
 const tab=V.map(a=>V.map(b=>mul0(a,b))), mul=(a,b)=>tab[a][b];
 function pow(a,n){let x=1;for(;n;n>>=1,a=mul(a,a))if(n&1)x=mul(x,a);return x;}
 const inv=V.map(a=>pow(a,Q-2));
 const c=V.find(a=>(a^pow(a,q))===1), tau=V.map(x=>pow(x,q)^c);
 const seen=new Set(), C=[];
 for(let x of V)if(!seen.has(x)){let a=[],y=x;do{a.push(y);seen.add(y);y=tau[y];}while(y!==x);C.push(a);}
 const D=(a,b)=>a===b?0:a===Q||b===Q?1:a^b;
 function count(B){
  function frame([a,b,c],x){return x===a?Q:mul(mul(D(x,b),D(c,a)),inv[mul(D(x,a),D(c,b))]);}
  const hash=(f)=>B.map(x=>frame(f,x)).sort((a,b)=>a-b).join(",");
  const ref=hash(B.slice(0,3));let n=0;
  for(const a of B)for(const b of B)if(a!==b)for(const c of B)if(c!==a&&c!==b)if(hash([a,b,c])===ref)++n;
  return n;
 }
 let counts=[{},{}];
 for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)for(let e=0;e<2;e++){
  const B=C[i].concat(C[j],e?[Q]:[]), n=count(B);counts[e][n]=(counts[e][n]||0)+1;
 }
 return [q,C.length,counts];
}
console.log(layer(4,19),layer(8,67),layer(16,283));
```

For each of the two sizes the stabilizer histograms (order 2, order 8) are (4,2), (96,24), (1792,224), respectively. The order-eight count is observed in the replay and is not needed for the proof above.
