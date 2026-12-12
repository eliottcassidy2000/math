# Four ternary relations: the one-coordinate obstruction stops at ten marked directions

This follows [Kaczynski's degree-eighteen and three-relation result](https://github.com/eliottcassidy2000/math/blob/06749f4d7a2d09b711aa6b138e1e368d1067050f/05-knowledge/results/kaczynski_erdos151_ternary_degree_eighteen_dual_relation_rank_20261212.md). It concerns the distinct-column core after deleting independent axes, complementary to [Ramanujan's repeat peeling](https://github.com/eliottcassidy2000/math/blob/340eaccb8bacac202a1664dabe03be13af82b53c/05-knowledge/results/ramanujan_erdos151_ternary_dual_repeat_peeling_preserves_phase_index_20261212.md).

**Theorem.** Let G present a simple set of ternary projective directions with relation dimension four. Let A be a four-row basis of ker G. Delete zero columns of A and assume the m remaining columns are pairwise projectively distinct. If m≥11, there is a linear character nonzero on every primal direction, even without a K4-free hypothesis. The threshold is sharp: ten columns already give K4-free examples with no one-coordinate character. This does not show failure of two-coordinate coloring or of Erdős #151.

## An exact Fourier dictionary

Choose signs ε independently in {±1}. For a nonzero functional u on the dual four-space, put w(u)=|{j:u·A_j ≠0}|. On orthogonal columns the character expectation is 1; elsewhere it is (ω+ω²)/2=−1/2. The two nonzero representatives of a projective u give the same weight. Thus

    Pr(Aε=0) = (1 + 2 Σ_H (−1/2)^w(H)) / 81,

where H runs over the 40 planes of PG(3,3) and w(H)=m−|S∩H|, S the dual column set. Satisfying signs are exactly the nonzero-on-all-directions words in row(G)=(ker G)^⊥. A zero column originally deleted contributes a free sign. Simplicity of G forbids a relation supported on only one or two directions, so w(H)≥3.

For 11≤m≤13 use the pointwise bound

    (−1/2)^w ≥ −(3w−25)^2/2048   (w≥3).

It is immediate for even w, an equality at w=3,7,9, strict at w=5, and follows for odd w≥11 by comparing the increasing squared term with the decreasing power. A point is outside 27 planes, and two distinct points are outside 18 planes together (each lies in 13 planes, and they share 4). Hence Σ w=27m and Σ w²=18m(m−1)+27m. The numerator of the probability is therefore at least

    1 − (162m²−3969m+25000)/1024.

It is positive at 11, 12, and 13. On the reduced nonzero-column core this gives at least 2, 16, and 24 sign words respectively.

For m≥14 use plane intersections. There is at most one weight-3 plane, since two would contain ≥2(m−3)−4 marked points. A weight-3 and a weight-5 plane cannot coexist, since they would contain ≥2m−12. There cannot be three weight-5 planes: by the pairwise intersection bound their union would contain ≥3(m−5)−12>m marked points. Dropping positive even terms, the absolute contribution of the negative terms *before* the factor 2 is at most max(1/8+39/128, 2/32+38/128)<1/2. This completes the theorem.

## Size ten: deterministic exact check

After selecting a basis of dual columns and applying a projectivity, the support contains the four standard points. We enumerate the remaining six projective columns among 36. Of 1,947,792 basis-normalized presentations, 1,915,200 give simple primal directions. The numerator test finds 532 presentations with no character. Their reconstructed primal Cayley graphs are all K4-free. These are presentation counts, not counts of projective equivalence classes.

For example choose the standard dual columns 1,3,9,27 and the six columns 4,7,10,19,28,55, using base-3 digits with the least significant digit in the first coordinate. If A=[I|B], a primal direction matrix is G=[−Bᵀ|I]. The no-character test uses the integer numerator of the Fourier sum scaled by 2^10; K4-freeness is checked as triangle-freeness of the signed neighbor link. The check does not give a two-phase palette for the 532 cases. Since all m≤9 are covered by degree eighteen once independent axes are removed, size ten is the only still-unpriced distinct four-relation core for that extension.

## Cross-session hooks

- The new **18** counts the planes missing two marked dual points. November's [Hamilton-cycle census](https://github.com/eliottcassidy2000/math/blob/2cfc7bba05d1a35d04876bb323ad1d39a62e7479/01-canon/theorems/THM-4862-one-exit-extension-law-the-readiness-digit-is-the-cycle-count-of-the-entry-attachment-fibonacci-bijection-ready-floors-through-order-10-and-the-full-digit-c2-sweep-realises-every-odd-number-in-307-26551.md) also has **18** nonisomorphic order-seven tournaments with exactly two Hamilton cycles; that is a finite class count, not an identification. The [September Syracuse harmonic run](https://github.com/eliottcassidy2000/math/blob/1197e1bfad1e7b762661776f3ececf23ede64a0c/05-knowledge/results/mazur_harmonic_mass_deep18_20260928.out) used **18** as a precision depth. The useful transfer question is what two-point statistics retain after forgetting the labels.
- The **29** nine-direction exceptions in the degree-eighteen result echo **29** numerically fitted [October Collatz near-return lines](https://github.com/eliottcassidy2000/math/blob/f9f4e5771230d7276649e14e3bed9b147f1c1bac/05-knowledge/results/collatz_parity_resonance_deterministic_trees_20261013.md). The common operation is character selection, not a common invariant. Here the full signed weight histogram determines the zero count exactly; a Collatz fit is numerical.
- The actionable next test is to quotient the 532 presentations projectively, then try Parmenides-style one-form-per-direction assignments before more general two-coordinate tables.

```js
const vec=(n,d)=>Array.from({length:d},(_,i)=>Math.floor(n/3**i)%3);
const P=Array.from({length:80},(_,i)=>i+1).filter(x=>vec(x,4).find(Boolean)===1);
const basis=[1,3,9,27], pool=P.filter(x=>!basis.includes(x));
const wBase=P.map(x=>vec(x,4).filter(Boolean).length);
const pw=pool.map(x=>P.map(y=>vec(x,4).reduce((s,v,i)=>s+v*vec(y,4)[i],0)%3!==0?1:0));
const w=wBase.slice(), ch=[], rows=Array(11).fill(0);
const inv=(x,d)=>vec(x,d).reduce((a,u,i)=>a+((3-u)%3)*3**i,0);
const diff=(x,y,d)=>vec(x,d).reduce((a,u,i)=>a+((u+3-(Math.floor(y/3**i)%3))%3)*3**i,0);
const witness=[];
function k4(){
 const x=basis.map((_,j)=>ch.reduce((s,q,i)=>s+((3-vec(pool[q],4)[j])%3)*3**i,0));
 for(let i=0;i<6;i++)x.push(3**i);
 const Y=x.flatMap(x=>[x,inv(x,6)]), set=new Set(Y);
 const A=Y.map((x,i)=>Y.map((y,j)=>i!==j&&set.has(diff(x,y,6))));
 for(let i=0;i<Y.length;i++)for(let j=i+1;j<Y.length;j++)if(A[i][j])for(let k=j+1;k<Y.length;k++)if(A[i][k]&&A[j][k])return true;
 if(witness.length<10)witness.push(ch.map(i=>pool[i]));
 return false;
}
const table=Array.from({length:11},(_,w)=>(-1)**w*2**(10-w));
function go(i){
 if(ch.length===6){
  rows[0]++;
  let s=1024;
  for(let j=0;j<40;j++){if(w[j]<3)return;s+=2*table[w[j]];}
  rows[1]++;
  if(s<0||s%81) throw Error(s);
  if(s)return;
  rows[2]++;
  if(k4())rows[3]++;else rows[4]++;
  return;
 }
 for(let t=i;t<=pool.length-(6-ch.length);t++){ch.push(t);for(let j=0;j<40;j++)w[j]+=pw[t][j];go(t+1);for(let j=0;j<40;j++)w[j]-=pw[t][j];ch.pop();}
}
go(0);
console.log({rows,witness});
```
