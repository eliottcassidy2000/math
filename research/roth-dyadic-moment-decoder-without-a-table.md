# A table-free lift for the first three dyadic moments

**Local result.** The [eight-slip optimizer](https://github.com/eliottcassidy2000/math/blob/0ef7ddb18c0997c2a017d7a0f8c172e1f9b3801f/research/roth-eight-dyadic-slips-exact-parity-moment-decoder.md) uses a fixed modulo-32 mixed-parity certificate. The [three-bit decoder](https://github.com/eliottcassidy2000/math/blob/4abbf477aeffec63943adaf1dd99f32b95635f45/research/roth-eight-slip-mixed-moment-three-bit-decoder.md) compresses the decision test but still uses the table for sufficiency and construction. Here is a direct lifting proof, including the seed, with a sharp nine-variable universality result for the three unconstrained moments.

The independently obtained [eight-variable table-free lift](https://github.com/eliottcassidy2000/math/blob/8d1f6d898b4f71a982fc66f1572d144ecf5f96fd/research/ramanujan_roth_eight_slip_mixed_moments_table_free_lift_20261215.md) uses the same normalized Jacobian. The additional results here are the prescribed-odd-count theorem for every \(n\ge8\) and the sharp universality threshold \(n=9\).

## Criterion and seed

Write \(Z,W,U\in\mathbb Z_2\) for the desired first, second and third power sums. For \(n\ge8\), a prescribed number \(o\) of odd entries, with \(0<o<n\), is possible if and only if
\[
Z\equiv W\equiv U\equiv o\pmod2,\qquad
o\equiv W-2(Z-U)\pmod8 .
\]
For necessity let \(k\) count the even entries congruent to 2 mod 4. Then \(W\equiv o+4k\pmod8\) and \(Z-U\equiv2k\pmod4\). The parity constraints are immediate. When \(n=8\) the congruence picks out the unique candidate \(o\in\{1,\ldots,7\}\), unless it is zero modulo 8. This is equivalent to the earlier three-bit predicate.

For the converse put \(T=(W-2U+o)/4\) modulo 4. The numerator is a multiple of 4 and \(T\equiv (Z-o)/2\bmod2\): subtract \(2(Z-o)\) from the numerator and use the congruence for \(o\) and equal parity of \(o,U\). Choose \(l,k\) with
\[
0\le l\le o,\quad 0\le k\le n-o,\quad
l\equiv (U-o)/2\pmod2,\quad k+l\equiv T\pmod4.
\]
We can ensure at least one of \(l,k\) is interior to its interval. Indeed whichever interval has length at least five contains both residues of either parity in its interior. Choose a value of the required parity on the other side (for \(k\), its parity is \(T-(U-o)/2\)); then assign the interior value from the large interval. The only remaining case is two lengths of four. If one required parity is odd, use its interior values 1 and 3; otherwise use 2 on one side and 0 or 2 on the other to hit either even total mod 4.

Use \(n-o-k,o-l,k,l\) copies of \(0,1,2,3\), respectively; call these entries \(a_i\), with moment sums \(Z_a,W_a,U_a\). At least three of the four classes occur. We have
\[
Z_a\equiv o+2T\pmod4,\quad U_a\equiv o+2l\pmod4,\qquad
W_a-2U_a\equiv -o+4T\pmod{16}.
\]
The last identity uses the four contributions \(0,-1,4,3\) modulo 16. Hence the target differences \((\Delta Z,\Delta W,\Delta U)\) satisfy \(\Delta Z,\Delta U\in4\mathbb Z_2\), \(\Delta W\in8\mathbb Z_2\), and \(\Delta W\equiv2\Delta U\pmod{16}\).

## Lift the scaled joint map

Set \(x_i=a_i+4t_i\). Use the three target coordinates \(\Delta Z/4,\ \Delta W/8,\ (\Delta U/4-\Delta W/8)/2\), all integral. The map on \(t\) is the sum of
\[
\left(t,\ at+2t^2,\ \frac{3a^2-a}{2}t+(6a-1)t^2+8t^3\right)
\]
over the entries. Choose three variables with distinct classes of \(a\) modulo 4, leaving all other \(t_i=0\). Modulo two the polynomial map itself is linear on the bits (because \(t^2=t\) there). Its columns are \((1,a,(3a^2-a)/2+1)\) modulo two; these are invertible for any three distinct classes of \(a\bmod 4\), since their last two entries give three distinct points of the two-bit plane. The Jacobian differs in the last row by adding the first row, so it too is invertible modulo two, everywhere. Solve the first bit, then solve one invertible three-bit linear system at each stage. Thus the scaled targets, and hence the original targets, all lift jointly. Truncating the resulting \(2\)-adic tuple yields ordinary integer representatives for any finite precisions.

For eight slips with unequal requested precisions, complete just the known low bits to the mod-8 criterion. If there is a mixed completion, the construction above supplies its seed without a table; if not, the original single-parity peeling still applies. This removes dependence on the finite certificate, not dependence on the actual named targets.

## Nine variables are necessary and sufficient for uniform three-moment coverage

With nine variables every target triple of equal parity works: the representative \(o\in\{1,\ldots,8\}\) always lies in the mixed range, including the residue-zero case \(o=8\). For eight variables the target \((Z,W,U)=(-4,-4,14)\) is impossible: it has \(o\equiv0\bmod8\), so there can be no mixed representative. All odd entries would give \(W\equiv0\bmod8\), while the target has \(W\equiv4\bmod8\). All even entries force \(U\equiv0\bmod8\), also impossible. Appending zeros proves failure for all shorter banks. Nine is the exact minimum for this unconstrained problem. It is not a claim that nine equally shallow *Roth slips* buy a better price (their elementary coefficients have different parity constraints), or that a terminal row changes.

## Archive map and replay

The [mixed-length coset jets](https://github.com/eliottcassidy2000/math/blob/6bfe83477462fef5c37c3ca45e4e9737983b878c/research/ramanujan_roth_coset_jet_mixed_precision_exact_reduction_20261215.md) keep their reduced evaluations on one named polynomial. Here the corresponding shared object is one scaled moment map; reading three targets separately would miss the residue-zero obstruction. Compare the [filtered congruence grid](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/witt-affine-congruence-grid-filtered-rank.md) and the [moment lift atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/e2369dd29cf9ed755b8c529e2d24d9a211d97dfd/concepts/residue-tree-precision/moment-design-lift.md). Neither an external read nor a local balanced-overlap repair is membership in the released terminal Roth rows. [Open docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka).

The replay exercises every accepted target with coordinates in \([0,15]\) for eight and nine variables and checks the lifted integer moments modulo 32. It is a check of the construction, not an ingredient of the proof.

```js
const mod=(x,m)=>(x%m+m)%m;
const pow=(x,j)=>x**j;
function mixedCountTest(n,o,Z,W,U){
  return o>0 && o<n && mod(Z-o,2)===0 && mod(W-o,2)===0 &&
    mod(U-o,2)===0 && mod(W-2*(Z-U)-o,8)===0;
}
function seed(n,o,Z,W,U){
  const T=mod((W-2*U+o)/4,4), ell=mod((U-o)/2,2);
  for(let l=ell;l<=o;l+=2)for(let k=mod(T-l,4);k<=n-o;k+=4){
    const c=[n-o-k,o-l,k,l];
    if(c.filter(y=>y>0).length>=3)
      return c.flatMap((cnt,r)=>Array(cnt).fill(r));
  }
  throw Error('missing seed');
}
function moments(a){return [1,2,3].map(j=>a.reduce((s,x)=>s+pow(x,j),0));}
function F(a,t){
  let R=[0,0,0];
  a.forEach((x,i)=>{
    const s=t[i];
    R[0]+=s; R[1]+=x*s+2*s*s;
    R[2]+=(3*x*x-x)/2*s+(6*x-1)*s*s+8*s*s*s;
  });
  return R;
}
let tested=0;
for(const n of [8,9])for(let Z=0;Z<16;Z++)for(let W=0;W<16;W++)
for(let U=0;U<16;U++)for(let o=1;o<n;o++){
  if(!mixedCountTest(n,o,Z,W,U))continue;
  const a=seed(n,o,Z,W,U), [z,w,u]=moments(a);
  const d=[(Z-z)/4,(W-w)/8,((U-u)/4-(W-w)/8)/2];
  if(!d.every(Number.isInteger))throw Error('bad scaled target');
  const inds=[...new Set(a)].slice(0,3).map(r=>a.indexOf(r));
  let t=a.map(()=>0);
  for(const step of [1,2,4,8,16]){
    const c=t;
    let found=false;
    for(let bits=0;bits<8;bits++){
      const guess=c.slice(); inds.forEach((idx,i)=>guess[idx]+=step*((bits>>i)&1));
      if(F(a,guess).every((x,i)=>mod(x-d[i],2*step)===0)){
        if(found)throw Error('multiple digit lifts');
        t=guess; found=true;
      }
    }
    if(!found)throw Error('missing digit lift');
  }
  if(moments(a.map((x,i)=>x+4*t[i])).some((x,i)=>mod(x-[Z,W,U][i],32)!==0))
    throw Error('moment mismatch');
  tested++;
}
console.log(tested);
```
