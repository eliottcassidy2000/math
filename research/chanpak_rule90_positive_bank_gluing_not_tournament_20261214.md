# Positive integral bank gluing does not recover a tournament

**Proved.** For every bank size b≥2 and every prescribed congruence modulus M, there is a marked starting-count vector that glues uniquely from two labelings of the same tournament, is strictly positive integral, has the same exact total, and agrees coefficientwise modulo M with the original board, but is not the Hamilton-path starting-count vector of any tournament. All finite linear Rule 90 reads at that precision therefore agree. This is a marked feasibility obstruction, not a failure of the scalar Chan–Pak spectrum or an absolute shtuka construction.

The sevenfold counterexample and its physical gate were found in a background pass; I independently replayed it and extended it to arbitrary bank sizes and moduli here. The inputs are the [sevenfold integral seam](https://github.com/eliottcassidy2000/math/blob/8d930f3dec93fa3ec178f14d6101ff3c4cdd088d/research/rule90_chanpak_sevenfold_frobenius_integral_seam_20261214.md) and [Fano realization of mod-seven seam defects](https://github.com/eliottcassidy2000/math/blob/main/research/chanpak_fano_start_bank_universal_mod_seven_gluing_defects_20261214.md). This is a different failure: the seam congruences now **pass**.

## The physical maximum gate

Let a_v count Hamilton paths starting at v, and H their total. The [archived ending-path insertion](https://github.com/eliottcassidy2000/math/blob/e85391cdd2337901d73ebfabb95a368f02430b3a/05-knowledge/results/chanpak_increments_thm013_thm017_merge_20261104.md) after reversing arcs gives the dichotomy a_v=H or 2a_v≤H. For completeness, work with paths ending at v. If v is a sink, every Hamilton path ends there. Otherwise take its first out-neighbor u along a Hamilton path ending at v and insert v immediately before u. When u has a preceding vertex, that vertex beats v by the choice of u. The modified path does not end at v, and moving v back to the end recovers the original. This is an injection into the paths not ending there. In particular any entry strictly between H/2 and H is impossible. The gate is necessary, not claimed sufficient.

## The source board and the exact splice

Orient a transitive spine on n vertices and reverse only the arc from its first to its last vertex. Paths not using that reversal contribute the single increasing path. Any path using it is an increasing subset of the interior, then the last vertex, the first vertex, and the rest of the interior in increasing order. Hence H=1+2^(n−2); the two spine endpoints each start one path, and the interior counts are 2^0,…,2^(n−3), one each. Write P=2^(n−3)=(H−1)/2.

Place the labeled slots in banks of size b. Within a bank retain its sum as coarse data and b−1 differences from the last count as fine data. These uniquely specify the vector, by dividing the sum minus the sum of differences by b, provided it is integral. A transposition that raises one bank sum by bΔ and decreases another by bΔ, followed by keeping the original fine data, therefore adds Δ to every entry of the receiving bank and subtracts Δ from every entry of the donor. All other banks stay fixed.

For b=7 at order 14, use original banks
```
[2048,1,1,1024,512,256,1]
[2,4,8,16,32,64,128].
```
Swap the count 8 with the interior count 1, keeping the spine endpoints fixed. The new sums are 3850 and 247, and the original fine differences now reconstruct a strictly positive glued vector with entry **2049** out of **4097**. The physical gate excludes it.

## Any bank size and any prescribed precision

Write bM=2^r u with u odd. Choose d>⌊log₂ b⌋ with 2^d≡1 mod u (any sufficiently large multiple of the multiplicative order; for u=1 no constraint). Take n a multiple of b, n≥max(2b,r+d+b+3). Reserve P for the receiving bank and put 2^r in that bank. Set a=⌊log₂ b⌋ and take the donor bank to be the b powers of two with exponents r+d−a,…,r+d−a+b−1. These exist below P, and the receiving exponent r is below the donor range. Swap 2^r and 2^(r+d). Then
```
Δ = 2^r(2^d−1)/b ∈ M·Z_{>0}.
```
Since 2^a≤b, Δ is strictly smaller than the smallest donor count. It is also smaller than P. So every glued count is positive, the total remains H, and the glued receiving entry P+Δ lies strictly between H/2 and H. The integer vector differs from the actual starting vector only by multiples of M, coefficientwise. Thus every iterated integer Rule 90 stencil, reduced modulo M, gives the same result on both vectors. Choosing b=7 and M=2^k·7^a covers joint prescribed dyadic and septimal precision. The widths can grow with precision; this does not assert indistinguishability at arbitrarily high precision on a fixed board. The actual input is a genuine board in both charts, not a synthetic path polynomial offered as an actual board.

## What transfers, and what is lost

The [recent signed-clock atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c02f233d218d96a31dede3b0386dd87c69f70c18/cards/marked-ray-escape/signed-rule90-folds-and-chan-pak-clock-rank.md) distinguishes mod-2 agreement, reduced root order, and thick root multiplicity of a linear operator. This theorem says even retaining *all prescribed finite coefficient precision* and the exact augmentation leaves a separate physical realization question. An analogous rejection in Gilbreath is an independently checked odd-wheel mark for an otherwise indistinguishable deeper cone: [the consecutive-prime reference and its rejected replacement](https://github.com/eliottcassidy2000/math/blob/f68405ca362e7030789bf7fc4fe3aefe3f752c5a/research/gilbreath_shared_wheel_omission_actual_prime_gluing_obstruction_20261214.md). Neither transfer recovers the nonlinear object from its linear reads. [Ramified Frobenius](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md) remains a marked integral mechanism; no global mixed-characteristic object or descent is constructed.

- [July Kelvin–Farey certificate](https://github.com/eliottcassidy2000/math/blob/235e183b61c8b005663f1198106c1311660e0fbd/01-canon/theorems/THM-2056-kelvin-polar-farey-defect-certificate.md): the linearized gate retains a distinguished quadratic admissibility condition; likewise here an exact numerical gate must be tested in addition to linear gluing. No runner inequality is imported.
- [August sparse Keller support gate](https://github.com/eliottcassidy2000/math/blob/f9225a499f6304394ddace014fb5b18925eb45ce/01-canon/theorems/THM-3689-fully-transverse-two-by-two-sparse-support-gate.md): cancellation on a local support needs an extra global compatibility check to come from actual exponents. The tournament analogue is only the distinction between formal components and realizable data, not a Jacobian argument.
- [October rational charge orbit](https://github.com/eliottcassidy2000/math/blob/d7d706cdefff44023721176f7769c3912179e48e/05-knowledge/results/session35_dimensions_dualities_20261023/charge-dynamics/ELLIPTIC_CHARGE_DYNAMICS.md): algebraic and limiting readouts can be exact while leaving their proposed representation category unestablished. Here the rejected property is a literal graph witness, not existence of a conformal representation.

## Replay

An independent subset DP computes all starting counts at order 14. The symbolic BigInt checks test 221 (bank size, modulus) choices, including even widths and composite moduli with both 2- and odd-primary requirements.

```js

const pw=e=>1n<<BigInt(e),sum=A=>A.flat().reduce((a,b)=>a+b,0n);
function endpoint(n) {
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===0&&j===n-1?false:i===n-1&&j===0?true:i<j));
 const f=new Uint32Array((1<<n)*n);
 for(let m=1;m<1<<n;m++)for(let i=0;i<n;i++)if(m>>i&1){
  const rem=m^(1<<i);let t=0;
  if(!rem)t=1;
  else for(let j=0;j<n;j++)if((rem>>j&1)&&A[i][j])t+=f[rem*n+j];
  f[m*n+i]=t;
 }
 return Array.from(f.slice(((1<<n)-1)*n),BigInt);
}
function splice(B,i,j) {
 const C=B.map(x=>x.slice());[C[0][i],C[1][j]]=[C[1][j],C[0][i]];
 const D=B.map((a,k)=>{
  const U=sum(C[k]),v=a.slice(0,-1).map(t=>t-a.at(-1)),num=U-sum(v),b=BigInt(a.length);
  if(num%b)throw Error("integrality");
  const r=num/b;return v.map(x=>x+r).concat(r);
 });
 return {C,D};
}
function check(B,i,j,n,mod){
 const {C,D}=splice(B,i,j),H=1n+pw(n-2),P=pw(n-3);
 if(sum(B)!==H||sum(C)!==H||sum(D)!==H||D.flat().some(x=>x<=0n)||D[0][0]<=P||D[0][0]>=H)throw Error("physical gate");
 D.forEach((a,u)=>a.forEach((v,r)=>{if((v-B[u][r])%mod)throw Error("congruence");}));
 return D;
}
const B=[[2048,1,1,1024,512,256,1],[2,4,8,16,32,64,128]].map(a=>a.map(BigInt));
const canonical=endpoint(14);const expected=Array.from({length:14},(_,i)=>i===0||i===13?1n:pw(12-i));
if(canonical.some((x,i)=>x!==expected[i]))throw Error("independent endpoint DP");
if(check(B,1,2,14,1n)[0][0]!==2049n)throw Error("sevenfold fixture");
function build(b,m){
 const Q=BigInt(b)*m;let odd=Q,r=0;
 while(odd%2n===0n){odd/=2n;r++;}
 let d=1,at=2n%odd;
 while(at!==1n%odd){at=2n*at%odd;d++;}
 const log=Math.floor(Math.log2(b)),o=d;
 while(d<=log)d+=o;
 const n=b*Math.ceil(Math.max(2*b,r+d+b+3)/b);
 const pool=Array.from({length:n},(_,i)=>i===0||i===n-1?1n:pw(n-2-i));
 const del=(x)=>{const i=pool.indexOf(x);if(i<0)throw Error("missing power");pool.splice(i,1);return x;};
 const A=[del(pw(n-3)),del(pw(r))];
 const D=Array.from({length:b},(_,i)=>del(pw(r+d-log+i)));
 A.push(...pool.splice(0,b-2));
 const B=[A,D];while(pool.length)B.push(pool.splice(0,b));
 const glued=check(B,1,log,n,m);
 if(glued[0][0]-A[0]!==pw(r)*(pw(d)-1n)/BigInt(b))throw Error("shift");
}
let count=0;
for(let b=2;b<=18;b++)for(const m of [1n,2n,4n,7n,8n,9n,12n,15n,28n,49n,56n,75n,98n]){
 build(b,m);count++;
}
console.log({fixture:2049,total:4097,allWidths:count});

```
