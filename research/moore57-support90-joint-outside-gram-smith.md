# Joint Smith fingerprint of the full outside incidence at support 90

This is conditional on equality in the [90-site Moore-57 mod-five support bound](https://github.com/eliottcassidy2000/math/blob/31352c05c52490e8bc0c0c033344ddd4ad890c00/research/moore57-mod-five-eigenword-support-at-least-ninety.md). It requires no Gewirtz marks. It compares the signs on **the same outside sites**, supplementing the [separate five-packet fingerprints](https://github.com/eliottcassidy2000/math/blob/b5e18a762bf5725b0e0972831d57a312e0722dec/research/moore57-support90-packet-gram-local-cycle-fingerprints.md). It does not exclude support 90 or decide existence.

There are 45 support sites of each sign. Index the 2,025 two-packets by ordered opposite-sign pairs: every such pair has exactly one common neighbor and no two pairs use the same vertex. Let W be support-to-outside incidence using these columns and both five-packet sets (zero columns may be omitted). The two-packet incidence Gram adds 45I on each shore and J across shores. Thus, for C the union of both support-cycle adjacencies,
```
WWᵀ = 56I + J − C − C².
```
The off-diagonal J is essential: this is not the direct sum of the two separate full-incidence Grams.

## Exact joint 2-primary Smith data

For every cycle of length l, provisionally enter the following **positive exponents**:
- l odd: enter 1;
- l = 2 mod 4: enter 1,1;
- 4 divides l: enter v₂(l)+2 twice;
- additionally, if 3 divides l, enter v₂(l)+3 twice.

Now remove one exponent 1 per shore, and insert a single exponent 3. All unspecified entries are units. In particular, all changes from gluing the two shores through the named two-packets are isolated in their constant directions. In contrast to the separate five-packet Grams, the cycle-local contribution here reads factor 3, not factor 5.

**Proof.** Work over Z₂. Since each shore has odd size 45, its constant line splits integrally from its augmentation lattice. Set P(C)=56I−C−C². The J term vanishes on both augmentations. P takes each constant to 50 times itself. On the two named constant lines WWᵀ instead has matrix [[95,45],[45,95]], with unit entry and determinant 7000. This removes the two exponents 1 and inserts one exponent 3.

On a cycle use its shift S. Multiplying P by the unit −S² gives
```
(S² − 7S + 1)(S² + 8S + 1).
```
These monic factors are coprime mod 2, so CRT separates the cokernel over Z₂ into the quotients of the two quadratic orders by rho^l−1. For the first factor the order is unramified quadratic, with rho of order three mod 2. From rho³−1=8(6rho−1) and rho³+1=6(8rho−1), the valuation is 3+v₂(l) if 3 divides l and zero otherwise. Unramified quadratic multiplication supplies each positive exponent twice.

For the second factor let rho=−4+sqrt(15), with v₂(2)=1. Its order is the full ramified integer ring Z₂[sqrt(15)] (15 is 3 mod 4), with residue degree one. Both rho−1 and rho+1 have valuation 1/2 by their norms. Thus odd l gives valuation 1/2 and l=2 mod 4 gives valuation 1. Since rho²+1=−8rho, the fourth power first has difference valuation 4, and each subsequent squaring adds one. At l divisible by four the valuation is v₂(l)+2. A uniformizer to the first power gives one exponent 1 and one unit; valuation an integer k gives two exponents k, since the square of a uniformizer is 2 times a unit.

## What transferred and what did not

- [Linked CRT block isogeny distances](https://github.com/eliottcassidy2000/math/commit/fea29c621eb9ad6b58446446f1d2ee569b694d93) suggested retaining a shared named block rather than two marginal measurements. Here the mixed constant matrix is the actual shared read, not an analogy about isogenies.
- [Identical hexagonal packing with distinct hidden exponents](https://github.com/eliottcassidy2000/math/commit/f4790d0033121676ba35ff210fa6f7af34fede90) supplied the warning to keep Smith depth as well as binary rank. Here a twice-odd cycle and a multiple-of-four cycle can each supply two ramified slots but at different exponents.
- [Tate prefix counts versus unknown content](https://github.com/eliottcassidy2000/math/commit/d67785074753cca87cfecc5df07b84889108b725) suggested separating a global mode before counting local readout. Here that separation is integral on each odd shore. No Tate lifting or prime occurrence is inferred.

This still depends on the two cycle lists, not on which five-packets meet which. For a stronger obstruction, retain the grid of two-packet addresses in the next adjacency read before taking a Gram.

## Replay

The following exact mod-256 elimination checks each of the 41 single-cycle lengths and 643 pairs of shore partitions (all 643 partitions appear on each shore). These are checks of the symbolic formula, not of physical Moore completions.

```js
const mod=256;
const v2=x=>x===0?8:31-Math.clz32(x&-x);
function smith(B){
 B=B.map(r=>r.map(x=>x&255));const d=[];
 for(let k=0;k<B.length;k++){
  let a=k,b=k,v=8;
  for(let i=k;i<B.length;i++)for(let j=k;j<B.length;j++){
   const z=v2(B[i][j]);if(z<v){a=i;b=j;v=z;}
  }
  if(v===8)throw Error("precision");
  [B[a],B[k]]=[B[k],B[a]];
  for(let i=k;i<B.length;i++)[B[i][b],B[i][k]]=[B[i][k],B[i][b]];
  const u=B[k][k]>>v;let x=1;while(((x*u)&255)!==1)x+=2;
  for(let j=k;j<B.length;j++)B[k][j]=(B[k][j]*x)&255;
  for(let i=k+1;i<B.length;i++){
   const t=B[i][k]>>v;
   for(let j=k;j<B.length;j++)B[i][j]=(B[i][j]-t*B[k][j])&255;
  }
  if(v)d.push(v);
 }
 return d;
}
function block(n){
 return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{
  const d=Math.min(Math.abs(i-j),n-Math.abs(i-j));
  return d===0?54:d<=2?-1:0;
 }));
}
function predicted(n){
 const a=n%2?[1]:n%4?[1,1]:[v2(n)+2,v2(n)+2];
 if(n%3===0)a.push(3+v2(n),3+v2(n));return a;
}
const sort=a=>a.sort((a,b)=>a-b);
for(let n=5;n<=45;n++)if(String(smith(block(n)))!==String(sort(predicted(n))))throw Error("cycle "+n);
function* parts(n,m=5,p=[]){if(!n)yield p;for(let i=m;i<=n;i++)yield* parts(n-i,i,[...p,i]);}
const list=[...parts(45)];
for(let k=0;k<list.length;k++){
 const L=list[k],R=list[(k*197+11)%list.length],A=Array.from({length:90},(_,i)=>Array.from({length:90},(_,j)=>1));
 let base=0;
 for(const n of [...L,...R]){
  const B=block(n);for(let i=0;i<n;i++)for(let j=0;j<n;j++)A[base+i][base+j]+=B[i][j];
  base+=n;
 }
 const a=L.flatMap(predicted),b=R.flatMap(predicted);
 a.splice(a.indexOf(1),1);b.splice(b.indexOf(1),1);
 if(String(smith(A))!==String(sort([...a,...b,3])))throw Error("joint "+k);
}
```
