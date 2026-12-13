# A hot mark is worth at most three cold marks, and three is sharp

**Proved for a certified cap-three cone, not for entry into the cap.** Start from the [cap-three interval chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/gilbreath-decimated-cap-two-veto.md) and [Ramanujan's unit-cost cold budget](https://github.com/eliottcassidy2000/math/blob/35771414b4ecd24d09d5fb08407e755b01119334/research/ramanujan_triangular_grid_zero_seed_residual_gilbreath_20261213.md). This is different from the [fault-tolerant cold budget](https://github.com/eliottcassidy2000/math/blob/64fc418830292bed03013dc11fa1245a361d6770/research/gilbreath_cap_three_fault_tolerant_cold_certificates_20261213.md): the hot marks here are deliberately certified, not read errors.

With parity known, the apex high bit is a squarefree XOR polynomial on top marks, 0 for cold (heights 1,2) and 1 for hot (heights 0,3). Substitute any existing marks and cancel duplicates. The surviving monomials are intervals in the ordered set of free sites. Assume no constant survives, so setting every free mark cold is a certificate.

**Conversion.** If C newly cold sites and H newly hot sites force the residual polynomial identically zero, then the following is an all-cold certificate: take C, H, and each immediate neighbor of each site of H in the free order. Its cost is at most |C|+3|H|. Indeed a surviving interval I missing this entire set is neither killed nor shortened. To cancel it, a different surviving interval J must turn into exactly I by deleting hot sites. Then J properly extends I on one end, and the immediate neighbor of I on that side is a hot site. This contradicts I missing the set. By uniqueness of the Boolean multilinear representation the polynomial cannot be identically zero if such an I exists.

**No prior marks.** The original Lucas windows have a common length (also allow the zero polynomial). More generally, if residual monomials form an inclusion antichain, mixed marks cannot beat cold marks at all: an interval disjoint from C∪H cannot cancel against a projection of a proper superset, and hence C∪H must already hit every interval. The advantage comes from shortening unequal amounts during earlier pinning. With a surviving constant, cold-only may be impossible even when mixed works; z₀⊕z₁ after z₀=1 already shows this.

**Sharp actual cone.** Take 18 top sites numbered 0 through 17, parity p_i=C(i,2) mod 2. Its second parity row is all 1 and its later rows all 0. At height two the high bit is the product of the three ancestral extreme marks: an odd output can be high only at the extreme 3, whose full cone must have heights 0 or 3. From there the even rows update their high bits by XOR. The remaining 15 XOR steps select all 16 windows of length three (Lucas at 15).

On each of the blocks [0,6] and [8,14], leave the three odd-spaced interior positions free (1,3,5 and 9,11,13) and pin the other four block positions hot. Pin 7,15,16,17 cold. Then the two independent blocks each contribute
```
a + h + b + ah + hb.
```
Any cold-only certificate must hit every singleton, costing six after the existing pins. Certifying the two middle marks hot makes each block identically 1, and those constants cancel. One new mark cannot work: the untouched block remains nonconstant on disjoint variables. Thus the mixed optimum is two and the cold optimum six. In the real prime problem neither the cap, the parity/pin structure, nor the availability of any desired outcome is supplied by this theorem.

**Replay:** 286,890 candidate extensions and 204,796 successful conversions across widths 2–6 with existing hot pinning, and the width-18 exact sharp example. This does not count adaptive queries or tolerate erroneous hot certifications.

```js
function intervals(p){
 const n=p.length, rows=[p], masks=new Set();let w=[1];
 for(let t=1;t<n;t++) rows.push(rows[t-1].slice(1).map((x,i)=>x^rows[t-1][i]));
 function flip(x){if(masks.has(x))masks.delete(x);else masks.add(x);}
 for(let t=n-1;t>=0;t--){
  const b=Array(n-t+1).fill(0);
  for(let i=0;i<w.length;i++)if(w[i]){
   if(rows[t][i])flip(((1<<(t+1))-1)<<i);
   else if(t===0){flip(0);flip(1<<i);}
   else {b[i]^=1;b[i+1]^=1;}
  }
  w=b;
 }
 return [...masks];
}

const F=(n,p)=>intervals(Array.from({length:n},(_,i)=>p>>i&1));
const w=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function sub(F,C,H){let z=new Set();for(let m of F)if(!(m&C)){m&=~H;if(z.has(m))z.delete(m);else z.add(m);}return [...z];}
const bits=a=>a.reduce((m,i)=>m|(1<<i),0);
const eq=(a,b)=>(""+a.slice().sort((a,b)=>a-b)===""+b.slice().sort((a,b)=>a-b));
const q=[1,3,5,9,11,13];
const knownHot=bits([0,2,4,6,8,10,12,14]), knownCold=bits([7,15,16,17]);
const p=bits(Array.from({length:18},(_,i)=>i).filter(i=>i%4>=2));
const got=F(18,p);
const target=q.concat([]).map(i=>1<<i).concat([[1,3],[3,5],[9,11],[11,13]].map(bits));
const G=sub(got,knownCold,knownHot);
if(!eq(got,Array.from({length:16},(_,i)=>7<<i))||!eq(G,target)||sub(G,0,bits([3,11])).length||q.some(i=>!sub(G,0,1<<i).length))throw Error("sharp");
let checks=0,certs=0;
for(let n=2;n<=6;n++)for(let p=0;p<1<<n;p++) {
 const fs=F(n,p);
 if(new Set(fs.map(w)).size>1)throw Error("uniform");
 for(let H0=0;H0<1<<n;H0++){
  const G=sub(fs,0,H0);if(!G.length||G.includes(0))continue;
  const U=[...Array(n).keys()].filter(i=>!(H0&(1<<i)));
  for(let q=0;q<3**U.length;q++){
   let H=0,C=0,b=q;for(const i of U){const d=b%3;b=(b-d)/3;if(d===1)C|=1<<i;if(d===2)H|=1<<i;}
   checks++;if(sub(G,C,H).length)continue;
   certs++;let T=C|H;for(let k=0;k<U.length;k++)if(H&(1<<U[k])){if(k)T|=1<<U[k-1];if(k+1<U.length)T|=1<<U[k+1];}
   if(G.some(m=>!(T&m))||w(T)>w(C)+3*w(H))throw Error("cover");
  }
 }
}
console.log({checks,certs,sharp:{cold:6,mixed:2}});
```
