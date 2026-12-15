# A single adaptive checksum closes the one-lie first-digit budget over every three-phase field

The [fixed/adaptive one-lie split over F₄](https://github.com/eliottcassidy2000/math/blob/8e5c3116fff79812360b9d3c5ebcb94b58dff0ea/research/project11-three-slice-transverse-observer-sharp-fault-distance.md) closes with six adaptive reads, versus seven fixed. In fact the **exact adaptive budget is 2d+2 in transverse dimension d over every field with at least three elements**. The final read is the only adaptive one. The argument works over F₃ as well as F₄, and for arbitrarily large d it uses only one special coefficient, not d distinct directions. This is the supplied first-digit chart; it is not an arbitrary higher-digit correction theorem.

## Protocol

Choose the three phase parameters 0,1,τ with τ≠0,1, the covector Σ(x)=sum of the d coordinates, and a coefficient β≠0,1. First read all d coordinates at each of 0 and 1 and the checksum Σ at τ, for 2d+1 fixed reads. Subtract the reported phase-zero vector from both vector reports and its checksum from the third report. Clean underlying endpoints after this centering are b and v, with genuine inputs characterized by b=v; the normalized observed report is (0,r,z), with z claimed for (1−τ)Σ(b)+τΣ(v). Centering does not change which of the original reported positions are mismatches for any candidate underlying pair.

If r=z=0, report genuine. If neither case below applies, report departure. In the two other cases at most one more read is needed:
1. **r=0, z≠0.** At phase τ use Σ with the coefficient of any one coordinate multiplied by β. Expect zero for a genuine line.
2. **r=R e_j, R≠0.** Use the covector Σ_j obtained by multiplying the j-th coefficient of Σ by β. If z=0, read it at phase 1 and expect zero for a genuine line. If z=R, read it at phase 0 and expect βR. If z is neither, report departure without the read.

Each expected value refers to the centered scalar (subtract the same covector of the initially reported anchor). For d≥2 the last covector is neither a coordinate read nor the original checksum, so the scheme does not need repeated probes.

## Why the last read is honest, and why it works

A genuine pair with ≤1 bad reply has either b=v=0 (at most one nonzero among r's coordinates and z), or exactly one nonzero coordinate R of b=v. In the latter case the single error must be in the phase-zero vector read, forcing r=R e_j and z=R. These conditions are necessary even if the last query fails to occur. In the all-zero transcript a false pair cannot match 2d of the 2d+1 outputs: if b=v=0 they agree; if just one coordinate among the endpoint vectors is nonzero, the checksum is also nonzero because τ and 1−τ are units. So the zero transcript decides genuine.

For each listed nonzero transcript, **no candidate, genuine or false, matches all initial answers**: an exact candidate would have b=0,v=r and z=τΣ(r), which is excluded in all three nonzero branches. Therefore every remaining candidate already spent the one error. Its final reply must be honest. Inspect where its first error was:
- In case 1 any false completion has exactly one nonzero endpoint coordinate. At phase τ its motion is a single-coordinate vector with value z in that coordinate; the modified covector is nonzero there.
- In case 2 with z=0, if the error was not a coordinate of v then v=R e_j; the modified covector is nonzero. If the error was in v, then b=0 and the honest zero checksum forces Σ(v)=0. A nonzero such v differs from R e_j in one coordinate and must still have v_j=R: changing the j-th coordinate alone would give v=0. Hence Σ_j(v)=(β−1)R≠0.
- In case 2 with z=R, if the first error was not in b then b=0 and the phase-zero extra report is zero. Otherwise v=R e_j and the honest checksum forces Σ(b)=R. The sole nonzero coordinate of b is R. If its position is j, the line is genuine; in any other position the modified covector gives R≠βR.

Thus the policy needs exactly the known [adaptive lower bound 2d+2](https://github.com/eliottcassidy2000/math/blob/8e5c3116fff79812360b9d3c5ebcb94b58dff0ea/research/project11-three-slice-transverse-observer-sharp-fault-distance.md#adaptive-lower-bound-with-faults): follow the first 2d−1 genuine replies, make a false departure agree on that prefix by the pointwise rank obstruction, and split the two remaining replies between the candidates. This rules out 2d+1 even with adaptive regular scalar functions at the named points. For d=2, the resulting explicit five-fixed-plus-one-adaptive policy needs only one of x+βy (up to a swap of coordinate names) on a chosen phase. F₄ admits all three distinct phases even though six pairwise distinct projective directions do not exist. The fixed 7 and adaptive 6 budgets therefore genuinely differ.

The [Reed–Muller tournament tiling transfer](https://github.com/eliottcassidy2000/math/commit/3c3a18ed2781b76446a3ef83ba88103252eec476) motivates keeping a checksum and a marked coordinate rather than a whole second bank. [Paley-27 erasures](https://github.com/eliottcassidy2000/math/commit/fb22470b6b99dd4a044c5a9d293ff34861d93920) likewise separate direction availability from sample count, and the [golden quintic inverse tower](https://github.com/eliottcassidy2000/math/commit/b71ea8d931e57f53feaed7aa0740331ab9c29f77) is a reminder that residue directions need not control higher precision.

## Replay over F₄
```js
function mul(a,b){let r=0;for(;b;b>>=1){if(b&1)r^=a;a<<=1;if(a&4)a^=7;}return r;}
const reply=(x,y,t,j)=>{const v=x^mul(t,y);return j<2?(v>>(2*j))&3:(v&3)^(v>>2);};
const dot=(b,j)=>((b&3)^(b>>2)) ^ mul(3,(b>>(2*j))&3);
function decide(a,read){
 const b=a[0]|(a[1]<<2), u=(a[2]|(a[3]<<2))^b;
 const r=u&3,s=u>>2,z=a[4]^(b&3)^(b>>2);
 if(!r&&!s&&!z)return true;
 if(!r&&!s)return (read(2,0)^dot(b,0))===0;
 if(r&&s)return false;
 const R=r||s,j=r?0:1;
 if(!z)return (read(1,j)^dot(b,j))===0;
 if(z===R)return (read(0,j)^dot(b,j))===mul(2,R);
 return false;
}
// Multiplication of pairs is componentwise, not multiplication of packed bits.
const scale=(a,b)=>mul(a,b&3)|(mul(a,b>>2)<<2);
let n=0;
for(let b=0;b<16;b++)for(let u=0;u<16;u++){
 const clean=[b&3,b>>2,(b^u)&3,(b^u)>>2,dot(b^scale(2,u),0)^mul(3,(b^scale(2,u))&3)];
 for(let bad=0;bad<6;bad++)for(let d=0;d<4;d++){
  const a=clean.slice();if(bad<5)a[bad]^=d;
  const ans=decide(a,(t,j)=>dot(b^scale(t,u),j)^(bad===5?d:0));
  if(ans!==(u===0))throw Error([b,u,bad,d]);n++;
 }
}
if(n!==6144)throw Error(n);
```
