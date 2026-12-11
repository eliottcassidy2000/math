# Complete cubic-level exception list for Paley conference signs

**Theorem.** In the projective Paley conference sign model at primes p≡3 mod 4 where least apolar degree three is possible (p≥11), every degree-three sign vector is a completed signed conference column with two flips, except precisely the 880 irreducible-cubic sign vectors at p=11 (one opposite-sign pair per irreducible cubic). The count is therefore 4(p+1) binom(p,2) for p≠11 and 3,520 at p=11. This concerns the apolar-degree-three level and not higher levels or the realizability of all profiles in a cubic extension.

We use the conference form, energy and confluent expansion from [Riemann's Hamming-shell result](riemann_paley_fixed_apolar_degree_eventual_hamming_spheres_20261211.md) and the odd-magnitude energy packing from [Weil's cutoff improvement](https://github.com/eliottcassidy2000/math/commit/259644c0d12a82c388e391cb57af5c05513c2ae4). The critical sharpening is to count opposite residues **together**, directly from the sign norm, and charge half-poles at nonrational roots.

## Nonsplit or repeated operators cannot survive p≥127

In a finite rational chart avoiding the operator roots at infinity, the evaluated form is one branch of
```
S(x) = Σ_i Z_i(x) R_i(x),   Z_i²=(x−rho_i^p)/(x−rho_i),
R_i(x)=Σ_(j<m_i) c_(i,j)/(x−rho_i)^j.
```
As in the confluent expansion, each top coefficient is nonzero by minimality. For any magnitude y, take N_y(x)=∏_signs(y−Σ_i ±Z_i R_i). It is rational, nonzero for a repeated or a nonrational root (its unique pole term cannot cancel on any branch), and bounded at infinity. Crucially N_−y=N_y, since opposite sign patterns pair up and the product degree is even. Hence **both** residues ±y together are bounded by the pole degree, not twice that degree.

There are four nonsimple-split types for cubic operators over F_p. For an irreducible cubic there are eight branches and three simple half-poles, hence pole degree at most 12. For a quadratic orbit plus a rational simple root the same calculation gives at most 8. For a rational double plus simple root there are four branches with at most one pole of order 1 each, giving at most 4. For a rational triple root there are two branches with one pole of order 2, also 4. Roots not on the rational evaluation rays affect the pole degree but do not remove rays from the count. For a uniform bound keep n≥p−3 finite rational nonroot rays. At most 12 can take any given odd absolute weight. Packing the smallest magnitudes at capacity B=12 costs at least 4 n³/(3B²)−n/3: equality holds for n a multiple of B by summing odd squares and the intermediate cost is the secant of a convex function. The uniform lower bound (p−3)³/108−p/3 exceeds the full available energy p(p+1) for p≥127 (the difference is positive and increasing there). This excludes all four types in that range.

## Three distinct split roots already give the shell at p≥31

Normalize the first linear form to 1, leaving p finite rays. The other two forms have distinct roots. On the p−2 rays outside those two roots, each of the four relative character patterns occurs at least (p−3)/4 times. Expand its indicator: both one-factor sums and the two-factor sum on this domain have magnitude at most 1. Thus the count is at least (p−5)/4 and integrality sharpens it as stated because p≡3 mod 4.

Let s_{++},s_{+-},s_{-+},s_{--} be the four odd integer lifts in [-p,p] (choose either optimal lift at residue zero; energy depends only on magnitude). Put D=p(p+1)/(p−3). Then Σ s²≤4D. The linear relation s_{++}+s_{--}−s_{+-}−s_{-+}=0 mod p has even left side and magnitude ≤4√D<2p for p≥31. It therefore holds over the integers. The four s are exactly w₁±w₂±w₃ for integer coefficients, with Σ w_i²≤D. In particular at any nonroot ray the raw value has magnitude at most √(3D)<p and is odd; at a root it omits one coefficient and has magnitude ≤√(2D). These conclusions carry back to the original projective representatives: scaling a representative contributes only the quadratic sign.

There is at least one odd coefficient, since their sum is odd. Each odd coefficient forces its root's raw value to be even and hence its actual odd lift to have magnitude ≥p−√(2D). Two such roots exceed the energy budget: 2(p−√(2D))²>p(p+1) at p=31 and thereafter, since √(2D)/p and √((p+1)/(2p)) both decrease. Therefore t=Cᵀw±p e_j, with just one repaired root j. Applying C/p gives ε=w±C e_j. At j the only possible coefficient is ±1; the other two nonzero coefficients are ±2 and flip precisely those entries of the same column. The converse and the unique anchor follow from the standard Vandermonde shell construction (the anchor absolute weight is p−4 and the other absolute weights are at most 5).

## Exact finite orbit scan

The remaining primes are 11,19,23,31,43,47,59,67,71,79,83,103,107. Each of the four cubic types in the first section is one projective orbit, and the split simple type also is one. For three rational points, use projective triple transitivity. For an irreducible quadratic pair plus a rational point, send the rational point to infinity; affine maps act transitively on the conjugate pairs because any nonrational element is an F_p-linear affine combination of any other. For an irreducible triple, PGL2 acts freely and transitively on degree-three elements by order and the quadratic equation for a fixed point. Multiplicities cause no additional cases. The action is a signed permutation on the physical sign vectors. So scanning one operator per type is exhaustive, not a sampling argument.

The cubic Hankel annihilator recurrence determines the divided-power coefficient string from its first three values. For each of the p³ choices per representative, evaluate on all rays, take odd lifts, test conference energy, and then test C t=±p coordinatewise. At a zero residue consider both ±p; two zero residues already exceed the energy. Finally the Hankel rank test discards lesser apolar degrees. Split-simple scans at 11,19,23 each have exactly 12 signed shell vectors per representative split triple. No repeated or quadratic-plus-linear type survives at any cutoff prime. Exactly two opposite vectors survive for the irreducible representative at p=11 and none at the other primes. This agrees with the independently exhibited exceptional orbit and closes the all-prime list.

```javascript
const run = ()=>{
const rows=[];
function prime(p){for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;}
for(let p=11;p<=107;p+=4){if(!prime(p))continue;const d=(p-1)/2,R=p+1,mod=x=>(x%p+p)%p;
const sq=Array(p).fill(-1);sq[0]=0;for(let x=1;x<p;x++)sq[x*x%p]=1;
const inv=Array(p).fill(1);for(let x=2;x<p;x++)inv[x]=(p-Math.floor(p/x)*inv[p%x]%p)%p;
let ch=[1];for(let j=1;j<=d;j++)ch[j]=ch[j-1]*(d-j+1)*inv[j]%p;
const ev=Array.from({length:p},(_,x)=>{const z=Array(d+1).fill(1);for(let i=1;i<=d;i++)z[i]=z[i-1]*x%p;return ch.map((c,j)=>c*z[d-j]%p);});
const irrquad=Array.from({length:p-1},(_,j)=>j+1).find(j=>sq[j]===-1);
let irr;for(let a=0;!irr&&a<p;a++)for(let b=1;!irr&&b<p;b++)if(!Array.from({length:p},(_,x)=>((x*x+a)*x+b)%p).includes(0))irr=[b,a,0];
const ops=[[0,0,0],[0,0,-1],[0,-irrquad,0],irr,[0,2,-3]];
function rank3(A){const B=A.map(r=>r.slice());let m=0;for(let j=0;j<3;j++){let i=m;while(i<B.length&&!B[i][j])i++;if(i===B.length)continue;[B[m],B[i]]=[B[i],B[m]];let s=inv[B[m][j]];for(let k=m+1;k<B.length;k++){let q=B[k][j]*s%p;for(let e=j;e<3;e++)B[k][e]=mod(B[k][e]-q*B[m][e]);}m++;}return m===3;}
let out=[];
for(let k=0;k<ops.length;k++){
 if(k===4&&p>=31)continue;
 let a=ops[k];
 const bases=Array.from({length:3},(_,i)=>{let g=Array.from({length:3},(_,j)=>+(i===j));for(let j=3;j<=d;j++)g[j]=mod(-a[0]*g[j-3]-a[1]*g[j-2]-a[2]*g[j-1]);return g;});
 const W=ev.map(l=>bases.map(g=>mod(l.reduce((s,x,j)=>s+x*g[j],0))));W.push([1,0,0]);let total=0,outside=0;
 for(let i=0;i<p;i++)for(let j=0;j<p;j++)for(let k2=0;k2<p;k2++){
  let ts=[],norm=0,Z=-1,max=0;for(let r=0;r<R;r++){let [a0,a1,a2]=W[r],t=(a0*i+a1*j+a2*k2)%p;if(t===0)Z=r;if(!(t&1))t-=p;ts.push(t);norm+=t*t;max=Math.max(max,Math.abs(t));if(norm>p*R)break;}
  if(norm!==p*R||ts.length!==R)continue;
  let G=bases[0].map((v,h)=>mod(v*i+bases[1][h]*j+bases[2][h]*k2));if(!rank3(G.slice(0,-2).map((_,h)=>G.slice(h,h+3))))continue;
  for(let s=0;s<=+(Z>=0);s++){
    if(s)ts[Z]=p;let ok=true;
    for(let x=0;x<R;x++){let v=0;for(let y=0;y<p;y++){let z=y-x;if(z<0)z+=p;v+= (x===p ? -1:sq[z])*ts[y];}if(x<p)v+=ts[p];if(Math.abs(v)!==p){ok=false;break;}}
    if(ok){total++;if(max!==p-4)outside++;}
  }
 }
 out[k]=[total,outside];
}
rows.push([p,out]);
}
return rows;};
console.log(JSON.stringify(run()));
```
