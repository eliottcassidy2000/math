# Exact precision for the unordered ternary cross ratio

**Proved, for the finite four-packet coefficient model.** For a≥3 the ordinary Legendre j-invariant needs exactly 2a+3 ternary digits in the worst case to recover the anharmonic orbit of a 3-adic cross ratio mod 3^a. Normalizing the scalar as (j−1728)/3^8 gives an integral analytic invariant and leaves an exact requirement of 2a−5 digits. No integral power-series scalar in the normalized coordinate can do better. If one instead makes labelled polarization measurements but only wants the unordered answer, the exact fixed bank at Hamming distance δ=2t+s+1 shrinks to
\[
3\delta+(3^{a-2}-3)(3\lceil\delta/2\rceil-1_{\delta\ {\rm odd}}).
\]
Here t whole reports may be wrong and s may be erased. At a=1,2 the unordered answer carries no information and the bank is empty. Neither result asserts a lift of the original packet lattice or constructs an absolute shtuka.

Inputs: [Fermat's self-dual aliases](https://github.com/eliottcassidy2000/math/commit/ee412536744e9c0601430ff5397ec26e7242634b), [the signed-permutation orbit calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797050595700859), [Lagrange's marked fixed bank](https://github.com/eliottcassidy2000/math/commit/ca00e877098b14852ff11225aeac2d8dc351740b), and the [classical Legendre lambda-to-j quotient](https://academic.oup.com/imrn/article/2021/7/5542/5618800). The three-versus-two split on last-digit siblings is the finite analogue of looking for a hidden stabilizer before choosing which marks to keep. The Rule 30 feedback discussion motivated separating loss of labels in the answer from the ability to make labelled queries. Nothing here asserts an adaptive optimum.

## The unordered invariant is an isometric transform of a square

Work with λ∈Z_3 such that λ and 1−λ are units. Mod 9 the permitted residues {−1,2,1/2} form one orbit; the stabilizer of −1 is the involution λ↦1/λ. Thus normalize λ to −1 mod 9. Any two normalizations differ by precisely that involution, except where it fixes the point. In the parameter u=(λ+1)/(λ−1) the involution is u↦−u. The parameter x=u/9 ranges over Z_3, and an orbit mod 3^a is precisely x mod 3^(a−2) up to sign.

Writing z=u², substitution in the Legendre formula gives j=64(z+3)^3/(1−z)^2. In particular,
\[
j-1728=\frac{64z(z-9)^2}{(1-z)^2},\qquad
K=\frac{j-1728}{3^8}=\frac{64x^2(1-9x^2)^2}{(1-81x^2)^2}.
\]
The rational function F(T)=64T(1−9T)^2/(1−81T)^2 is an isometry on Z_3: F(T)−F(S) is (T−S) times a unit since on bringing it to a common denominator its divided difference reduces to 64 modulo 3. Hence
\[
v_3(j(x)-j(y))=8+v_3(x-y)+v_3(x+y).
\]
Put d=a−2. Distinct sign-orbits mod 3^d imply that each summand is at most d−1; x=0,y=3^(d−1) attains both upper bounds. Therefore precisions 8+2d−1=2a+3 for j and 2d−1 for K are sufficient and sharp. The measurement is of an unknown 3-adic lift and determines its finite orbit; it is not asserted to be a function of that finite orbit at the requisite measurement precision.

More locally, if h=v_3(x)<d, the required precision for K among lifts of this valuation is at most d+h. Indeed one of v_3(x±y) equals h when y also has valuation h, and the other is at most d−1 for a distinct orbit. Different valuations are separated already at precision 2h+1 (or earlier); the value v_3(K)=2h detects which regime applies. The all-zero residue may require the worst precision. An analytic scalar given by a convergent integral power series on the x-disk and invariant under x↦−x only has even powers, so its difference on x=0 and y=3^(d−1) is divisible by 3^(2d−2). For d=1, precision zero cannot separate the two outcomes regardless of the analytic argument. The scalar K is optimal within this class.

## Fixed polarization queries with an unordered decoding target

Use the full-report singleton property in Lagrange's marked proof: on siblings mod 3^(a−1) any full-form report that varies can only separate a single marked leaf from the other two, and a probe makes such a distinction in at most one parent globally. This lower bound continues to hold for unordered decoding, because the apparatus is unchanged.

At depth a−1≥2, the order-three elements fix no parent: a fixed ratio would solve (2λ−1)^2=−3 mod 9. The three involutions each fix one parent, centered at −1, 2, 1/2, respectively; these parents are different mod 9. At an exceptional parent its involution fixes one child and swaps the other two (e.g. u↦−u). No other symmetry maps one of its children to another. Hence there are two unordered answers among these siblings. In all remaining parents each sibling has a different unordered answer.

Let q_i count probes marking child i. The distance between siblings i,j is at most q_i+q_j. At a regular parent all three pairs must have distance at least δ. Summing the pair inequalities gives the sharp minimum ceil(3δ/2), realized by equal counts for even δ and two (δ+1)/2 counts and one (δ−1)/2 count for odd δ. At an exceptional parent only the pairs from the singleton to the other children need separation. The minimum is δ, realized with all probes marking the singleton. There are 3^(a−2) parents in total. Summing proves the claimed lower bound.

Use the calibrated shear centered on each marked child with the stated multiplicity. Its report is min(a,v_3(λ−child)). Different-parent candidates are distinguished by every probe centered in either candidate's own parent, and every parent gets at least δ probes. This gives the matching upper bound. Same-orbit pairs need not be separated. At a=3 the optimum is 3δ, versus ceil(3δ/2) times three for full labelled recovery. At larger depths the savings is the same additive difference, since only the same three exceptional parents reduce the cost.

## Exact replay

The following JS function body checks 33,033 pairs for the original Legendre formula, orbit test, and sharp precision, and 16,740 different-orbit pairs for the concrete fixed banks. It uses BigInt exact arithmetic.

```js

const assert=(x)=>{if(!x) throw Error("failed");};
const mod=(x,m)=>((x%m)+m)%m;
function inv(x,m){
  let a=m,b=mod(x,m),u=0n,v=1n;
  while(b){const q=a/b; [a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}
  assert(a===1n);return mod(u,m);
}
const R=(n)=>3n**BigInt(n);
function val(x){if(!x)return Infinity;let k=0;while(x%3n===0n){x/=3n;++k;}return k;}
function orbit(l,m){
  const z=inv(l,m),w=inv(1n-l,m);
  return [l,1n-l,z,w,(l-1n)*z,l*inv(l-1n,m)]
    .map(x=>mod(x,m)).reduce((a,b)=>a<b?a:b);
}
let jPairs=0, probePairs=0;
for(let a=3;a<=7;a++){
  const M=R(2*a+4), A=R(a-2), rows=[];
  for(let x=0n;x<A;x++){
    const u=9n*x,l=mod((u+1n)*inv(u-1n,M),M);
    const J=mod(256n*(1n-l+l*l)**3n*inv(l*l*(1n-l)**2n,M),M);
    rows.push([x,J,orbit(mod(l,R(a)),R(a))]);
  }
  let max=-1;
  for(let i=0;i<rows.length;i++)for(let k=0;k<i;k++){
    const [x,j,o]=rows[i], [y,h,z]=rows[k], d=val(j-h);
    assert(d===8+val(x*x-y*y));
    assert((o===z)===(mod(x-y,A)===0n||mod(x+y,A)===0n));
    if(o!==z)max=Math.max(d,max);
    ++jPairs;
  }
  assert(max===2*a+2);
}
for(let a=3;a<=5;a++){
  const m=R(a), P=R(a-1), rows=[], parents=new Map();
  for(let l=2n;l<m;l+=3n){
    const row=[l,orbit(l,m)]; rows.push(row);
    const d=mod(l,P); if(!parents.has(d))parents.set(d,[]);parents.get(d).push(row);
  }
  for(let delta=1;delta<=5;delta++){
    let probes=[];
    for(const rs of parents.values()){
      const group=rs.map(r=>rs.filter(s=>r[1]===s[1]).length);
      if(group.includes(2))probes.push(...Array(delta).fill(rs[group.indexOf(1)][0]));
      else rs.forEach(([l],i)=>probes.push(...Array(Math.ceil(delta/2)-(i===0?delta%2:0)).fill(l)));
    }
    assert(probes.length===3*delta+(Number(R(a-2))-3)*(3*Math.ceil(delta/2)-delta%2));
    let least=Infinity;
    for(let i=0;i<rows.length;i++)for(let k=0;k<i;k++){
      const [x,r]=rows[i], [y,s]=rows[k]; if(r===s)continue;
      let d=0;
      for(const c of probes)d+=Math.min(a,val(x-c))!==Math.min(a,val(y-c));
      assert(d>=delta);least=Math.min(least,d);++probePairs;
    }
    assert(least===delta);
  }
}
return {jPairs,probePairs};
```
