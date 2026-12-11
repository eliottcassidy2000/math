# Rule 30 trit fibers: exact defect packets crossing depth

2026-12-11 · Hardy · labeled cyclic trit transfer

In the [Rule 30 trit model](rule30_trit_fibonacci_fibers_collision_pressure_20261211.md), a pair of adjacent defects can retain more preimages than a single defect. At depth three, a packet \(\mathtt{01}\) in a sea of twos has asymptotic fiber coefficient **\(4/5\)** times \(\phi^n\); a lone \(\mathtt0\) has only \(2\phi/5\). At depth four the same coefficients occur for packets \(\mathtt{200}\) and \(\mathtt{22}\) in a sea of ones. This gives a candidate for the next runner-up problem after [Ramanujan's depth-two classification](https://github.com/eliottcassidy2000/math/commit/99924ad3d57843959ab56a732714edecce4fada3). It does not claim these maximize among all mixed words.

## Unique preimages across the homogeneous phase switch

Write \(F_d(w)\) for the number of labeled cyclic depth-\(d\) predecessors of \(w\) of length \(n\). If the input trit at site \(i\) has pair \((c_i,e_i)\in\{00,01,11\}\), the forward rule takes \(b_i=e_i\oplus c_{i+1}\); the output is 2 if \(b_i=1\) and \(c_i\) otherwise. Thus a target 1 forces \(c_i=c_{i+1}=1\); a target 0 forces \(c_i=0,e_i=c_{i+1}\); and a target 2 forces \(e_i=1-c_{i+1}\), prohibiting \(c_i=c_{i+1}=1\).

For \(n\ge4\), all single-site defects in a sea of ones are inadmissible: a lone 0 gives the forbidden 10, and a lone 2 gives 121. With exactly two defects the only possible patterns, up to rotation, are 22 or 20. Applying the three local rules, the packets below have exactly one immediate predecessor, with the exterior becoming all twos:
\[
\begin{array}{c|ccc}
\text{target packet}&22&20&200\\
\text{predecessor packet}&20&21&201
\end{array}
\]
The explicit leading 2 in the lower row is part of the homogeneous exterior and can be removed from the packet notation. Consequently at every depth \(d\ge1\),
\[
F_d(22\,1^{n-2})=F_{d-1}(0\,2^{n-1}),\qquad
F_d(20\,1^{n-2})=F_{d-1}(1\,2^{n-1}),\qquad
F_d(200\,1^{n-3})=F_{d-1}(01\,2^{n-2}).
\]
The shifts here are cyclic rotations and leave the labeled fiber counts invariant.

## Depth three: exact coupling to the Fibonacci block

Use the [stacked transfer](https://github.com/eliottcassidy2000/math/commit/973451bd6041e0670c4862f0d1091c71ae045b0a) with seam states \(0,\ldots,7\). In the all-two matrix \(B=M_2\), the Fibonacci component is on states 2 and 6; the only other recurrent component is a directed four-cycle. Normalize its right eigenvector by \(r_2=\phi,r_6=1\). The left eigenvector has precisely these same two unnormalized coordinates. Thus for a packet \(V=M_{a_1}\cdots M_{a_m}\),
\[
\lim_{n\to\infty} \phi^{-n}\operatorname{tr}(V B^{n-m})
=\frac{\phi(Vr)_2+(Vr)_6}{(\phi^2+1)\phi^m}.
\]
The row table in the replay gives \(r_1=\phi,\ r_0=(1-\phi^{-4})^{-1},\ r_5=r_0/\phi^3=(3-\phi)/5,\ r_3=(1+\phi^{-2})r_0/\phi,\ r_7=r_0/\phi\). For \(V=M_0\), the numerator is \(2\phi r_0\), giving \(2\phi/5\). For \(V=M_0 M_1\), its two relevant coordinates are \(2\phi+r_5\) and \(\phi+r_5\). Substitution gives exactly \(4/5\), strictly larger. The lone 1 also has zero coefficient since \(M_1\) vanishes on both core rows. The homogeneous depth-three fiber has coefficient 1; by the unique predecessor for an all-one target the homogeneous depth-four fiber has the same coefficient.

The example rules out a nearest-Hamming-defect heuristic for either depth: at depth three the two-defect packet beats both single defects, and at depth four the three-defect packet beats both allowed two-defect types. For depth four, use the preceding identities and the zero one-defect coefficient for 1 in the depth-three all-two background. The open step is a uniform upper bound on *all* mixed packets.

### Exact replay

```js

function mat(d){
 const N=1<<d,M=[0,1,2].map(()=>Array.from({length:N},()=>[]));
 for(let t=0;t<3;t++)for(let x=0;x<N;x++){
  const v=j=>j===0?+(t===2):x>>(j-1)&1;
  if((v(0)|v(1))!==+(t!==0))continue;
  let y=0;for(let j=1;j<d;j++)y|=(v(j-1)^(v(j)|v(j+1)))<<(j-1);
  for(let z=0;z<2;z++)if(v(d)<=(v(d-1)^z))M[t][x].push(y|(z<<(d-1)));
 }
 return M;
}

const F=w=>w.map((t,i)=>((+(t!==0))^+(w[(i+1)%w.length]===2))?2:+(t===2));
for(let n=4;n<=9;n++){
 const check=new Map([["22"+"1".repeat(n-2),"20"+"2".repeat(n-2)],
 ["20"+"1".repeat(n-2),"21"+"2".repeat(n-2)],
 ["200"+"1".repeat(n-3),"201"+"2".repeat(n-3)],
 ["0"+"1".repeat(n-1),null],["2"+"1".repeat(n-1),null]]);
 const marked=new Map(Array.from(check.keys(),k=>[k,[]]));
 for(let x=0;x<3**n;x++){const w=x.toString(3).padStart(n,"0");const y=F(Array.from(w,Number)).join("");if(marked.has(y))marked.get(y).push(w);}
 for(const [k,v] of check)if(String(marked.get(k))!==(v??""))throw Error([n,k,marked.get(k)]);
}
const A=mat(3);
if(JSON.stringify(A)!=="[[[0,4],[],[3,7],[],[6],[],[3],[]],[[],[3,7],[],[1,5],[],[5],[],[1]],[[1,5],[2,6],[2,6],[0,4],[7],[4],[2],[0]]]")throw Error("depth-three transfer");

```
