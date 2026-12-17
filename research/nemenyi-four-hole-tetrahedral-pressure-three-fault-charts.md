# The four-hole Neményi tetrahedron has distances eight, six and four on three charts

Starting from [Shannon’s three-period additive reader](https://github.com/eliottcassidy2000/math/blob/092ad1cd1509176674a32afd2edfeaeef9305c71/research/nemenyi-three-simple-loop-optimal-noisy-pressure-bank.md), use the same ten physical loop types on four named holes: six pair loops and four triple loops. They are literally the edges and faces of the tetrahedron. The Hamming distance is **8 on an explicit known fixed Neményi net, 6 on unrestricted real or odd-field periods, and 4 on unrestricted binary periods**. The fourth hole improves redundancy on the fixed net, not the rank of the three-dimensional stress amplitudes. This is additive pressure, distinct from the [nontrivial-scale marked pentagon braid](https://github.com/eliottcassidy2000/math/blob/9023bd46a188bbd2fcff25311589170f79705d70/research/nemenyi-pressure-pentagon-realizes-marked-hurwitz-return.md).

## Physical probes and the three charts

A simple positively oriented loop around a nonempty proper subset or all four holes reads the sum of the included periods. Draw its boundary as a thin neighborhood of a tree connecting just those holes. Thus the 15 possible probe types are the nonzero binary four-rows, with no rereads, extra winding, or extra linear coefficients. Relabeling the four holes gives the actual 24-element S₄ action on this subset register. It does not mean every face is a directed cycle.

Use the [Neményi pressure-period normal form](https://github.com/eliottcassidy2000/math/blob/c7aa8faf7737ca94049e05a32b1d455d891b505f/research/nemenyi-three-hole-pressure-period-rank.md). The four real periods are unrestricted **across varying nets**: remove disks of radius δ about distinct real a_j and take Z(z)=z+iΣt_j/(z−a_j), with real t_j and Σ|t_j|<δ². The correction has Lipschitz constant <1 by the difference quotient of reciprocal functions, so Z is injective and regular. For stress parameters A=1,B=0 the quadratic term contributes only real Laurent coefficients, while the linear term of z(Z')² gives imaginary residue −2t_j. The resulting pressures are −8πt_j, realizing an open real four-vector family.

For the fixed chart remove disks of radius 1/5 about j=0,1,2,3 and take Z(z)=z+εΣc_j/(z−j), ε=10⁻⁴ and c=(1,i,1+i,2+3i). The same Lipschitz argument applies. With R_j=Res_j((Z')²) and S_j=Res_j(z(Z')²), the expansions are
```
R_j=−4ε² c_j Σ_(k≠j)c_k/(j−k)³,
S_j=jR_j−2εc_j+2ε² c_j Σ_(k≠j)c_k/(j−k)².
```
The real period rows (Im S_j, Im R_j, −Re R_j) acting on (A,Re B,Im B), scaled by 216/ε² and suppressing the common pressure factor 4π, are
```
M=[[684,1068,-172],[-4318704,216,1188],[-4310604,3348,108],[-12971376,-4632,-1124]].
```
The probe rows are rM. This is rank three. Its only dependent triples out of 455 are the obvious 25 disjoint unions {U,V,U∪V}. None is wholly in the tetrahedral pair/triple bank, giving distance eight for those ten rows.

## Unrestricted tetrahedral distance and sharp bank sizes

Let the pressure difference have coordinates x_1,…,x_4 and s=Σx_i. A zero triple is precisely a coordinate x_i=s. In characteristic different from two, if two such coordinates occur, at most two pair sums vanish; if three or four occur no pair sums vanish for a nonzero vector. With at most one zero triple, at most three zero pair sums occur, unless four pairs vanish. The latter forces two a and two −a with a nonzero, yielding no zero triples. Therefore there are at most four zero tetrahedral readings and that bound is attained. In characteristic two the all-ones difference vanishes on all six pairs, giving distance at most four (and a direct enumeration gives equality).

For unrestricted real or odd-field period banks, the ten hyperplanes x_i=0 and x_i=x_j contain each weight-1 or weight-4 probe six times, and each weight-2 or weight-3 probe four times. A size-m bank of distance six has at most m−6 zeros at each of their corresponding nonzero differences, so 4m≤10(m−6). Equality forces exactly the tetrahedral bank. The same argument makes nine probes necessary at distance five, attained by deleting one tetrahedral row. The Gram matrix 3I+3J has Smith factors (3,3,3,15): Gram inversion fails modulo three and five even though all ten original reports retain distance six there.

The table from the exact finite computation below gives minimum sizes in increasing target distance (distinct physical loops):
```
real/odd field, d=1..8:  4,5,7,8,9,10,14,15
binary, d=1..8:          4,5,7,8,11,12,14,15
fixed M chart, d=1..12:  3,4,5,6,7,8,9,10,12,13,14,15
```
On fixed M the only ten-row bank of distance eight is the tetrahedron. Thus one wrong real report needs **five** fixed probes on that net, and unrestricted real periods need **seven** even with feedback. For the latter, in any putative n+2-read protocol for n real periods and one lie, every n of the first n+1 rows on the all-zero path must be independent. Otherwise a nonzero vector annihilating n of those rows can explain the n+1 zeros with one lie, while the last response can be honest for that vector and the sole lie for zero. Now give zero for the first n responses, and δ≠0 on the next. In the first n row coordinates, write a for that query. The n+1 candidate truths are zero and the axis points δ/a_i, each having spent its only lie. The last row b must read distinct nonzero b_i/a_i. These are exactly the remaining n-row minor tests for a fixed n+2 distance-three bank. At n=4 the census rules out six rows.

## Exact replay

A hyperplane mask records zero readings. Over R^4 derive normals from triples, since every lower-rank row span extends to a hyperplane using the full pool. For F₂ and F₃ enumerate nonzero normals. For fields of characteristic ≥5 the binary row matroid is unchanged: border the 4×4 binary minor to a 5×5 signed matrix and apply Hadamard to obtain determinant magnitude at most 3, and pad smaller minors with identity. On fixed M the entries are integers and the needed normals are cross products of two rows; all intermediate products and dot products fit exactly in JavaScript’s integer precision.

```js
const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c;}, rows=Array.from({length:15},(_,i)=>Array.from({length:4},(_,j)=>(i+1>>j)&1));
const dot=(a,b)=>a.reduce((r,x,i)=>r+x*b[i],0),det=(A)=>A.length===1?A[0][0]:A[0].reduce((s,v,j)=>s+(j%2?-1:1)*v*det(A.slice(1).map(r=>r.filter((_,k)=>k!==j))),0);
function masks(A,p=0){let S=new Set(),d=A[0].length;const add=v=>{if(v.some(Boolean))S.add(A.reduce((m,a,i)=>(p?dot(a,v)%p:dot(a,v))===0?m|(1<<i):m,0));};
if(p){for(let n=1;n<p**d;n++){let a=n;add(Array.from({length:d},()=>{let v=a%p;a=Math.floor(a/p);return v;}))}}else{function go(start,B){if(B.length===d-1){add(Array.from({length:d},(_,j)=>(j%2?-1:1)*det(B.map(r=>r.filter((_,k)=>j!==k)))));return;}for(let i=start;i<A.length;i++)go(i+1,[...B,A[i]]);}go(0,[]);}return [...S];}
const M=[[684,1068,-172],[-4318704,216,1188],[-4310604,3348,108],[-12971376,-4632,-1124]],f=rows.map(r=>[0,1,2].map(j=>dot(r,M.map(x=>x[j]))));
function scan(H){let best=Array(16).fill(Infinity),mult=Array(16).fill(0);for(let mask=0;mask<32768;mask++){let s=pop(mask),d=s-Math.max(...H.map(h=>pop(h&mask)));if(s<best[d]){best[d]=s;mult[d]=0;}if(s===best[d])mult[d]++;}return {best:best.filter(Number.isFinite),mult:mult.filter((x,i)=>Number.isFinite(best[i]))};}

const checks=[
 [masks(rows),45,'0,4,5,7,8,9,10,14,15'],
 [masks(rows,2),15,'0,4,5,7,8,11,12,14,15'],
 [masks(rows,3),40,'0,4,5,7,8,9,10,14,15'],
 [masks(f),55,'0,3,4,5,6,7,8,9,10,12,13,14,15']
];
for(const [H,k,s] of checks)if(H.length!==k||String(scan(H).best)!==s)throw Error('census');
const T=rows.reduce((z,r,i)=>z+([2,3].includes(r.reduce((a,b)=>a+b,0))?(1<<i):0),0);
for(const [H,d] of [[checks[0][0],6],[checks[1][0],4],[checks[2][0],6],[checks[3][0],8]])
 if(10-Math.max(...H.map(h=>pop(h&T)))!==d)throw Error('tetrahedron');
if(scan(checks[0][0]).mult[6]!==1||scan(checks[3][0]).mult[8]!==1)throw Error('uniqueness');
```

[Mac Lane coherence versus gluing cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) is the relevant distinction: the choice of brackets does not provide more physical reports. The [K44 quarter-phase seam](https://github.com/eliottcassidy2000/math/blob/c0fb9b6ab1a9b2ee5537f3df58a34900c179d8f8/research/k44-rectangle-perimeter-lattice-seam-and-fault-distance.md) is another example where the reduction ring changes distance, and the [Petersen seam repair](https://github.com/eliottcassidy2000/math/blob/main/research) supplies a related, not identical, distinction between adding redundancy and adding rank. None of the pressure calculations substitutes for the nontrivial-scale chart braid.
