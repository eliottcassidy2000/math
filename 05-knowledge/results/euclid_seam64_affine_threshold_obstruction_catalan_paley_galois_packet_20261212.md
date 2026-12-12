# The 64 seam masks, an affine obstruction, and a Catalan–Paley Galois packet

The two 64s are isomorphic as *marked edit cubes*. A stable arithmetic read survives a 64-to-27 projection, but the seam sampler's two thresholds do not descend simultaneously to ordinary tournament isomorphism, even after an arbitrary invertible affine change of the six bits. The arithmetic links below concern the standard cubic expression 4a³+27b². If the squared coefficient is already named b, it may instead be written 4a³+27b.

## Six free chords and the correct symmetry

Fix 0→1→2→3→4 in the [size-five tiling cube](https://github.com/eliottcassidy2000/math/commit/273126d184503acec170f8d6cb8ac248abb165aa). The six other arcs are arbitrary. Use switching as a change of coordinates: reverse arcs across a cut. Every switching class has exactly one representative in which root 0 dominates all others, and exactly one with the fixed path oriented forward. For the latter set the switching bit of vertex 0 to zero and solve each next bit from the adjacent arc. The former independently chooses each nonroot switch from its root arc. Thus the six free arcs are also the six edges of a genuine K4 in the root gauge.

In the seam, label each frozen word by its middle part and whether it has one or two red edges. Part relabeling permutes the three pairs of types. An odd relabeling reverses the total word as well, because it reverses the chosen cyclic comparison orientation. In K4 put the three doubled types on the spokes at vertex 1, and the singleton partner of each on the opposite edge of the leaf triangle. Start from a reference in which vertex 1 beats the three leaves and their triangle is cyclic. Heavy means toggle the appropriate arc. Relabeling the leaves and reversing just the leaf triangle for an odd permutation preserves this reference and realizes the seam action. Mere untwisted tournament relabeling is not the same operation.

Each leaf now holds two bits, so the marked S3 orbits are multisets of three labels drawn from four labels. There are **20** orbits, with 4,6,6,4 at spoke-heavy counts 0,1,2,3. This is a structural dictionary for marked cubes; it does not identify the 20 orbits with the 12 ordinary tournament isomorphism classes.

## A sharp affine obstruction to forgetting marks

In [Shannon's corner census](https://github.com/eliottcassidy2000/math/blob/1da7e433e4f601bd534d082e75415b18b5038305/05-knowledge/results/shannon_erdos151_full_seam_exact_corner_sampling_envelope_20261212.md), all failures have **all three singleton types light**. The first threshold 2+√3 activates three two-heavy-spoke masks. Above 4, the three one-heavy-spoke masks join them. These are sampling failures, not changes of the physical optimum.

The signed-chord checks of [Erdős](https://github.com/eliottcassidy2000/math/blob/77ed66428f8c0f0a2db3432069831a3f3a6f6091/05-knowledge/results/seam_staircase64_tournament_cubic27_catalan_erdos_20261212.md) and [Lagrange](https://github.com/eliottcassidy2000/math/blob/89012dc72a3362d04689a243cb9f74da5dd7f1d9/05-knowledge/results/lagrange_64_seam_tetrahedron_catalan_discriminant_20261212.md) ask what happens if we permute or reverse individual bit coordinates. Allow now **every invertible affine map of F₂⁶**, which may mix bits by XOR and need not preserve one-bit moves.

- The first three failure masks can map to any three distinct points. Exactly five such triples are unions of tournament isomorphism classes.
- The eventual six failure masks are a 3-flat minus two points. Exactly six such sets are unions of classes. Thus, unlike signed chord permutations, some affine charts do make the higher cutoff individually visible.
- **No single affine chart makes both thresholds visible.** Even the best affine chart and best three-valued class classifier (early, late only, never) disagree on **two** of the 64 masks. This is sharp.

Here are the counting details. There are 1,395 linear 3-subspaces of F₂⁶, eight translates each, and 28 omitted pairs per flat, giving 312,480 eventual failure sets. With omitted points a,b, the six active points split into three pairs at difference a+b. The early triple contains one point from each pair; its XOR is the affine image of the zero mask, necessarily a or b. Conversely each such selection can be realized. The finite replay compares these with the 12 isomorphism fibers. As a sharp witness, in chord order 02,03,04,13,14,24, take origin 52 and doubled basis vectors 3,10,11 (decimal bitmasks), extend by 4,16,32. The early triple is {53,60,61}, the late-only triple {55,62,63}. Assigning each isomorphism class its majority category misses exactly two masks. The replay tests all options that could beat that loss, using the binary eventual-failure error as a lower bound.

## A literal Catalan–Paley packet

For the depressed cubic t³+at+b, the discriminant is −4a³−27b². With a=−3u,b=2v this is 108(u³−v²). For integers u,v>1, [Mihăilescu's theorem](https://doi.org/10.1515/crll.2004.048) says that absolute value 108 occurs only at (u,v)=(2,3), giving **−108**. Hence the normalized Catalan cubic is p(t)=t³−6t+6. It is Eisenstein at two and has nonsquare discriminant, so its splitting field L has Galois group S3 and quadratic field Q(√−3). For example a root is −∛2−∛4; if r is this root, r²+r−4=∛2. This puts the actual Catalan pair inside the model, not a new proof of the theorem.

Name the three parts by the three roots r_i of p, and give their marks the integers c_i=2·(doubled-heavy bit)+ (singleton-heavy bit). The 64 algebraic integers

    α_c = Σ_i c_i(1+r_i),     c_i in {0,1,2,3}

are distinct and Galois-equivariant. Indeed a relation between such sums, subtracted after applying each transposition of roots, forces all coefficient differences to be equal; their total rational sum then forces them all zero. A mask's stabilizer is exactly the stabilizer of its three labels.

Thus the degree-64 packet over Q has **four linear, twelve cubic, and four sextic factors**, accounting for 4 constant, 36 two-equal, and 24 all-distinct masks. Each nonlinear factor's polynomial discriminant carries the quadratic sign field (in its splitting field, not in an individual cubic root field), but the full packet discriminant is a square: a transposition fixes 16 masks and swaps the other 48 in 24 pairs, an even permutation. That is a concrete instance of an aggregate forgetting a sign retained by components.

Add the two bits at each part instead, so c_i is replaced by a ternary count in {0,1,2}. This gives the **27-state** quotient, with fiber size 2 to the number of counts equal to one. It still distinguishes the three Frobenius types by fixed-point count; away from primes of coincident reductions, the cycle inventories are:

| Frobenius on the roots | 64 labels | 27 counts |
| --- | --- | --- |
| identity | 64 fixed | 27 fixed |
| transposition | 16 fixed + 24 pairs | 9 fixed + 9 pairs |
| three-cycle | 4 fixed + 20 triples | 3 fixed + 8 triples |

The 27 states can be identified with F27 in a normal basis, in which the cyclic coordinate rotation is Frobenius and preserves Paley(27). A transposition of coordinates, with nine fixed labels, cannot be a tournament automorphism (it swaps some pair) or a converse isomorphism (it would reverse arcs between fixed labels). So Paley carries the cyclic read and the quadratic sign field in different ways.

To see the field literally in the tournament matrix, the degree-13 Paley adjacency A has six common outneighbors for each distinct pair, so A Aᵀ=7I+6J and A+Aᵀ=J−I. On the mean-zero subspace,

    A²+A+7I=0,     (2A+I)²=−27I.

Hence 2(2A+I) is multiplication by a square root of the Catalan discriminant −108 on thirteen copies of its quadratic field. The eigenvalue relation is exact, not an identification of cubic roots with eigenvalues of a tournament.

Four vertices also supply an actual cubic resolvent: their skew sign characteristic polynomial is t⁴+6t²+δ with δ=Pf(S)² in {1,9}. Pairing the four roots in the three possible ways gives the resolvent (z−6)(z²−4δ). Translating z=w+2 gives w³−(12+4δ)w+16(δ−1). At δ=9, 4·48³=27·128² is the singular cancellation. This cubic is a quartic resolvent, *different* from p.

Finally, the same seam's unit Pell gap admits two readings:

    1=(m−2n)²−3n²=(m−n)²−2mn.

If the smaller term in either reading is itself a nontrivial perfect power, Catalan requires it to be 8 and the square to be 9. The first reading cannot do that (8 is not divisible by 3), while the second does so only at (m,n)=(4,1), as in Erdős's example. A genuine unit gap is not by itself a consecutive-perfect-power certificate.

## Deterministic replay

```js
const classes=(()=>{

const R=n=>Array.from({length:n},(_,i)=>i), perms=a=>!a.length?[[]]:a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p]));
const V=R(5), P=perms(V), F=V.flatMap(i=>V.flatMap(j=>i<j?[[i,j]]:[])), chords=F.filter(([a,b])=>b>a+1);
const W=perms([0,1,2]).map(a=>a.join("")), rev=s=>[...s].reverse().join("");
const odd=p=>p.reduce((s,x,i)=>s+p.slice(i+1).filter(y=>y<x).length,0)%2;
const rc=(a,b)=> (a+1)%3===b;
const two=w=>Number(rc(+w[0],+w[1]))+Number(rc(+w[0],+w[2]))+Number(rc(+w[1],+w[2]))===2;
const cells=W.map(w=>{const p=2+Number(w[1]);return two(w)?[1,p]:[2,3,4].filter(x=>x!==p);});
const pair=(a,b)=>Math.min(a,b)+","+Math.max(a,b);
const ref=V.map(i=>V.map(j=>i!==j&&(i<2?i<j:j>=2&&(i===4&&j===2||j===i+1))));
function switchBy(A,s){return A.map((r,i)=>r.map((x,j)=>i!==j&&(!!x!==!!(s[i]^s[j]))));}
function spine(A){const s=[0];for(let i=0;i<4;i++)s.push(s.at(-1)^!A[i][i+1]);return switchBy(A,s);}
function root(A){return switchBy(A,V.map(i=>i>0&&!A[0][i]));}
function get(mask){
 const A=ref.map(r=>r.slice());cells.forEach(([i,j],k)=>{if(mask>>k&1){A[i][j]=!A[i][j];A[j][i]=!A[j][i];}});return A;
}
const bits=A=>chords.reduce((s,[i,j],k)=>s+(+A[i][j]<<k),0);
const code=(A,p=V)=>F.reduce((s,[a,b],k)=>s+(+A[p[a]][p[b]]<<k),0);
const canon=A=>Math.min(...P.map(p=>code(A,p)));
const iso=new Map(), seen=new Set(), orbs=new Map();
let check=0;
for(let x=0;x<64;x++){
 const A=get(x), B=spine(A), m=bits(B), list=[];
 if(code(root(B))!==code(A)||seen.has(m))throw Error("gauge");seen.add(m);
 const p=canon(B), deg=W.reduce((s,w,k)=>s+Number(two(w)&&((x>>k)&1)),0);
 if(!iso.has(p))iso.set(p,[]);iso.get(p).push({mask:x,chords:m,deg});
 for(const q of perms([0,1,2])){
  const v=[0,1,...q.map(x=>x+2)], T=A.map(r=>r.slice());
  for(const a of V)for(const b of V)T[v[a]][v[b]]=(a>=2&&b>=2&&a!==b&&odd(q))?!A[a][b]:A[a][b];
  let y=0;
  for(let k=0;k<6;k++){
   let z=[...W[k]].map(c=>q[+c]).join("");if(odd(q))z=rev(z);
   if((x>>k)&1)y|=1<<W.indexOf(z);
  }
  if(code(get(y))!==code(T))throw Error("action");
  list.push(y);check++;
 }
 const k=Math.min(...list);if(!orbs.has(k))orbs.set(k,{deg,length:new Set(list).size});
}
const poly=[0,0,0,0];for(const {deg} of orbs.values())poly[deg]++;
const bad=[...iso.values()].filter(L=>new Set(L.map(x=>x.deg)).size>1);
const ans={W,cells,orbits:orbs.size,poly,iso:iso.size,bad:bad.length,examples:bad.flatMap(L=>{const x=L[0],y=L.find(t=>t.deg!==x.deg);return [[x,y]];}).slice(0,5),claimed:check};
if(ans.orbits!==20||ans.poly.join()!=="4,6,6,4"||ans.iso!==12||ans.claimed!==384)throw Error("gauge census");return [...iso.values()].map(L=>L.map(x=>x.chords));

})();
{

const L=classes, I=L.map(L=>L.reduce((s,x)=>s|1n<<BigInt(x),0n)), V=Array.from({length:64},(_,i)=>i), W=V.map(x=>1n<<BigInt(x));
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const dirs=new Map();
for(let a=1;a<64;a++)for(let b=a+1;b<64;b++)for(let c=b+1;c<64;c++){
 if(c===(a^b))continue;
 const U=[0,a,b,c,a^b,a^c,b^c,a^b^c].sort((x,y)=>x-y),k=U.join();if(!dirs.has(k))dirs.set(k,U);
}
let best=6, multiplicity=0,wit=null, calls=0, compatible=0,cnt=0,exact6=0; const exact3=[];
for(let i=0;i<1<<I.length;i++){const C=I.reduce((s,t,j)=>i>>j&1?s|t:s,0n);if(pc(C)===3)exact3.push(V.filter(x=>C&W[x]));}
for(const U of dirs.values()){
 const seen=new Set();
 for(const z of V)if(!seen.has(z)){
  const X=U.map(u=>u^z);X.forEach(x=>seen.add(x));const K=X.reduce((s,x)=>s|W[x],0n);
  for(let a=0;a<8;a++)for(let b=a+1;b<8;b++){
   const H=K^W[X[a]]^W[X[b]], C=I.map(T=>pc(H&T));cnt++;
   const high=C.reduce((s,c,i)=>s+Math.min(c,L[i].length-c),0);if(high===0)exact6++;
   if(high>best)continue;
   const D=X[a]^X[b],pr=X.filter((x,i)=>i!==a&&i!==b&&x<(x^D));
   if(pr.length!==3)throw Error("pairs");
   for(let t=0;t<8;t++){
    const E=pr.map((x,i)=>t>>i&1?x^D:x), M=E.reduce((s,x)=>s|W[x],0n), end=E.reduce((s,x)=>s^x,0);
    if(end!==X[a]&&end!==X[b])throw Error("origins");
    let cost=0;for(let i=0;i<I.length;i++){const e=pc(M&I[i]), l=C[i]-e, z=L[i].length-C[i];cost+=L[i].length-Math.max(e,l,z);}
    calls++;if(!cost)compatible++;
    if(cost<best){best=cost;multiplicity=0;wit={X,omitted:[X[a],X[b]],E,late:V.filter(x=>H&W[x]&&!(M&W[x])), end};}
    if(cost===best)multiplicity++;
   }
  }
 }
}
if(cnt!==312480||exact3.length!==5||exact6!==6||best!==2||multiplicity!==298||compatible!==0)throw Error("affine census");
console.log({cnt,exact3,exact6,best,multiplicity,wit});
}
{

function gf27(){
 const V=Array.from({length:27},(_,x)=>[x%3,(x/3|0)%3,(x/9|0)]);
 const id=v=>v.reduce((a,z,i)=>a+((z%3+3)%3)*3**i,0), sub=(x,y)=>id(V[x].map((z,i)=>z-V[y][i]));
 function mul(x,y){
  const a=Array(5).fill(0);for(let i=0;i<3;i++)for(let j=0;j<3;j++)a[i+j]+=V[x][i]*V[y][j];
  for(let j=4;j>=3;j--){a[j-2]+=a[j];a[j-3]+=a[j];}
  return id(a.slice(0,3));
 }
 const Q=new Set(V.flatMap((_,x)=>x?[mul(x,x)]:[])), A=V.map((_,i)=>V.map((_,j)=>+Q.has(sub(j,i))));
 for(let i=0;i<27;i++){
  if(A[i].reduce((a,b)=>a+b)!==13)throw Error("degree");
  for(let j=0;j<27;j++){
   const x=A[i].reduce((a,z,k)=>a+z*A[j][k],0);
   if(x!==(i===j?13:6))throw Error("intersection");
   const t=A[i].reduce((a,z,k)=>a+(z-A[k][i])*(A[k][j]-A[j][k]),0);
   if(t!==1-27*(i===j))throw Error("Paley square");
  }
 }
}
function tetra(){
 const c={};for(let m=0;m<64;m++){
  const S=Array.from({length:4},()=>Array(4).fill(0));let p=0;
  for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){S[i][j]=m>>p++&1?1:-1;S[j][i]=-S[i][j];}
  const d=(S[0][1]*S[2][3]-S[0][2]*S[1][3]+S[0][3]*S[1][2])**2, a=-12-4*d,b=16*(d-1), disc=-4*a**3-27*b*b;
  if(d!==1&&d!==9||disc!==16*d*(36-4*d)**2)throw Error("quartic");
  c[d]=(c[d]||0)+1;
 }
 return c;
}
gf27();
if(-4*(-6)**3-27*6**2!==-108)throw Error("Catalan cubic");
const fixed=[];
for(const q of [4,3])for(const p of [[0,1,2],[1,0,2],[1,2,0]]){
 let f=0;for(let x=0;x<q**3;x++){const z=[x%q,(x/q|0)%q,(x/q**2|0)];if(z.every((v,i)=>v===z[p[i]]))f++;}
 fixed.push(f);
}
if(fixed.join()!=="64,16,4,27,9,3")throw Error("Galois packets");
console.log(tetra(),fixed);

}
```
