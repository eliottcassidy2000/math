# Two ternary coordinates settle the K4-free Cayley subclass through degree sixteen

December 12, 2026. Extends [Euler and Hadamard's degree-eight abelian program](https://github.com/eliottcassidy2000/math/blob/1e69ab97ed9a6287dd8806c125be208fa602b1eb/05-knowledge/results/hadamard_erdos151_all_abelian_degree_eight_cayley_20261212.md) and [Hardy's sharp one-coordinate result](https://github.com/eliottcassidy2000/math/blob/89ff8e17a02572f208cd8c39e3e5af89f0f16689/05-knowledge/results/hardy_erdos151_ternary_one_coordinate_sharp_degree_twelve_20261212.md). Every K4-free Cayley graph on an elementary abelian 3-group with at most eight opposite step pairs admits a red/blue edge coloring without a monochromatic triangle. Thus #151 holds in this family through degree **16**. The result is not a finite order bound or an unrestricted abelian degree-16 result.

The coloring can be made invariant under a translation subgroup of index at most **9**. If one coordinate fails, index 9 is necessary. At seven directions there is one exceptional linear-equivalence type, and at eight there are six types. Each has a verified two-coordinate template.

## Why the finite rank test is exhaustive

Work in the span of the active directions, translating the solution to all cosets in a larger ambient space. Pick a basis from the directions and carry it to the coordinate axes. If a linear character is nonzero on all directions, the three phases give a proper vertex 3-coloring, and keeping exactly one phase-pair gives the desired two-coloring. Through six directions this is [Hardy's theorem](https://github.com/eliottcassidy2000/math/blob/89ff8e17a02572f208cd8c39e3e5af89f0f16689/05-knowledge/results/hardy_erdos151_ternary_one_coordinate_sharp_degree_twelve_20261212.md).

At seven or eight directions, any rank with at most two extra directions after the basis still admits a character unless there is a K4. Normalize nonzero basis values to signs. A linear form supported on `s≥2` basis signs has zero proportion `(1+2(-1/2)^s)/3`; this follows by the three-character filter or the recurrence in which the next independent ±1 sends each nonzero residue to zero with probability 1/2. This is at most 1/2, with equality only at support size two. Two equations can cover the sign cube only if they are support-two and their zero sets disjoint. If the pairs of coordinates differ, the two prescribed sign relations are consistent (their two constraints form a forest). Thus they use the same coordinate pair with opposite signs. The two basis directions and those two additional directions fill a plane's four projective lines, producing a K9. Hence every remaining exceptional case is at rank at most five for eight directions, or four for seven; rank at most two has fewer directions than these test sizes.

The finite replay lists all basis-normalized possibilities at the remaining ranks, keeps those with no character and no K4, and exhausts them by orbits. At seven directions the rank-four exception count is 72; they are all one orbit. At eight directions the rank-four counts are 800, 1104, 2448, 816 and 72 in the five orbits, and rank five contributes one orbit with 360 basis-normalized sets. Rank three contributes none at either size. Orbit counts are for sets containing the fixed coordinate basis, not for all translates in an ambient group.

## The quotient labels that must survive

An edge in direction s is written uniquely as {v,v+s} for the chosen representative s of its opposite pair. The table reads its color at **both the direction s and the two-coordinate phase φ(v)**; it does not color all edges with the same endpoints in the quotient alike when they use different directions. Without this retained label the quotient can lose useful distinctions.

For example, use base-three digits in increasing coordinate order, and encode the seven directions as 1,3,9,27,4,36,52. Here the coordinate pair uses linear normals 1 and 39, i.e. x₁ and x₂+x₃+x₄. The seven rows are in that listed order. The phase order is `a+3b` for the two values a,b. The replay checks every origin triangle in every translatable phase, counting 57 distinct constraints in this example.

**Sharpness.** Any edge coloring invariant under a translation subgroup of index 3 sends some selected direction s to zero at a character obstruction. Its order-three line is then monochromatic, since the three edges are translates by s. Thus index 9 really is the next and necessary scale in each exceptional case. These degree-14 examples also have no *arbitrary* proper vertex 3-coloring, not just no linear one: after a basis is selected, every coordinate line is a triangle. Every two-coordinate restriction is a Latin square of order three. Its rows are affine permutations of F3, and two rows differing at every entry differ by a constant (a derangement of three symbols is a 3-cycle). So the slope along each coordinate is constant across every other coordinate, making any proper three-coloring affine on the span. This would supply the forbidden linear form.

After selecting red, add any edges in no ambient triangle; this preserves triangle-freeness and meets maximal edges, while every larger maximal clique contains a triangle and hence a red edge. The complement of an H(n)-vertex independent set then proves #151 in the stated class.

## Deterministic replay (Node.js)

Integers encode ternary digits little-endian; the first direction list is not sorted because row order is meaningful.

```js
const templates=[{"r":4,"S":[1,3,9,27,4,36,52],"n":72,"A":1,"B":39,"R":57,"x":["100100010","001111110","000011110","000111110","111000011","101000011","010001110"]},{"r":4,"S":[1,3,4,9,10,27,28,39],"n":800,"A":53,"B":68,"R":78,"x":["100111010","000111110","010010101","110010111","001100101","000111000","111000100","100110001"]},{"r":4,"S":[1,3,4,9,10,27,30,37],"n":1104,"A":67,"B":13,"R":96,"x":["110101011","000101001","100010110","110101001","001010110","001010001","111001110","010111110"]},{"r":4,"S":[1,3,4,9,10,27,30,52],"n":2448,"A":62,"B":23,"R":78,"x":["100101010","100110111","001001100","001001110","100010011","101110100","101001000","111001011"]},{"r":4,"S":[1,3,4,9,10,27,39,66],"n":816,"A":50,"B":55,"R":78,"x":["011011001","101001101","010100011","001011001","110000111","010001111","000001111","000111101"]},{"r":4,"S":[1,3,4,9,16,27,52,79],"n":72,"A":19,"B":34,"R":60,"x":["010110111","010101100","100011001","100110010","010101101","101011000","110110101","001010011"]},{"r":5,"S":[1,3,4,9,27,36,52,81],"n":360,"A":37,"B":213,"R":60,"x":["011010100","010101101","101100111","011111010","010010011","100001001","001100010","001111010"]}];

function codec(r){
 const P=Array.from({length:r},(_,i)=>3**i),N=3**r,V=Array.from({length:N},(_,i)=>P.map(p=>Math.floor(i/p)%3));
 const id=v=>v.reduce((a,x,j)=>a+x*P[j],0),neg=V.map(v=>id(v.map(x=>(3-x)%3)));
 const add=V.map(u=>V.map(v=>id(u.map((x,j)=>(x+v[j])%3)))),diff=(a,b)=>add[a][neg[b]];
 const dot=(a,b)=>V[a].reduce((s,x,j)=>s+x*V[b][j],0)%3;
 const norm=i=>V[i].find(x=>x)===2?neg[i]:i, key=X=>X.slice().sort((a,b)=>a-b).join(",");
 const C=V.flatMap((_,i)=>i&&norm(i)===i&&!P.includes(i)?[i]:[]), F=(1<<(1<<(r-1)))-1;
 const mask=C.map(s=>{let w=0;for(let i=0;i<1<<(r-1);i++){
  const a=1+P.slice(1).reduce((x,p,j)=>x+p*(1+(i>>j&1)),0);if(!dot(a,s))w|=1<<i;
 }return w;});
 function tri(S){
  const D=new Set([...S,...S.map(s=>neg[s])]),W=[...D],T=[];
  for(let i=0;i<W.length;i++)for(let j=i+1;j<W.length;j++)if(D.has(diff(W[i],W[j])))T.push([W[i],W[j]]);
  return {D,W,T};
 }
 function blocked(k){
  const L=new Set();
  function go(i,b,X){
   if(X.length===k){
    if(b!==F)return;const {D,W,T}=tri(X);
    if(!T.some(([a,b])=>W.some(c=>D.has(diff(a,c))&&D.has(diff(b,c)))))L.add(key(X));return;
   }
   for(;i<=C.length-(k-X.length);i++)go(i+1,b|mask[i],X.concat(C[i]));
  }if(k>=r)go(0,0,P);return L;
 }
 function orbit(S,L){
  let removed=0;const perm=[];function order(p){if(p.length===r){perm.push(p);return}for(let j=0;j<r;j++)if(!p.includes(j))order(p.concat(j));}order([]);
  function go(i,B){
   if(B.length===r){
    let group=[0];for(const s of B){const t=group;group=[];for(const u of t)group.push(u,add[u][s],add[u][neg[s]]);}
    if(new Set(group).size<N)return;
    const rev=[];for(let j=0;j<N;j++)rev[group[j]]=j;
    const VV=S.map(s=>V[rev[s]]);
    for(const p of perm)for(let mask=0;mask<1<<(r-1);mask++){
      const X=VV.map(v=>norm(id(p.map((x,j)=>j&&(mask>>(j-1)&1)?(3-v[x])%3:v[x]))));
      if(L.delete(key(X)))removed++;
    }return;
   }
   for(;i<S.length;i++)go(i+1,B.concat(S[i]));
  }go(0,[]);return removed;
 }
 function verify({S,A,B,R,x}){
  const q=u=>dot(A,u)+3*dot(B,u),addq=(u,v)=>((u%3+v%3)%3)+3*((Math.floor(u/3)+Math.floor(v/3))%3);
  if(new Set(V.map((_,i)=>q(i))).size!==9||S.some(s=>q(s)===0))throw Error("phase");
  const dir=new Map();S.forEach((s,i)=>{dir.set(s,[i,0]);dir.set(neg[s],[i,1]);});
  const constraints=new Set();
  for(const [u,v] of tri(S).T)for(let p=0;p<9;p++){
   const Z=[[0,u],[0,v],[u,v]].map(([a,b])=>{const [j,k]=dir.get(diff(b,a));return [j,addq(p,q(k?b:a))];});
   constraints.add(Z.map(([j,u])=>9*j+u).sort((a,b)=>a-b).join(","));
   const c=Z.map(([j,u])=>x[j][u]);if(c[0]===c[1]&&c[1]===c[2])throw Error("monochromatic");
  }
  if(constraints.size!==R)throw Error("clause count");
 }
 return {blocked,orbit,verify};
}
for(const [r,k,n] of [[3,7,0],[3,8,0],[4,7,72],[4,8,5240],[5,8,360]]){
 const C=codec(r),L=C.blocked(k);if(L.size!==n)throw Error("exception count");
 for(const t of templates.filter(t=>t.r===r&&t.S.length===k))
   {C.verify(t); if(C.orbit(t.S,L)!==t.n)throw Error("orbit size");}
 if(L.size)throw Error("unhandled template");
}
console.log("all seven exceptional types colored");

```

Three archive cues: [the ternary-coordinate voltage trees](https://github.com/eliottcassidy2000/math/blob/da7a49847ef8fa794b02e9c118d1fb39cbad7eda/05-knowledge/results/heraclitus_lovasz_voltage_star_determinant_and_ternary_cube_20261210.md) retain which direction a line used; [nonabelian phase quotient rounding](https://github.com/eliottcassidy2000/math/blob/1cf55e419b55a9709a61ca311c2895f2d6b2e220/05-knowledge/results/ramanujan_nonabelian_phase_quotient_rounding_sharp_stability_20261212.md) warns against identifying full gains by their quotient; [sparse hyperplane seam counts](https://github.com/eliottcassidy2000/math/blob/4da8680d41649cf48713c5a3ab94876665c6e9ac/05-knowledge/results/fermat_sparse_hyperplane_seam_turan_cover_20261211.md) suggests counting exactly which sign words the extra directions rule out. No number-field geometry follows from this finite gluing calculation.
