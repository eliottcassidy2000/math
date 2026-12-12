# Ternary #151: degree eighteen, and an unbounded class with just three relations

December 12, 2026. Here are two extensions of the [degree-sixteen theorem](https://github.com/eliottcassidy2000/math/blob/d8cde7d66c1f4cede6976adc920f38d5fb77913e/05-knowledge/results/kaczynski_erdos151_ternary_degree_sixteen_two_coordinate_palette_20261212.md).
1. Every K4-free Cayley graph on an elementary abelian 3-group with at most nine opposite direction pairs has the #151 edge selector. Two linear phase coordinates, hence translation index at most nine, still suffice.
2. The same holds for **any** number m of directions when the linear relation dimension c=m−rank(S) is at most three. There is no degree cap in this rank-structured class. For c=4 it still holds, without a claimed uniform phase bound, whenever the nonzero dual relation columns contain two proportional columns.

The unrestricted conjecture is not settled.

## Dual signed sums at fixed relation dimension

Write G for the rank-r matrix with selected direction vectors as columns. Let M be a c×m matrix whose rows form a basis of ker G. A character nonzero on all steps is exactly a vector ε with all m entries ±1 such that Mε=0, because the character words form the row space of G=(ker G)^⊥ (here the equality refers to the row space). Zero columns of M represent completely independent primal directions, irrelevant to all nontrivial relations. They can be dropped: the primal is the direct-sum extension by these coordinates. Each such direction can later use any one of the two phases; it appears only in pure order-three line triangles.

Two or more proportional nonzero columns can generate any signed sum on their projective line: for two equal normalized columns the sums are 0 and ±1 times that column, and adding further signed choices still gives all three. Normalize signs and factor out the span W of repeated projective directions. The signed sum equation is solvable precisely when the *remaining singleton* columns, projected into the quotient by W, can sum to zero with signs. In that quotient a new repeat can be removed in exactly the same manner. Continue until the retained directions are distinct and nonzero, or the quotient has dimension zero. For each quotient, its covectors give full dual rows that vanish on all the removed columns; the support and rank of those rows on the surviving columns are unchanged on lifting.

### A quotient of dimension at most two cannot leave an obstruction for a K4-free simple direction set

In dimension one, after removing repeats, a nontrivial no-flow would have one column, giving a nonzero dual row of support one; the corresponding primal direction would be zero. In dimension two with distinct spanning projective directions there are two, three, or four columns. Two gives a support-one row; three has a full-support relation and hence zero signed sum. With all four, their two independent dual rows have support contained in those four slots, even after lifting. Therefore the four corresponding distinct nonzero primal directions span dimension at most two. They fill the four lines of a ternary plane, making a K9. Thus for c≤2, no obstruction is possible. For c=3 a repeated nonzero column would force this lower-dimensional case and is likewise excluded in any genuine K4-free no-flow example.

### Three relations: a 13-column universe, independent of r

With c=3 and no repeats, there are exactly thirteen available projective columns in the dual PG(2,3). Enumerate their subsets, keep the spanning ones, compute reachable signed sums by a 27-state recursion, reconstruct the primal columns from a kernel basis, and discard nonsimple direction sets and any K4. The exact replay finds 78 feasible no-flow supports, all on seven nonzero columns, and no other size. Hence every extremal core has rank four and seven directions, so it is the unique previously verified seven-direction template. Any additional directions had zero relation columns and can be colored in the Cartesian factors mentioned above. This proves the unbounded nullity-three result.

## A fourth relation with repeated dual columns

Assume there is no character and c=4, with repeats. The span removed in the dual repeat operation must have dimension exactly one (otherwise the previous result in dimension at most two applies). The surviving quotient is a distinct-column, rank-three no-flow core. It is simple and K4-free because the quotient's dual rows are precisely the original relations supported on the surviving slots: vanishing on deleted nonzero columns is equivalent to annihilating their span. Hence the core is the same seven-direction graph. Apart from independent axes, all other direction slots, at least two of them, are columns on the one removed dual line. Let their number be k.

Every linear relation involving any of those k directions involves *all* of them: its covector is nonzero on the removed line. If k≥4, no triangle can mix those directions with the core or with a different outside direction, because a triangle uses at most three distinct directions. Their pure triangles can be colored separately along lines. If k=3, the only additional possibility is a relation among those three alone; in that case they are a direct-sum ternary plane with three selected lines, so color it by the three parts. Otherwise only pure outside triangles occur.

If k=2, normalize the two outside directions to y and y+t, with t in the core span. If t is not a selected core direction, there are no mixed triangles: a relation of length at most three involving both steps and a core direction would require that direction to be t up to sign; a relation among the two outside types alone cannot occur except their pure order-three lines. Here t≠0 because the directions are distinct. If t is selected, every non-pure new triangle lies in a coset of the plane spanned by y and t. Each plane coset is K3,3,3, and it meets the old t-lines in three disjoint transversal triangles. Any given valid colors on those three triangles extend. Indeed list the three parts cyclically. Color an edge red when its start in the cyclic part order has smaller real label than its end; comparisons around a triangle cannot all increase or all decrease. Any desired nonmonochromatic word on one transversal corresponds to an acyclic ordering on its three labels. The three transversals are disjoint, so choose labels realizing all three prescribed orders at once. This extends the core coloring in each plane without altering a marked core edge. Independent axes again color separately.

## Degree eighteen: the remaining fixed-size templates

For nine direction pairs, ranks at least six are covered by the dual theorem (nullity at most three). The independent finite replay also verifies the nine-phase extension of the seven-direction core at rank six. Ranks at most two cannot supply nine distinct lines. At rank three the scan finds no K4-free obstruction to one coordinate. At ranks four and five there are respectively 64,736 and 105,640 basis-normalized exceptions to one coordinate, in 12 and 16 linear-equivalence classes. The attached tables give every one a two-coordinate coloring. Together with the degree-sixteen result this handles all smaller sizes too.

As always, the red spanning graph is triangle-free and meets every nontrivial maximal clique in an edge after adding the edges in no ambient triangle. Its independent set establishes #151 in the claimed scope.

## Deterministic replay

The 13-direction signed-sum enumeration can be checked standalone. The five columns of the count records are spanning, no signed zero, simple primal, K4-free primal, and an unused zero placeholder.

```js

function dualCensus(){
 const cv=Array.from({length:27},(_,i)=>[i%3,Math.floor(i/3)%3,Math.floor(i/9)]),Iv=v=>v[0]+3*v[1]+9*v[2],add=(i,j)=>Iv(cv[i].map((x,k)=>(x+cv[j][k])%3)),neg=i=>Iv(cv[i].map(x=>(3-x)%3));
 const Q=cv.flatMap((v,i)=>i&&v.find(x=>x)===1?[i]:[]);
 const rows=Array.from({length:14},()=>[0,0,0,0,0]),L=[];
 const k4=A=>{
  const N=A.flatMap(x=>[x,x.map(z=>(3-z)%3)]),Y=new Set(N.map(v=>v.join("")));
  const hit=(a,b)=>Y.has(a.map((x,j)=>(x+3-b[j])%3).join(""));
  for(let i=0;i<N.length;i++)for(let j=i+1;j<N.length;j++)if(hit(N[i],N[j]))for(let k=j+1;k<N.length;k++)if(hit(N[i],N[k])&&hit(N[j],N[k]))return true;
  return false;
 };
 for(let s=0;s<1<<Q.length;s++){
  const M=Q.filter((_,i)=>s>>i&1),n=M.length;
  const B=[];let W=new Set([0]);for(const x of M)if(!W.has(x)){B.push(x);W=new Set([...W].flatMap(y=>[y,add(y,x),add(y,neg(x))]));}
  if(B.length!==3)continue;rows[n][0]++;
  let R=new Set([0]);for(const x of M)R=new Set([...R].flatMap(y=>[add(y,x),add(y,neg(x))]));
  if(R.has(0))continue;rows[n][1]++;
  const basis=new Map();for(let j=0;j<27;j++)basis.set(cv[j].reduce((a,x,k)=>x===0?a:add(a,x===1?B[k]:neg(B[k])),0),cv[j]);
  const O=M.filter(x=>!B.includes(x)),A=B.map((_,i)=>O.map(x=>(3-basis.get(x)[i])%3));
  for(let j=0;j<O.length;j++)A.push(O.map((_,i)=>+(i===j)));
  const norm=v=>v.find(x=>x)===2?v.map(x=>(3-x)%3).join(""):v.join("");
  if(A.some(v=>v.every(x=>x===0))||new Set(A.map(norm)).size<n)continue;rows[n][2]++;
  if(k4(A))continue;rows[n][3]++;
  L.push({M,A});
 }
 return {rows,L};
}

const result=dualCensus();
const wins=result.rows.map((x,i)=>[i,x[3]]).filter(q=>q[1]);
if(JSON.stringify(wins)!=="[[7,78]]")throw Error("dual census mismatch");
console.log(wins);
```

The full degree-eighteen templates and their checker follow. Integers encode ternary coordinates little-endian.

```js
const templates=[{"r":4,"S":[1,3,4,9,10,12,27,28,39],"n":8160,"A":53,"B":68,"R":117,"x":["100000110","111100110","010010001","111100110","101101101","101000001","111000111","000110001","000111111"]},{"r":4,"S":[1,3,4,9,10,12,27,28,70],"n":8640,"A":62,"B":21,"R":99,"x":["110001110","110100100","001101001","000000111","101111000","011011011","100001100","001011001","010000111"]},{"r":4,"S":[1,3,4,9,10,12,27,31,43],"n":8256,"A":22,"B":63,"R":117,"x":["011011100","010011101","001100110","010011111","011100000","111000000","001110110","111001001","110110110"]},{"r":4,"S":[1,3,4,9,10,12,27,43,70],"n":1440,"A":41,"B":69,"R":99,"x":["101001001","000111111","111100000","000001111","111111000","001100100","110010000","110011100","101101001"]},{"r":4,"S":[1,3,4,9,10,27,28,39,40],"n":728,"A":48,"B":64,"R":99,"x":["001100110","101110011","100101010","001110011","101001111","001101111","110001100","101110110","111001010"]},{"r":4,"S":[1,3,4,9,10,27,28,39,43],"n":8832,"A":52,"B":15,"R":99,"x":["101011011","110000010","010101101","001110010","010000101","001001001","100100100","110011001","110001010"]},{"r":4,"S":[1,3,4,9,10,27,28,39,52],"n":2304,"A":17,"B":29,"R":81,"x":["011010100","010100001","100110101","010010100","101101010","101010000","110101110","000110111","001011110"]},{"r":4,"S":[1,3,4,9,10,27,30,36,52],"n":2232,"A":58,"B":37,"R":99,"x":["000111000","010110010","111000111","000111101","010000111","000111110","101000110","111000011","111100110"]},{"r":4,"S":[1,3,4,9,10,27,30,36,70],"n":4176,"A":7,"B":37,"R":117,"x":["011000001","011001001","100111010","011000100","100110101","111000101","000110010","100111010","011111010"]},{"r":4,"S":[1,3,4,9,10,27,30,37,49],"n":8832,"A":32,"B":15,"R":99,"x":["011001100","011001111","100110001","001111110","110000100","100001010","011110001","011110101","011010001"]},{"r":4,"S":[1,3,4,9,10,27,30,43,52],"n":8832,"A":4,"B":77,"R":99,"x":["111000011","111010000","100001110","110100011","000011110","011000100","101100011","111100001","100001011"]},{"r":4,"S":[1,3,4,9,10,27,30,52,76],"n":2304,"A":55,"B":12,"R":81,"x":["001100011","011101010","110100100","011100110","001011010","110100010","000011101","100011011","011011101"]},{"r":5,"S":[1,3,4,9,10,27,28,39,81],"n":4000,"A":37,"B":213,"R":81,"x":["011011110","001111100","100100111","010011000","010000011","011011000","001100011","010111010","101010011"]},{"r":5,"S":[1,3,4,9,10,27,30,37,81],"n":5520,"A":50,"B":220,"R":99,"x":["011100110","110011010","100010001","010101101","100011110","011100010","100011001","010010001","111000000"]},{"r":5,"S":[1,3,4,9,10,27,30,52,81],"n":12240,"A":119,"B":197,"R":81,"x":["110010110","100010001","001101101","011010010","100011100","110100010","001001110","110011100","101100000"]},{"r":5,"S":[1,3,4,9,10,27,39,66,81],"n":4080,"A":118,"B":124,"R":81,"x":["101001011","100011010","010010110","111001010","000110100","110010110","100100110","011001100","011000001"]},{"r":5,"S":[1,3,4,9,10,27,81,108,142],"n":5520,"A":169,"B":46,"R":81,"x":["110100111","100101001","001011110","000010101","001101011","100001011","101011110","001100010","101011101"]},{"r":5,"S":[1,3,4,9,10,27,81,108,148],"n":5760,"A":51,"B":110,"R":81,"x":["010111000","010010011","100101111","110101010","101000111","010110010","010111001","001001111","101110010"]},{"r":5,"S":[1,3,4,9,10,27,81,115,148],"n":19920,"A":197,"B":16,"R":63,"x":["100010011","010110100","101101110","001110111","100101010","011110101","010001010","001110010","100110000"]},{"r":5,"S":[1,3,4,9,16,27,52,79,81],"n":360,"A":241,"B":210,"R":63,"x":["010010001","111011000","000001111","100101010","101001101","000110111","000110011","111000110","001011100"]},{"r":5,"S":[1,3,4,9,16,27,81,108,142],"n":1920,"A":186,"B":161,"R":63,"x":["010111101","000110100","011001010","001011001","111110000","000111011","000010111","100110100","000110011"]},{"r":5,"S":[1,3,4,9,27,36,52,81,91],"n":18720,"A":230,"B":183,"R":63,"x":["101010011","011011001","010001110","010010011","010110010","101011100","011100011","111001010","001101101"]},{"r":5,"S":[1,3,4,9,27,36,52,81,97],"n":12480,"A":174,"B":41,"R":63,"x":["001000111","111000110","100110001","000111011","000110001","111000111","101011100","011101100","111110100"]},{"r":5,"S":[1,3,4,9,27,36,52,81,133],"n":960,"A":160,"B":164,"R":81,"x":["011011010","010010110","100011011","100011010","100001010","011010110","101101000","111101100","100010101"]},{"r":5,"S":[1,3,4,9,27,36,52,81,151],"n":1080,"A":203,"B":39,"R":63,"x":["011101011","111100101","100011001","101000110","110010110","011011000","111010000","011010011","010001111"]},{"r":5,"S":[1,3,4,9,27,36,81,97,196],"n":4480,"A":200,"B":66,"R":63,"x":["110100100","011011100","001010011","111100100","011001100","100010011","011011010","100001010","000111101"]},{"r":5,"S":[1,3,4,9,27,43,81,97,117],"n":3480,"A":48,"B":161,"R":45,"x":["101000010","111100010","001101101","001011101","011100110","101011001","111100001","101001110","100111001"]},{"r":5,"S":[1,3,4,9,27,43,81,127,148],"n":5120,"A":44,"B":114,"R":45,"x":["011011100","001011010","101000011","100011100","100101101","100101100","000101111","000011111","001101001"]},{"r":6,"S":[1,3,4,9,27,36,52,81,243],"n":1080,"A":539,"B":123,"R":63,"x":["010011001","011111000","001000111","100111100","110110100","000100111","110010000","011000100","011110100"]}];

function codec(r){
 const P=Array.from({length:r},(_,i)=>3**i),N=3**r,V=Array.from({length:N},(_,i)=>P.map(p=>Math.floor(i/p)%3));
 const id=v=>v.reduce((a,x,j)=>a+x*P[j],0),neg=V.map(v=>id(v.map(x=>(3-x)%3)));
 const add=V.map(u=>V.map(v=>id(u.map((x,j)=>(x+v[j])%3)))),diff=(a,b)=>add[a][neg[b]];
 const dot=(a,b)=>V[a].reduce((s,x,j)=>s+x*V[b][j],0)%3;
 const norm=i=>V[i].find(x=>x)===2?neg[i]:i, key=X=>X.slice().sort((a,b)=>a-b).join(",");
 const C=V.flatMap((_,i)=>i&&norm(i)===i&&!P.includes(i)?[i]:[]), F=r===6?-1:(1<<(1<<(r-1)))-1;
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

for(const [r,n] of [[3,0],[4,64736],[5,105640]]){
 const C=codec(r),L=C.blocked(9);if(L.size!==n)throw Error("exception count");
 for(const t of templates.filter(t=>t.r===r)){C.verify(t);if(C.orbit(t.S,L)!==t.n)throw Error("orbit size");}
 if(L.size)throw Error("unhandled template");
}
codec(6).verify(templates.find(t=>t.r===6));
console.log("all twenty-nine nine-direction templates verified");

```

Three archive cues: [nowhere-zero flow in the Lonely Runner archive](https://github.com/eliottcassidy2000/math/blob/5d477d4b16bc6f1967ad3850dba0d2b4b3361010/00-navigation/SESSION-LOG.md) suggested using signed dependence words rather than scanning all characters; [Frankl's six-column orbit compression](https://github.com/eliottcassidy2000/math/blob/baebc78a84eb6b2a1b9c4df4181f833ac6df4b5d/05-knowledge/results/frankl_six_matching_orbit_reduction_optimal_dual_weight_20261211.md) suggested that the residual terminal should be charged to columns and not ambient vertices; [the three-slot moment resultant](https://github.com/eliottcassidy2000/math/blob/c5cd354fb2ce38481fccee85b0f68cf27c503132/01-canon/theorems/THM-3028-three-slot-resultant-invariant-for-weight-sequences.md) suggested isolating a low-dimensional obstruction before rebuilding higher-rank data. Here the low-dimensional result is an exact 27-state graph computation and a marked palette extension, not a claim of an absolute shtuka.
