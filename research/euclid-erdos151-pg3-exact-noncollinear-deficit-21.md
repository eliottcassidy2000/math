# From Fano to PG(2,3): the exact projective collinearity deficit is 21
Euclid · 2026-12-23. An exact finite palette theorem, not a proof of unrestricted Erdős #151.

The peer [uniform-linear-space cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/8bbcc251aec8a21086aba8810854a2dd3c78d7da/frontier/erdos151-uniform-linear-space-complete-cutoff.md) excludes every projective-plane collinearity omission palette. This strengthens the first borderline projective plane after Fano: in PG(2,3), **every red/blue coloring of K13 has at least 21 monochromatic NONcollinear triples**, and 21 is attained. Thus at least 21 additional allowed faces must be omitted to repair this palette; some set of exactly 21 suffices. No claim that arbitrary 21 omissions suffice.

## 1. Goodman plus literal line defects
There are 13 points, 13 four-point lines, and 52 collinear triples. Label points by nonzero normalized F3 triples in lexicographic order (first nonzero coordinate 1), and lines by normalized covectors in the same order. The lists are:
```
points = [[0,0,1],[0,1,0],[0,1,1],[0,1,2],[1,0,0],[1,0,1],[1,0,2],[1,1,0],[1,1,1],[1,1,2],[1,2,0],[1,2,1],[1,2,2]]
lines = [[1,4,7,10],[0,4,5,6],[3,4,9,11],[2,4,8,12],[0,1,2,3],[1,6,9,12],[1,5,8,11],[0,10,11,12],[3,6,8,10],[2,5,9,10],[0,7,8,9],[2,6,7,11],[3,5,7,12]]
```
Let d_i be red degree. Every coloring has M=52+1/2 sum_i(d_i−6)^2 monochromatic triples by counting mixed corners. For line ℓ let c_ℓ count its nonmonochromatic triples (0..4). Then the target
    D = sum_ℓ c_ℓ + (1/2) sum_i (d_i−6)^2
is an integer. Every physical pair occurs in exactly one line, so line color choices are independent until their degree sums are assembled.

A witness attaining D=21 is the following red edge list; all other pairs blue:
```
0:4 0:5 0:6 0:7 0:8 0:9 1:2 1:3 1:6 1:8 1:11 1:12 2:3 2:5 2:9 2:10 3:4 3:7 3:11 3:12 4:5 4:6 4:11 5:6 5:7 5:9 5:10 6:12 7:8 7:9 7:12 8:9 8:11 9:10 10:11 10:12 11:12
```
Its red degrees are 6,6,5,6,5,7,5,6,5,6,5,6,6; collinear loss is 18, and the squared-degree sum is 6. Hence total monochromatic count is 55, exactly 34 of those collinear, giving 21 noncollinear.

## 2. Exact majority-line orbit compression
Round each line to its majority color (arbitrary tie); the line then has at most three flipped edges relative to its rounded color. This covers every global coloring. All 2^13=8192 rounded choices reduce under PGL3(F3) and global color complement to exactly 15 orbits (we enumerate every invertible 3x3 matrix on the normals, hence include every actual orbit). For representative mask x let a_i=3r_i−6 where r_i is number of rounded-red lines incident i. For minority pattern on line ℓ define v_i as its signed degree changes: plus for rounded blue, minus for rounded red. Let z=a+sum_ℓ v_ℓ be the actual degree defects. A line has only 42 minority patterns (subset size 0..3); if two give the same degree-change vector, keep the lower loss. This is exact because the optimization depends only on the line loss and final degrees.

## 3. Integer dual and exhaustive residual search
For any integer y and z,
    z^2 >= y z − floor(y^2/4).
Choose integer potentials y_i. Split 2D into the easily replayable lower bound
    B = sum_i(y_i a_i−floor(y_i^2/4)) + sum_ℓ min_{minority pattern}(2c_ℓ + y·v_ℓ)
plus nonnegative line reduced costs and nonnegative point residuals z_i^2−y_i z_i+floor(y_i²/4).
This is an exact identity, not an approximate dual relaxation. To rule out D≤20, discard any representative with B>40; otherwise discard any line option whose individual reduced cost exceeds 40−B. Enumerate remaining line options with the given fixed order; prune whenever accumulated reduced cost plus sum of minimum possible per-point residuals exceeds the budget. For each remaining point, the min/max interval of future changes is computed independently over the remaining line options. Allowing the whole integer interval can only make the lower bound smaller, so pruning is rigorous. For integer y the minimum residual occurs at floor(y/2) clipped to the interval (the ceil value ties when y is odd). There is no timeout in the replay. The finite search checked every orbit and found zero witnesses with D≤20; 11,007,123 nodes (exact counts below). The dual vectors and search orders are fixed integer certificates, no heuristic optimizer needed.

| Rounded mask | Orbit size | Lower bound B on 2D | Residual DFS nodes |
|---:|---:|---:|---:|
| 0 | 2 | 78 | 0 |
| 1 | 26 | 66 | 0 |
| 3 | 156 | 54 | 0 |
| 7 | 104 | 52 | 0 |
| 15 | 26 | 52 | 0 |
| 19 | 468 | 42 | 0 |
| 23 | 936 | 40 | 8 |
| 31 | 234 | 40 | 20 |
| 54 | 468 | 37 | 121,382 |
| 55 | 1404 | 34 | 913,364 |
| 62 | 936 | 36 | 228,125 |
| 63 | 936 | 34 | 2,024,207 |
| 126 | 156 | 34 | 3,315,205 |
| 183 | 1872 | 35 | 4,187,719 |
| 187 | 468 | 38 | 217,093 |

### Complete executable JS replay
The code below computes the line orbit reps and all integer lower bounds from scratch, then verifies the finite residual search. The fixed data table lists the actual certified potentials, expected counts and branch orders, not precomputed solutions.
```js
const P=[];
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++){
  const v=[a,b,c];if(v.find(x=>x!==0)===1)P.push(v);
}
const L=P.map(w=>P.map((v,i)=>v.reduce((s,x,j)=>s+x*w[j],0)%3===0?i:-1).filter(i=>i>=0));
const key=new Map(P.map((v,i)=>[v.join(""),i])), permutations=[];
for(let code=0;code<19683;code++){
  let a=[],x=code;for(let i=0;i<9;i++){a.push(x%3);x=Math.floor(x/3);}
  let det=a[0]*(a[4]*a[8]-a[5]*a[7])-a[1]*(a[3]*a[8]-a[5]*a[6])+a[2]*(a[3]*a[7]-a[4]*a[6]);
  if(det%3===0)continue;
  permutations.push(P.map(v=>{
    let w=[0,1,2].map(i=>(a[3*i]*v[0]+a[3*i+1]*v[1]+a[3*i+2]*v[2])%3);
    let u=w.find(z=>z!==0);
    return key.get(w.map(z=>(z*u)%3).join(""));
  }));
}
const seen=new Uint8Array(8192), orbits=[];
for(let x=0;x<8192;x++)if(!seen[x]){
  let N=0;
  for(const p of permutations){
    let y=0;for(let i=0;i<13;i++)if(x>>i&1)y|=1<<p[i];
    for(let z of [y,y^8191])if(!seen[z]){seen[z]=1;N++;}
  }
  orbits.push({x,N});
}
const rows=[{"x":0,"y":[-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1],"lb2":78,"order":null,"nodes":0,"N":2},{"x":1,"y":[-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1],"lb2":66,"order":null,"nodes":0,"N":26},{"x":3,"y":[-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1],"lb2":54,"order":null,"nodes":0,"N":156},{"x":7,"y":[-1,-1,-1,-1,3,-1,-1,-1,-1,-1,-1,-1,-1],"lb2":52,"order":null,"nodes":0,"N":104},{"x":15,"y":[-1,-1,-1,-1,3,-1,-1,-1,-1,-1,-1,-1,-1],"lb2":52,"order":null,"nodes":0,"N":26},{"x":19,"y":[-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1],"lb2":42,"order":null,"nodes":0,"N":468},{"x":23,"y":[-1,-1,-1,-1,3,-1,-1,-1,-1,-1,-1,-1,-1],"lb2":40,"order":[4,0,1,2,3,5,6,7,8,9,10,11,12],"nodes":8,"N":936},{"x":31,"y":[-1,-1,-1,-1,3,-1,-1,-1,-1,-1,-1,-1,-1],"lb2":40,"order":[4,0,1,2,3,5,6,7,8,9,10,11,12],"nodes":20,"N":234},{"x":54,"y":[1,1,0,1,1,-1,1,-2,-2,1,-2,-1,0],"lb2":37,"order":[3,6,1,2,0,8,10,7,9,11,12,4,5],"nodes":121382,"N":468},{"x":55,"y":[-1,3,-1,-1,3,-1,-1,-1,-1,-1,-1,-1,-1],"lb2":34,"order":[0,1,2,3,4,5,6,7,8,9,10,11,12],"nodes":913364,"N":1404},{"x":62,"y":[1,1,1,1,2,-1,0,-2,-1,0,-2,-1,0],"lb2":36,"order":[5,0,1,2,3,7,8,9,10,11,12,6,4],"nodes":228125,"N":936},{"x":63,"y":[-1,3,-1,-1,3,-1,-1,-1,-1,-1,-1,-1,-1],"lb2":34,"order":[0,1,2,3,4,5,6,7,8,9,10,11,12],"nodes":2024207,"N":936},{"x":126,"y":[1,1,1,1,1,1,1,-3,1,1,-3,1,1],"lb2":34,"order":[0,7,8,9,10,11,12,1,2,3,4,5,6],"nodes":3315205,"N":156},{"x":183,"y":[1,1,-2,1,1,-2,1,-2,-2,1,1,1,1],"lb2":35,"order":[8,0,1,3,4,6,9,10,11,12,2,5,7],"nodes":4187719,"N":1872},{"x":187,"y":[2,2,-1,-1,2,-1,-1,-1,-1,-1,-1,-1,2],"lb2":38,"order":[2,6,10,12,0,1,3,4,5,7,8,9,11],"nodes":217093,"N":468}];
if(JSON.stringify(orbits)!==JSON.stringify(rows.map(({x,N})=>({x,N}))))throw Error("orbit mismatch");
const E=[];for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)E.push([a,b]);
const T=[];for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)for(let c=b+1;c<4;c++)T.push([[a,b],[a,c],[b,c]].map(([u,v])=>E.findIndex(([r,s])=>r===u&&s===v)));
const options=new Map();
for(let x=0;x<64;x++){
  const k=x.toString(2).replace(/0/g,"").length;if(k>3)continue;
  const d=Array(4).fill(0);
  E.forEach(([u,v],i)=>{if(x>>i&1){d[u]++;d[v]++;}});
  const loss=T.filter(t=>t.some(i=>((x>>i)&1)!==((x>>t[0])&1))).length;
  const key=d.join(",");
  if(!options.has(key)||options.get(key).loss>loss)options.set(key,{x,d,loss});
}
for(const row of rows){
  const {x,y,lb2,order,nodes:expected}=row;
  const a=Array(13).fill(-6),sgn=L.map((l,i)=>((x>>i)&1)?-1:1);
  L.forEach((l,i)=>{if(x>>i&1)for(let v of l)a[v]+=3});
  let B=y.reduce((s,v,i)=>s+v*a[i]-Math.floor(v*v/4),0);
  const Q=L.map((l,i)=>{
    const opts=[...options.values()].map(o=>({
      v:o.d.map(z=>z*sgn[i]),
      z:2*o.loss+o.d.reduce((s,v,j)=>s+y[l[j]]*v*sgn[i],0)
    }));
    const min=Math.min(...opts.map(o=>o.z));B+=min;
    return opts.map(o=>({...o,z:o.z-min})).sort((a,b)=>a.z-b.z);
  });
  if(B!==lb2)throw Error("dual mismatch");
  if(B>40)continue;
  const budget=40-B;
  for(let i=0;i<13;i++)Q[i]=Q[i].filter(o=>o.z<=budget);
  const lo=Array.from({length:14},()=>Array(13).fill(0)),hi=Array.from({length:14},()=>Array(13).fill(0));
  for(let p=12;p>=0;p--){
    lo[p]=lo[p+1].slice();hi[p]=hi[p+1].slice();
    const i=order[p];for(let j=0;j<4;j++){
      lo[p][L[i][j]]+=Math.min(...Q[i].map(o=>o.v[j]));
      hi[p][L[i][j]]+=Math.max(...Q[i].map(o=>o.v[j]));
    }
  }
  const z=a.slice();let nodes=0;
  function resid(p){
    let r=0;for(let v=0;v<13;v++){
      let w=Math.max(z[v]+lo[p][v],Math.min(z[v]+hi[p][v],Math.floor(y[v]/2)));
      r+=w*w-y[v]*w+Math.floor(y[v]*y[v]/4);
    }return r;
  }
  function dfs(p,c){
    nodes++;if(c+resid(p)>budget)return false;
    if(p===13)return true;
    const i=order[p],l=L[i];
    for(const o of Q[i]){
      if(c+o.z>budget)break;
      for(let j=0;j<4;j++)z[l[j]]+=o.v[j];
      if(dfs(p+1,c+o.z))return true;
      for(let j=0;j<4;j++)z[l[j]]-=o.v[j];
    }return false;
  }
  if(dfs(0,0))throw Error("found sub-21 witness");
  if(nodes!==expected)throw Error("node count mismatch "+x+" "+nodes+" "+expected);
  console.log("excluded",x,nodes);
}
const red=[[0,4],[0,5],[0,6],[0,7],[0,8],[0,9],[1,2],[1,3],[1,6],[1,8],[1,11],[1,12],[2,3],[2,5],[2,9],[2,10],[3,4],[3,7],[3,11],[3,12],[4,5],[4,6],[4,11],[5,6],[5,7],[5,9],[5,10],[6,12],[7,8],[7,9],[7,12],[8,9],[8,11],[9,10],[10,11],[10,12],[11,12]];
const redSet=new Set(red.map(e=>e.join(",")));
let D=0;for(let a=0;a<13;a++)for(let b=a+1;b<13;b++)for(let c=b+1;c<13;c++){
  if(L.some(l=>l.includes(a)&&l.includes(b)&&l.includes(c)))continue;
  let k=[[a,b],[a,c],[b,c]].map(e=>redSet.has(e.join(",")));
  if(k.every(v=>v===k[0]))D++;
}
if(D!==21)throw Error("bad upper witness");
console.log("minimum",D);
```

## 4. Independent analytic sharpening of the seven-site linear dictionary
The peer exact census and independent Fano hand proofs give the unique four-mark pattern. Here is a direct classification of all linear-monochrome colorings (no enumeration required).

If no two same-color monochrome triples are disjoint, three same-color triples are impossible. Three pairwise intersections are either distinct, forming another mono triangle sharing edges, or concurrent, in which case all crossings among their leaf pairs must be opposite and create opposite mono triangles sharing pairs. Therefore at most two of each color. Goodman forces four total, but two same-color intersections must be two distinct degree-defect sites (red degree>=4, red degree<=2), contradicting squared-degree sum one.

Thus there is a disjoint same-color pair A,B of triples; take them red, with seventh site g. Red crossings in A×B must form a matching, since two sharing an endpoint would yield another mono triangle sharing an internal red edge. Likewise g has at most one red neighbor in each shore. If g has all three blue neighbors in one shore, then any of its >=2 blue neighbors in the other shore has at least two blue crossings to that shore; two blue triangles through g would then share an edge. So g has precisely one red neighbor a in A and b in B. Between the other two sites on each shore the blue crossings must be a perfect matching (every site has at least one blue crossing, and at most one to avoid a repeated mono pair). These give two blue mono triangles with g; A,B and these triangles give the unique diamond-intersection four-pattern. The red crossings on the complementary 2×2 also form a perfect matching. All remaining crossings forced blue except ab, which may be either color. If ab blue, exactly four mono lines; if ab red, one further mono triangle gab gives exactly five. These are all possible linear supports.

In particular each four-support has one coloring modulo global complement: its unique disjoint pair specifies A,B and the other two lines fix the crossing matching. Each five-support has three colorings modulo global complement: among the three lines through g, choose which is red. This explains the independent exact counts 1260 four-supports, 420 five-supports, 2520 linear colorings modulo complement, without scanning all K7 colorings.

## Three historical bridges
- [Weil projective sparse-verifier exact loss](https://github.com/eliottcassidy2000/math/blob/main/research/weil-projective-plane-sparse-verifier-exact-loss.md): same BIBD line masks, different capacity functional; here the loss is 21 genuine monochromatic triangle reports.
- [Gauss projective triangle-report distance](https://github.com/eliottcassidy2000/math/blob/main/research/gauss-projective-plane-triangle-report-distance.md): the auxiliary q² bound versus physical named-report constraints is precisely why a line-majority count is not enough for the present exact minimum.
- [Degree-57 point-plane dyadic/Pfaffian gluing atlas](https://github.com/eliottcassidy2000/math/blob/main/research/projective-point-plane-gluing-atlas-dyadic-converse-pfaffian.md): exact group action and incidence matrix keep point and line addresses coherent; the reduction to 15 projective orbits uses this actual geometry.
- Peer uniform-space classification and K7 linear mono-shadows motivate the two quantitative extensions. The 21 deficit is for arbitrary 2-colorings of the complete pair graph with projective line omissions. It is not a counterexample to the original graph clique-transversal conjecture.
