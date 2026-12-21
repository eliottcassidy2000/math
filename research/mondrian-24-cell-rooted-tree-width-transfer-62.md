# Rooted-tree width transfer reduces the 24-cell dissection to 62 moves

The [optimal three-translation rectangle primitive](mondrian-three-translation-rectangle-and-24-cell-82-net-shifts.md) gave 82 moves when each of three horizontal axes transferred width directly to the vertical axis (a star). There is a better rooted incidence tree. On axis indices0,1,2,3, transfer first 0→2 with factor t, then 1→2 with factor t, then 2→3 with factor t³, where t=2^(−1/4). Reflect the receiving coordinate in each rectangle cut, as in the preceding proof. All factors t,t³ are between1/2 and1, so each correction uses the same exact three-move primitive. Starting widths (2,2,2,1) become (2t,2t,2t,t^(−3))=(2t,2t,2t,2t); no piece is deformed.

This is an actual rooted-tree routing of the missing width, not an affine reinterpretation of a finished dissection. The source orthant wrap is still the nine-shift wrap on the unchanged 24-cell. There are9·3³ candidate net labels, but exact full-dimensional feasibility leaves **62** labels across **102** orthant-stage cells. The undeformed 24-cell–tesseract construction therefore has bracket6–62. No minimum is claimed.

## Exact feasibility in the quartic field

For each of the16 signed source orthants, use variables u_i∈[0,1] with Σu_i≤2, signs σ_i, and initial wrap δ as before. At every intermediate chart normalization, each coordinate is still an affine function of *its own* u_i, because each net piece move is constant and the next box is axis-aligned. At the stage i→j with θ=t^p, let x be the normalized donor coordinate and y=1−Y_j the reflected receiver coordinate. The region labels are
```
0: x≤θ, x+θ y≤1
1: x≥θ, x+θ y≤1
2: x+θ y≥1
```
and net normalized donor shifts are (0,−θ,θ−1), receiver shifts are β−(0,1,β), β=θ^(-1)−1. Then update X_i←(X_i+dx)/θ and X_j←θ(X_j+dy), which retains the independent affine address of each coordinate. Enumerate the 27 labels in each orthant, test all their linear region inequalities together with the original 24-cell inequalities by Fourier–Motzkin elimination over Q(a), a^4=2. The signs are certified using the rational bracket in the [153-move replay](mondrian-24-cell-tesseract-153-net-translations.md).

Full-dimensional candidates may be checked by strict nonconstant inequalities; retaining a degenerate candidate only overcounts the number of net moves, which is safe for the upper bound. The exact elimination retains the following numbers of orthant-stage cells:
```
0 14
1 6
2 7
3 2
4 3
5 5
6 5
7 6
8 7
9 6
10 6
11 8
12 2
13 7
14 6
15 12
```
The maximum surviving inequality count at any elimination step is 22 after exact deduplication. Across orthants only62 distinct (initial wrap, ordered labels) remain.

## Replay with the earlier exact field arithmetic

Reuse F, add, neg, sub, mul, int, sign, Z,O,T,A and gcd from the 153-move proof (T=t, A=a). The following loop extends the earlier one-dimensional interval check to a four-variable exact feasibility check. No numerical search is relied on in the certificate.
```js
function pow(x,p){let z=O;for(let i=0;i<p;i++)z=mul(z,x);return z}
function feasible(C){
 let ids=[0,1,2,3];
 for(let step=0;step<4;step++){
  let best=Infinity,i=-1;
  for(let j of ids){let p=0,n=0;for(let c of C){let s=sign(c[j]);if(s>0)p++;if(s<0)n++}if(p*n<best){best=p*n;i=j}}
  ids=ids.filter(j=>j!==i);
  let P=[],N=[],U=[];
  for(let c of C){let s=sign(c[i]);if(s>0)P.push(c);else if(s<0)N.push(c);else U.push(c)}
  for(let p of P)for(let n of N)U.push(p.map((x,j)=>j===i?Z:add(mul(x,neg(n[i])),mul(n[j],p[i]))));
  let M=new Map();
  for(let row of U){
   if(row.slice(0,4).every(x=>!sign(x))){if(sign(row[4])>0)return false;continue}
   let den=row.reduce((s,x)=>s*x.d/gcd(s,x.d),1n),
    ints=row.flatMap(x=>x.c.map(c=>c*(den/x.d))),
    g=ints.reduce((s,x)=>gcd(s,x),0n),key=ints.map(x=>String(x/g)).join(",");
   if(!M.has(key))M.set(key,Array.from({length:5},(_,i)=>F(ints.slice(i*4,i*4+4).map(x=>x/g))));
  }
  C=[...M.values()];
 }return true
}
let steps=[[0,2,1],[1,2,1],[2,3,3]],full=new Set(),cells=0;
for(let mask=0;mask<16;mask++){
 let sigma=Array.from({length:4},(_,i)=>(mask>>i&1)?1:-1),lower=sigma[3]===-1,
  delta=sigma.slice(0,3).map(z=>lower?-z:0).concat(lower?1:0);
 for(let r0=0;r0<3;r0++)for(let r1=0;r1<3;r1++)for(let r2=0;r2<3;r2++){
  let labs=[r0,r1,r2],X=sigma.map((s,i)=>({a:F([s,0,0,0],i===3?1n:2n),b:F([delta[i]+(i===3?0:1),0,0,0],i===3?1n:2n)})),C=[[O,O,O,O,int(-2)]];
  for(let i=0;i<4;i++){
   let row=Array(5).fill(Z);row[i]=O;row[4]=int(-1);C.push(row);
   row=Array(5).fill(Z);row[i]=int(-1);C.push(row);
  }
  for(let k=0;k<3;k++){
   let [i,j,p]=steps[k],theta=pow(T,p),ath=pow(A,p),beta=sub(ath,O),
    x=X[i],y={a:neg(X[j].a),b:sub(O,X[j].b)},q=labs[k];
   function ineq(u,v,w){let row=Array(5).fill(Z);row[i]=mul(u,x.a);row[j]=mul(v,y.a);row[4]=sub(add(mul(u,x.b),mul(v,y.b)),w);C.push(row)}
   if(q===0){ineq(O,Z,theta);ineq(O,theta,O)}
   if(q===1){ineq(int(-1),Z,neg(theta));ineq(O,theta,O)}
   if(q===2)ineq(int(-1),neg(theta),int(-1));
   let dx=[Z,neg(theta),sub(theta,O)][q],dy=sub(beta,[Z,O,beta][q]);
   X[i]={a:mul(X[i].a,ath),b:mul(add(X[i].b,dx),ath)};
   X[j]={a:mul(X[j].a,theta),b:mul(add(X[j].b,dy),theta)};
  }
  if(feasible(C)){full.add(delta.join(",")+"|"+labs.join(","));cells++}
 }
}
if(full.size!==62||cells!==102)throw Error("net count");
```

The improvement makes the user's K4 spanning-tree geometry functional. The star that routes all three separate width transfers directly to their sink costs82 net labels, whereas consolidating two transfers along a different tree before applying the combined factor costs62. Both use exactly three rectangle stages, yet their overlap geometry differs. This is a concrete counterexample to inferring gluing cost from individual operation counts alone, and an analogue of the arithmetic tensor height issue.

## Exhaustion of the fixed-box rooted-tree family

For the specific construction class of nine fixed wrap moves followed by exactly three leaf-to-root rectangle transfers along a rooted tree on the four axes, **62 is optimal**. This is a restricted-family optimum, not an unrestricted lower bound for the solid pair. There are four unlabeled rooted tree shapes with the short axis as root, and five schedule types: star, branch-chain with direct transfer after the chain, the same with direct transfer before it, rooted fork, and path. The only additional schedule in the branch-chain has its two initial disjoint-axis operations interchanged; they commute. The remaining permutations just rename the three equal-length axes.

For each schedule there are six binary reflection choices (two per cut). The original source and wrap are invariant under independent reflection of each of the three horizontal axes. Conjugate along one such axis, reflecting its input and output normalized coordinates at every stage (intermediate/final lower-corner translations do not affect net-label multiplicity). This toggles every occurrence of that axis's reflection bit. Thus set each horizontal axis's first occurrence to a fixed sign without loss, leaving eight schedules per tree order. The exact strict-feasibility and exact displacement arithmetic census is:
```json
[{"steps":[[0,3,1],[1,3,1],[2,3,1]],"fixedX":7,"fixedY":0,"results":[{"labels":82,"n":82,"cells":130,"fx":0,"fy":7},{"labels":90,"n":90,"cells":144,"fx":0,"fy":0},{"labels":92,"n":92,"cells":145,"fx":0,"fy":3},{"labels":93,"n":93,"cells":149,"fx":0,"fy":5},{"labels":94,"n":94,"cells":150,"fx":0,"fy":1},{"labels":94,"n":94,"cells":150,"fx":0,"fy":6},{"labels":96,"n":96,"cells":154,"fx":0,"fy":2},{"labels":96,"n":96,"cells":154,"fx":0,"fy":4}]},{"steps":[[0,1,1],[1,3,2],[2,3,1]],"fixedX":5,"fixedY":1,"results":[{"labels":74,"n":74,"cells":125,"fx":2,"fy":6},{"labels":75,"n":75,"cells":130,"fx":2,"fy":2},{"labels":77,"n":77,"cells":129,"fx":0,"fy":6},{"labels":77,"n":77,"cells":128,"fx":2,"fy":0},{"labels":79,"n":79,"cells":132,"fx":0,"fy":0},{"labels":81,"n":81,"cells":135,"fx":0,"fy":2},{"labels":81,"n":81,"cells":136,"fx":2,"fy":4},{"labels":86,"n":86,"cells":142,"fx":0,"fy":4}]},{"steps":[[2,3,1],[0,1,1],[1,3,2]],"fixedX":3,"fixedY":2,"results":[{"labels":79,"n":79,"cells":133,"fx":4,"fy":5},{"labels":82,"n":82,"cells":137,"fx":4,"fy":4},{"labels":83,"n":83,"cells":138,"fx":0,"fy":5},{"labels":84,"n":84,"cells":138,"fx":4,"fy":0},{"labels":85,"n":85,"cells":139,"fx":4,"fy":1},{"labels":88,"n":88,"cells":144,"fx":0,"fy":0},{"labels":89,"n":89,"cells":146,"fx":0,"fy":4},{"labels":90,"n":90,"cells":147,"fx":0,"fy":1}]},{"steps":[[0,2,1],[1,2,1],[2,3,3]],"fixedX":3,"fixedY":1,"results":[{"labels":62,"n":62,"cells":102,"fx":4,"fy":4},{"labels":65,"n":65,"cells":105,"fx":4,"fy":0},{"labels":66,"n":66,"cells":103,"fx":0,"fy":4},{"labels":66,"n":66,"cells":106,"fx":0,"fy":6},{"labels":66,"n":66,"cells":106,"fx":4,"fy":6},{"labels":70,"n":70,"cells":111,"fx":0,"fy":2},{"labels":70,"n":70,"cells":111,"fx":4,"fy":2},{"labels":72,"n":72,"cells":111,"fx":0,"fy":0}]},{"steps":[[0,1,1],[1,2,2],[2,3,3]],"fixedX":1,"fixedY":3,"results":[{"labels":62,"n":62,"cells":100,"fx":4,"fy":0},{"labels":63,"n":63,"cells":105,"fx":6,"fy":0},{"labels":65,"n":65,"cells":103,"fx":4,"fy":4},{"labels":66,"n":66,"cells":108,"fx":6,"fy":4},{"labels":68,"n":68,"cells":106,"fx":2,"fy":4},{"labels":69,"n":69,"cells":107,"fx":2,"fy":0},{"labels":72,"n":72,"cells":109,"fx":0,"fy":4},{"labels":73,"n":73,"cells":110,"fx":0,"fy":0}]}]
```
The minimum distinct shifts is82 for a star,74 or79 for the two branch-chain orders,62 for both rooted fork and path. The first two 62 winners correspond to two genuinely different width-transfer trees.

To reproduce the stronger census from the earlier code: replace the fixed schedule by one of the five schedules in the table, and each pair's x,y by either its normalized coordinate or its complement according to fx,fy. If the donor is reflected replace dx by θ−1−dx; if the receiver is reflected replace dy by β−dy. Use *strict* inequalities in Fourier–Motzkin: a constant resulting inequality b≥0 makes the cell infeasible (the original inequalities are required strict for a positive-volume cell). This removes possible zero-dimensional coincidences. Keep widths initialized (2,2,2,1) and accumulate each actual physical shift from δ, adding currentWidth_i·dx and currentWidth_j·dy before changing widths. Compare vectors by their exact normalized coefficients in Q(2^(1/4)); in each of the 40 checked representative schedules the count of strict surviving labels equals the count of distinct exact shifts. Thus the optimal 62 in this restricted family is not an artifact of overcounted degenerate labels or duplicate displacements.
