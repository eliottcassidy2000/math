# No genuine Hoffman–Singleton triangle hole through mass four

For the three-chart switch triangle incidence, suppose an integer target has a nonnegative rational filling and has total mass at most four in each chart. Then it has a **nonnegative integer filling**. This is an assertion inside the rational cone, not an assertion that the 23 balancing equations test cone membership. The known mass-14 genuine hole is [Fermat's explicit example](https://github.com/eliottcassidy2000/math/commit/ce9578da7040019290bab241486ce1582551f323). The present argument is independent of the number of active physical labels.

## Remove floors and classify the fractional support

Index each triangle by its switch edge, labeled by its retained physical edge. Start with any rational filling, subtract the integer floor from each triangle, and keep the fractional remainder. The remaining target is still nonnegative and integral in all three charts. Every vertex of the remaining state support has positive integral degree in the weighted sense, so there are at most four states on either side. Every edge weight is strictly between 0 and 1, so the fractional support has minimum unweighted degree two. It has no 4-cycles, as it is a subgraph of the physical switch graph. It is connected if nonempty, since each component would need at least three states on each side.

The only possibilities are a 6-cycle, an 8-cycle, or a theta with three internally disjoint paths of length three between opposite branch vertices. In fact a vertex of degree three needs three distinct other vertices on its own side at distance two, by the lack of 4-cycles. With only three vertices on the opposite side, all three would be its neighbors, leaving no way for the distance-two vertices to have a second neighbor. Hence a support with branching has four vertices on each side. The degree-square count (pairs of neighbors) allows at most nine edges, since with ten edges the minimum of the four pair counts on one side is eight, more than the six available pairs. At nine edges the degrees on each side are 3,2,2,2; the absence of 4-cycles forces the three theta paths to have lengths 3,3,3. Two cycles joined by a path would use at least twelve sites; a length-one theta path would force a 4-cycle with another path.

## Solve the physical-label constraints

For either cycle, solving the state margins leaves an interval in one edge-flow parameter, with integer endpoints because every edge weight is an integer offset plus or minus that parameter. The change per unit in the physical-label counts is the alternating label-count vector. The replay finds it is zero or primitive on every 6-cycle and primitive on every 8-cycle. In the nonzero case, an integer label target forces the parameter to be an integer by Bézout. In the zero case either integer endpoint works.

For the theta, all eight state margins must be one: they are positive integers and total mass is at most four per side. Its state-flow polytope is the convex hull of the three perfect matchings, one selecting the two outer edges on a path and the middle edge on each other path. For their respective physical-label vectors a,b,c, the replay finds that the gcd of the 2×2 minors of [b−a,c−a] is one. Thus these two difference vectors span a primitive rank-two lattice. For an integer target inside their triangle the two barycentric coefficients at b,c must both be integers; nonnegativity and their sum being at most one imply that the target is a vertex. Each surviving fractional block can therefore be replaced by an integer filling of the same residual target. Adding back the floors completes the proof.

## Exact local census

The construction is [Hardy's finite matching replay](https://github.com/eliottcassidy2000/math/blob/2f86776bfe809af5a76bdf3105f702c21cadf8b3/05-knowledge/results/hardy_hoffman_singleton_boolean_vertex_eigenspace_20261212.md). The five known physical permutations give a 350-state orbit of the fixed state, so it suffices to enumerate cycles through it and theta graphs with it as a branch vertex. The checks cover 1,845 hexagons (45 zero vectors), 121,680 octagons, and 2,400 theta graphs at that state. The result leaves mass five and above open below the known example; it does not classify all holes.

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');
const M=S.map(m=>[m.reduce((x,i)=>x|1n<<BigInt(i),0n), m.reduce((x,i)=>x|1n<<BigInt(E[i][0])|1n<<BigInt(E[i][1]),0n)]);
function pc(x){let n=0;while(x){x&=x-1n;n++}return n}

const sw=M.map(([a,b])=>M.flatMap(([c,d],j)=>pc(a&c)===1&&pc(b&d)===2?[j]:[]));
const parity=Array(350).fill(-1),q=[0];parity[0]=0;for(const i of q)for(const j of sw[i])if(parity[j]<0){q.push(j);parity[j]=1-parity[i];}

const label=M.map(([a])=>M.map(([b])=>{const x=a&b;return x?I.get(x):-1;}));
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const gc=v=>v.reduce((a,x)=>gcd(a,x),0);
const sub=(a,b)=>a.map((x,i)=>x-b[i]);
const vals=(sets)=>{
 const keys=[...new Set(sets.flat())];
 return sets.map(row=>keys.map(k=>row.filter(x=>x===k).length));
};
const stat={};function log(k){stat[k]=(stat[k]||0)+1;}
let hit=null;
function check(paths,sets){
 const [a,b,c]=vals(sets);
 if(!c){const d=gc(sub(a,b));log("cycle_"+paths[0].length+"_gcd"+d);if(d>1&&!hit)hit={paths,sets,d};return;}
 const u=sub(b,a),v=sub(c,a);let d=0;
 for(let i=0;i<u.length;i++)for(let j=i+1;j<u.length;j++)d=gcd(d,u[i]*v[j]-u[j]*v[i]);
 log("theta_gcd"+d);
 if(d!==1&&!hit)hit={paths,sets,d};
}
const gs=["00010203040m0n0o0k0l0j0f0g0h0i0b0c0d0e0a08090506070z101112130u0v0w0x0y0p0q0r0s0t191a1b1c1d1415161718","000115080z0f0g1c030x0r0t0e0d0c05060w0n1d0k0l130i160p0q0a0s0b0u100h0912040v180y0m19020o1b11141a17070j","00040302010c0b0a0e0d0o0n0m0l0k06050908070i0h0g0f0j191d1c1b1a0u0y0x0w0v14181716150p0t0s0r0q0z13121110","07060509080g0f0j0i0h00040302010e0d0c0b0a0n0m0l0k0o14181716150r0q0p0t0s131211100z1a191d1c1b0x0w0v0u0y","0100040y0v0j0f1b0l170d0s0n0o11070r0h12061c0a0b16091a0p1d0k05150z18080m0q140t0g0e020u030w0x1019130c0i"].map(s=>s.match(/../g).map(x=>parseInt(x,36)));
const eIndex=new Map(E.map(([i,j],k)=>[50*i+j,k]));
const sIndex=new Map(M.map(([m],k)=>[m,k]));
const maps=gs.map(g=>E.map(([a,b])=>bits[eIndex.get(50*Math.min(g[a],g[b])+Math.max(g[a],g[b]))]));
const oq=[0],os=new Set(oq);
for(const i of oq)for(const map of maps){
 const j=sIndex.get(S[i].reduce((m,k)=>m|map[k],0n));
 if(j===undefined)throw Error("bad image");
 if(!os.has(j)){os.add(j);oq.push(j);}
}
if(oq.length!==350)throw Error("not transitive: "+oq.length);
for(const a of [0]){
 const halves=Array.from({length:350},()=>[]);
 for(const b of sw[a]) for(const c of sw[b]) if(c!==a) for(const e of sw[c]) if(e!==b) halves[e].push([b,c]);
 for(const row of halves)for(let j=0;j<row.length;j++)for(let k=0;k<j;k++){
  const [b,c]=row[j],[f,g]=row[k],e=halves.indexOf(row);
  if(b===f||c===g)continue;
  check([[a,b,c,e,g,f]],[[label[a][b],label[c][e],label[g][f]],[label[b][c],label[e][g],label[f][a]]]);
 }

 const pp=Array.from({length:350},()=>[]);
 for(const b of sw[a])for(const c of sw[b])if(c!==a)for(const d of sw[c])if(d!==b){
  for(const e of sw[d])if(e>a&&e!==c)pp[e].push([b,c,d]);
 }
 for(let e=a+1;e<350;e++)for(let j=0;j<pp[e].length;j++){
  const [b,c,d]=pp[e][j];
  for(let k=0;k<j;k++){
   const [f,g,h]=pp[e][k];if(b===f||b===h||c===g||d===f||d===h)continue;
   const path=[a,b,c,d,e,h,g,f];
   check([path],[[label[a][b],label[c][d],label[e][h],label[g][f]],[label[b][c],label[d][e],label[h][g],label[f][a]]]);
  }
 }
 for(const e of q)if(parity[e]===1&&!sw[a].includes(e)){
  const p=[];
  for(const b of sw[a])for(const c of sw[b])if(c!==a&&sw[e].includes(c))p.push([b,c]);
  for(let i=0;i<p.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++){
   const P=[p[i],p[j],p[k]];
   if(new Set(P.map(r=>r[0])).size<3||new Set(P.map(r=>r[1])).size<3)continue;
   check(P.map(([b,c])=>[a,b,c,e]),P.map(([b,c],i)=>[label[a][b],label[c][e],...P.flatMap(([d,f],j)=>i===j?[]:[label[d][f]])]));
  }
 }
}
if(hit||JSON.stringify(stat)!==JSON.stringify({cycle_6_gcd0:45,cycle_6_gcd1:1800,cycle_8_gcd1:121680,theta_gcd1:2400}))throw Error(JSON.stringify({stat,hit}));
console.log(stat);

```
