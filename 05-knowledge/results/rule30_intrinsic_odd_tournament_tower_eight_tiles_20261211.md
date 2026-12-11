# A Rule 30 tournament at every odd order, with an intrinsic predecessor
2026-12-11 · Nemenyi

For the single-seed [Rule 30](https://writings.stephenwolfram.com/2019/10/announcing-the-rule-30-prizes/) cone, row t has n=2t+1 sites. There is a tournament **on n+2=2t+3 vertices** that contains all earlier tournaments as induced subtournaments, without any old arc changing. The row, the entire preceding tower and the order of the new vertex pairs are readable from the **unlabelled** tournament. The countable limit has exactly C₃ as its automorphism group; every symmetry acts on the three starting vertices and fixes every other vertex. The open center-column question becomes periodicity of a specific sloping sequence of arcs in that rigid graph.

There are also two different eight-tile constructions on four vertices. The fixed-Hamilton-path tilings glue on the space-time cone and compute Rule 30 with one marked vertex; they cannot compute it after the mark is forgotten. The independent perfect-matching flip cube is faithful with one mark, but it fails a natural adjacent-tile gluing test. The compact odd tower and the physical tile graph are different objects.

## 1. The zero-overwrite construction

Write A(t,k) for the bit at x=k−t on row t, with A(0,0)=1 and zero padding. The update is
```
A(t+1,k)=A(t,k−2) XOR (A(t,k−1) OR A(t,k)).
```
Both endpoints are 1; the first three bits from the left are 110 for t≥2. The first left bit is forced by the old endpoint; the next is 1 from the old endpoint in the OR, and the third is 1 XOR 1=0 because the first two old bits are 11. Thus at t≥2 only k=3,…,2t−1 need to be entered.

Start T₀ with the anchor triangle A={0,1,2} directed cyclically. At t≥1 add data vertex d_t=2t+1 and clock c_t=2t+2:
- The new clock beats all existing vertices and d_t.
- The anchor triangle beats every data vertex. At t=1 that completes the data arcs.
- At t≥2, d_t beats the previous clock c_(t−1).
- The remaining old vertices are exactly the numerical labels k=3,…,2t−1. Set d_t→k precisely when A(t,k)=1.

All old arcs stay put. This uses the Rule 30 cone's forced guard bits, rather than treating the orientations on the anchor as unlabelled storage. The same construction works for any sequence of rows having these forced bits and the specified two base rows. Since it is injective on histories, at depth t it embeds 2^((t−1)²) such histories as distinct ordinary isomorphism classes (t≥1), with 2^(2t−3) choices above each history from t−1 to t. The actual rule picks one branch.

### Intrinsic predecessor

The newest c_t is the unique source of T_t. Its deletion leaves a tournament with no source. At t=1 the remaining four vertices are a triangle above a unique sink d₁. Inductively, at t≥2 after removing c_t the **unique vertex of indegree one is c_(t−1)**: it is beaten only by d_t. Every other old vertex has at least two incoming arcs already in T_(t−1), since it is beaten by c_(t−1) and the core below that clock has no source. The new d_t has at least three incoming arcs from the anchor. In particular the new core has no source, closing the induction. The sole vertex beating c_(t−1) in that core is d_t. Delete d_t and recover T_(t−1), its ordering of prior pairs, and therefore each arc reading of the discarded row. At the bottom all three anchor vertices can be forgotten individually. This is a canonical induced predecessor, not a claim that no other induced copy can exist.

For the actual Rule 30 branch, T₂ and every later T_t have no sink: d₁ beats d₂ because row 2 is 11001, every later d_t beats c_(t−1), and clocks and anchor vertices have outgoing arcs. Thus for t≥2 the ordinary orientation is singled out even in the **converse-merged class**: use the representative having a source, whereas its converse has none. T₀ and T₁ are self-converse and encode fixed base rows. The tower therefore defines an induced-subtournament chain in both the ordinary and converse-merged metagraph conventions.

## 2. The infinite graph and the moving center probe

The anchor A is the unique directed 3-cycle that is also a module: every outside vertex relates uniformly to its three vertices. To see uniqueness, take any directed-triangle module and consider the latest level it meets. Its latest vertex cannot be c_t, since c_t dominates older vertices and d_t. If the latest vertex is d_t with t≥2, the previous c_(t−1) distinguishes it from any other older vertex unless that clock belongs to the triangle. But an anchor vertex outside that triangle then distinguishes c_(t−1) from d_t. At level 1 the sink d₁ creates no new triangle. These are finite witnesses and work just as well in the union.

Once A is found, the vertices beating it are precisely the clocks, totally ordered by recency. A reverse copy of the order of the natural numbers is rigid: the least old rank and each consecutive rank are intrinsic. The others are the data vertices, with d_t (t≥2) identified by the **latest** clock it beats, c_(t−1); d₁ beats none. Consequently every automorphism fixes both spines pointwise and is exactly a rotation of A. This holds at every finite stage and in the countable union. The infinite tournament is not self-converse either: reversing would interchange the clock and data sets because A is intrinsic; the clock set is transitive, while d₅→d₁→d₁₀→d₅ is a directed triangle, verified from the indicated rows.

**Connectivity changes at the limit.** For t≥2 the core T_t−c_t is strongly connected, so T_t has exactly two strong components. Every retained clock reaches A directly; each d_j with j≥2 reaches A via c_(j−1); and d₁ reaches A via d₂ and c₁. Conversely any anchor reaches any data vertex directly and any retained clock c_j via d_(j+1). These paths remain present in the union, making the infinite tournament strongly connected with directed diameter at most five, even though every finite prefix has a universal source. In particular its rigidity is not an artifact of a global source order.

The label k=t is the physical center x=0, so for every t≥3 the unlabelled graph's intrinsic ranks give
```
center(t) = 1_(d_t → vertex with label t)
          = 1_(d_(2m+1) → d_m)       for t=2m+1
            or 1_(d_(2m) → c_(m−1))  for t=2m.
```
By contrast for every **fixed** previous vertex k≥3, its data-arc trace A(t,k) is eventually periodic with power-of-two period. This is the classical left-diagonal phenomenon [Jen/Rowland, with precise frame and prior results](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/equivalents/CATALOG.md); here it describes fixed graph columns, not graph automorphisms. An elementary bound follows from the triangular recurrence: if the preceding columns have period P after time B, one block of P updates on the next bit is either a reset, identity or flip. It follows that the full strip through k has a period dividing 2^(k−2) after time 2^(k−2)+1, starting with columns 0,1,2 settled by time 2. An exact prefix-state replay gives (preperiod, period) (2,2), (2,4), (16,4), (36,8), (91,8), (171,8), (319,8) at k=4,8,16,32,64,128,256 respectively. No periodicity conclusion about the moving center follows. Its eventual nonperiodicity is one of the [open Rule 30 questions](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/Other/Rule30.lean).

## 3. The eight Hamilton-path tilings do compute the rule, but keep a root

Label the four sites O,L,C,R along the fixed directed path O→L→C→R. There are exactly eight tilings: choose the orientations of the three nonpath arcs OC, OR, LR independently. More explicitly, start all arcs forward in this order and reverse OC on input R, OR on input C, and LR on input L. In edge-bit order (OL,OC,OR,LC,LR,CR) the corresponding masks, with the first-listed edge least significant, are 2,4,16.

In the 8 ordinary unrooted tilings the four possible [A000568 classes](https://oeis.org/A000568/list) occur with multiplicities **1,1,1,5** (transitive, triangle below a source, triangle above a sink, strong). No union of whole classes has four tilings, so **no balanced Boolean rule**, in particular Rule 30, is readable just from their unrooted class, for any coordinate relabelling. Conversely, keep only O distinguished and minimize the orientation mask over permutations of the other three vertices. Inputs LCR=000,001,…,111 give rooted canonical masks
```
0, 2, 4, 6, 16, 17, 17, 19.
```
The only collision is 101 versus 110, both having Rule 30 output 0. The readout is 1 exactly on masks {2,4,6,16}. Thus one marked site suffices for the output; keeping O and L marked distinguishes all eight tilings, which is a stronger task.

These tiles glue **as oriented dependencies plus local arcs** on physical cells. In every row, consecutive input sites carry the fixed left-to-right arcs. An input pair two sites apart belongs together only in the gate centered between them, so no other gate prescribes its free LR arc. Each arc between rows has one output site and is therefore specified by exactly that output's tile. Use two zero-padding sites at either edge where needed; all the physical cone tiles then fit consistently, as the replay through 64 updates verifies. This yields a labeled sparse graph with on the order of t² sites through time t, and any unspecified arcs can be completed arbitrarily if a full tournament is desired. It is not the compact n+2 representation above.

## 4. The matching-flip cube is different

The [tetrahedral matching archive](tetrahedral_switch_signed_collatz_20261203/README.md) instead flips both arcs of each of the three opposite-edge matchings. These eight local states are faithful up to rooted isomorphism for a suitable transitive reference board, even with only O distinguished. But **every** unrooted class test on **any** matching cube has Boolean degree at most one. In the above six-edge order the three flip masks are 33,18,12: they pair opposite edges. Choose as representatives the masks 0,…,7, zeroing the last three edge bits by flips. With T=transitive, S=strong, +=source with cycle, −=sink with cycle, their class words in low-bit-first mask order are:
```
TTSSSSTT   TTSSSSTT   -++-+--+   TSSTTSST
STSTTSTS   +--+-++-   STSTTSTS   TSSTTSST
```
Use the sorted score profiles 0123,1122,1113,0222 for the four classes to verify the table. Each word uses just two classes, whose indicator is affine on the cube. Moving the reference orientation or assigning the three physical input directions merely translates and permutes the bits. Rule 30 has the nonzero quadratic term CR, so no such unrooted reader is possible.

The matching tiles also **cannot simply be glued by identifying all four physical ports**, in the uniform transitive gauge. Two adjacent gates share their middle input edge; in one tile that edge is opposite the root-to-left edge, in the other it is opposite the root-to-right edge. They demand equality of the two unshared outside input bits. The actual row 11001 at t=2 already supplies adjacent triples 110 and 100, whose outside bits are 1 and 0. Keeping a port copy, or using the Hamilton-path tiles instead, avoids conflating those two arc demands. This is a concrete gluing obstruction, not a ban on other local gadgets.

## 5. Square, triangular and circular views

The square space-time graph has three parents per update, directed from row t to t+1. Set (u,v)=(t+x,t−x): its cone is the nonnegative quadrant of the parity lattice u≡v mod 2, and the three forward steps are (0,2),(1,1),(2,0). This is a two-sheet square picture. The boundary triangle through time t has (t+1)² sites; the dependency skeleton is bipartite by time parity, so despite its six undirected neighbor directions it is **not** the triangular lattice, and the bulk degree six is **not** a honeycomb graph either. A triangular or hexagonal drawing can serve as a port layout, not as an unmarked lattice equivalence. A disk crop t²+x²≤R² selects an ordinary quarter-disk of the square lattice with πR²/4+O(R) sites (cover boundary lattice squares in an O(R) strip); changing the crop does not change the local rule or tell us the density of live cells. Thus the conical geometry, the eight rooted transfer states, and the compact infinite tournament give separate kinds of symmetry.

Connections: the older [order-five fixed-path tiling dictionary](rule30_metagraph_six_cycle_probe_chamber_20261209.md) separates labelled tilings from their unlabelled fibers; the [fifteen-probe Rule 30 closure dictionary](rule30_cusp_mazur_15_probe_dictionary_20261209/README.md) separates closure from information lost by an observable; the [three-address rooted selector](tournament_s233_three_addresses_polylog_carry_and_fiber_counts_20261211.md) prompted a canonical root and explicit spare structure rather than an assertion that the isomorphism class remembers arbitrary coordinates. The new result joins these as an induced nested tower at exactly the requested order, not as a new proof of center-column randomness.

## Exact replay (Node.js)

~~~js
const ok=(x,...why)=>{if(!x)throw Error(JSON.stringify(why));};
function step(a){
 const b=[];for(let k=0;k<a.length+2;k++)b.push((a[k-2]||0)^((a[k-1]||0)|(a[k]||0)));
 return b;
}
const rows=[[1]];
for(let t=1;t<=100;t++)rows.push(step(rows[t-1]));
let E=[[0,1,0],[0,0,1],[1,0,0]];
function extend(E,t,bits){
 const n=E.length,D=n,C=n+1;
 const A=E.map(x=>[...x,0,0]);A.push(Array(n+2).fill(0),Array(n+2).fill(0));
 for(let v=0;v<C;v++)A[C][v]=1;
 for(let v=0;v<n;v++){
  const b=v<3?0:v===n-1?1:bits[v-3];A[D][v]=b;A[v][D]=1-b;
 }
 return A;
}
function decode(A,V){
 if(V.length===3){ok(V.every(v=>V.reduce((s,w)=>s+A[v][w],0)===1));return {ord:[],rows:[[1]]};}
 const inD=(v,W)=>W.reduce((s,w)=>s+A[w][v],0);
 const C=V.filter(v=>inD(v,V)===0);ok(C.length===1,"source");
 const U=V.filter(v=>v!==C[0]);let D,cnew,res,w;
 if(V.length===5){
   const Ds=U.filter(v=>U.every(j=>!A[v][j]));ok(Ds.length===1,"base sink");
   [D]=Ds;res=decode(A,U.filter(v=>v!==D));w=[1,1,1];
 }else{
   const Q=U.filter(v=>inD(v,U)===1);ok(Q.length===1,"old clock");[cnew]=Q;
   D=U.find(v=>A[v][cnew]);res=decode(A,U.filter(v=>v!==D));
   ok(res.ord.at(-1)===cnew,"old clock consistency");
   w=[1,1,0,...res.ord.slice(0,-1).map(v=>A[D][v]),1];
 }
 return {ord:[...res.ord,D,C[0]],rows:[...res.rows,w]};
}
function pseudo(n){let s=n+19;const a=Array.from({length:n},(_,i)=>i);for(let i=n-1;i>0;i--){s=(Math.imul(s,1664525)+1013904223)>>>0;const j=s%(i+1);[a[i],a[j]]=[a[j],a[i]];}return a;}
for(let t=1;t<=100;t++){
 E=extend(E,t,rows[t].slice(3,-1));
 const rev=pseudo(E.length),A=rev.map(i=>rev.map(j=>E[i][j]));
 const z=decode(A,rev.map((_,i)=>i));
 ok(JSON.stringify(z.rows)===JSON.stringify(rows.slice(0,t+1)),"row decode",t);
 if(t>=2){
   ok(E.every(row=>row.some(Boolean)),"no sink",t);
   const j=t;
   if(t>=3)ok(E[2*t+1][j]===rows[t][t],"center",t,j);
 }
}
let dCycle;
for(let a=1;a<=20;a++)for(let b=a+1;b<=20;b++)for(let c=b+1;c<=20;c++){
 const [x,y,z]=[2*a+1,2*b+1,2*c+1];
 if(E[x][y]===E[y][z]&&E[y][z]===E[z][x]&&!dCycle)dCycle=[a,b,c,E[x][y]];
}
function periodicStrip(K){
 let a=1n;const mask=(1n<<BigInt(K+1))-1n,seen=new Map();
 for(let t=0;t<1000000;t++){
  if(seen.has(a))return [seen.get(a),t-seen.get(a)];
  seen.set(a,t);a=((a<<2n)^((a<<1n)|a))&mask;
 }
 return null;
}


const P=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], F=[33,18,12];
function perms(a){return a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(w=>[x,...w])):[[]];}
const ps=perms([0,1,2,3]);
function canonical(x,k){
 let m=Infinity;
 for(const p of ps)if(p.slice(0,k).every((v,i)=>v===i)){
  let y=0;
  for(let i=0;i<6;i++){const [a,b]=P[i].map(j=>p[j]);const s=P.findIndex(([u,v])=>u===Math.min(a,b)&&v===Math.max(a,b));y|=(((x>>s)&1)^Number(a>b))<<i;}
  m=Math.min(m,y);
 }
 return m;
}
const R=(x)=>((x>>2)&1)^Number(!!(x&3));
const data=[];
for(let k=0;k<=3;k++){
 let count=0,examples=[];
 for(let base=0;base<64;base++)for(const p of perms([0,1,2])){
   const tab=new Map();let works=true;
   const cls=[];
   for(let x=0;x<8;x++){
     let y=base;for(let i=0;i<3;i++)if((x>>i)&1)y^=F[p[i]];
     const c=canonical(y,k),b=R(x);cls.push([x,c,b]);
     if(tab.has(c)&&tab.get(c)!==b)works=false;
     tab.set(c,b);
   }
   if(works){count++;if(examples.length<3)examples.push({base,p,cls});}
 }
 data.push({k,count,examples});
}


const H=[2,4,16],cf=[0,2,4,6,16,17,17,19];
const roots=new Set();
for(let w=0;w<8;w++){
 const h=H.reduce((a,f,j)=>a^((w>>j&1)?f:0),0);
 ok(canonical(h,1)===cf[w],"fixed path root",w);
 const m=F.reduce((a,f,j)=>a^((w>>j&1)?f:0),0);
 roots.add(canonical(m,1));
}
ok(roots.size===8,"faithful matching root");
ok(data.map(x=>x.count).join()==="0,288,384,384","matching cube counts");
ok(JSON.stringify(dCycle)===JSON.stringify([1,5,10,0]),"non-converse witness");
ok(JSON.stringify([4,8,16,32,64,128,256].map(periodicStrip))===JSON.stringify([[2,2],[2,4],[16,4],[36,8],[91,8],[171,8],[319,8]]),"strips");
const arcs=new Map();
function ins(a,b){ok(!arcs.has(b+">"+a),"tile gluing",a,b);arcs.set(a+">"+b,true);}
for(let t=0;t<64;t++)for(let k=0;k<rows[t+1].length;k++){
 const U=(t,k)=>t+":"+k, v=[U(t+1,k),U(t,k-2),U(t,k-1),U(t,k)];
 const L=rows[t][k-2]||0,C=rows[t][k-1]||0,R=rows[t][k]||0;
 const w=4*L+2*C+R,h=H.reduce((a,f,j)=>a^((w>>j&1)?f:0),0);
 for(let j=0;j<6;j++){const [a,b]=P[j];if(h>>j&1)ins(v[b],v[a]);else ins(v[a],v[b]);}
 ok(Rule(w)===rows[t+1][k],"local gate",t,k);
}
function Rule(w){return (w>>2)^Number(!!(w&3));}
console.log({decodedOrders:100,unmarkedMatchingGauges:data[0].count,gluedTiles:64*66,arcConstraints:arcs.size,dCycle});
~~~
