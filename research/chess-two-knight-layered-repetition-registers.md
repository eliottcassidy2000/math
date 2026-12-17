# Two marked knights multiply the hidden chess history

[Lagrange's every-vertex register](https://github.com/eliottcassidy2000/math/blob/5ae612b81a21301a94741a35cb1ee02df0d3dd63/research/chess-repetition-registers-using-every-backbone-vertex.md) uses one moving pair of mirrored knights. Use a **second mirrored pair** to label two copies of the same register in one real game, not a disjunctive sum. For each of the twenty openings the verified fixtures give at least **2,119,936** live histories at a single board state with fixed counters, castling, en passant and current repetition count. The fixture after **1.Nc3** gives **544,288,900**. Any exact continuation model needs at least **22 extra bits across all starts, and 30 after 1.Nc3**. This is a lower bound, not an optimality or a fortress theorem.

## Write both pages, then read one through a private port

After the first move and its reflected reply, designate one White knight and its mirrored Black knight as writers; the other pair are tags. All other pieces are frozen. A paired step moves the indicated White knight then makes its rank-reflected Black move. Let the writer's backbone be a simple path from H to J, with private leaves (spokes) assigned to vertices other than H. Let T,U be two tag squares. Use the same writer backbone and the same leaves **with either tag**: all the paired writer edges have to be legal in both actual boards.

1. With tag T, walk H→J. At each vertex choose at most three excursions through its assigned leaves, in a fixed named order, with q total excursions. Each excursion writes one visit to its leaf.
2. At J move the tag pair from T to U by one paired step. With tag U walk the same backbone back J→H, independently writing another q excursions. Finish live at H with tag U. There are no excursions at H, so the final position has been visited once. The checker also excludes aliases with the initial board or the position after only White's opening move.

Tag squares are disjoint from all writer sites. The two white knights remain distinguishable from their squares even though they are the same piece type; the same holds for the two black knights. Thus whole positions from different pages do not coalesce. The directional intermediate states during a writer paired step are determined by its ordered edge and page. The special tag transitions have a different unmatched pair and cannot duplicate them. A hub is visited at most four times and a leaf at most three on either page. Hence every preparation is live. All preparations use exactly 4|backbone|+8q plies, including the first two opening plies.

For a leaf on page U, follow a fresh writer path from H to its fresh parent and enter the leaf. For a leaf on page T, start by following another fresh path from H to a **read portal**, change the tag there from U back to T, and follow a fresh path in page T from the portal to the leaf's parent. The read portal and all intermediate writer sites avoid the entire preparation backbone and all leaves. Paths on the two pages can reuse geometric sites without repeating a chess position. After arriving at the selected leaf, shuttle between it and the fresh parent until the history with the larger encoded count draws. The other stays live. The parent is never used more than four times: the larger preparation count is at least one, so after entering the leaf there are at most three extra shuttles. The readout is therefore exact for any differing leaf on either page.

If backbone vertex i has a_i available leaves, the number on one page is
```
R = [z^q] product_(i with a_i>0) Σ_(t=0)^3 binom(a_i+t−1,t) z^t.
```
The two pages carry **R²**, not merely 2R, because a history specifies independently its named leaf counts on both pages. Both counts use the same q to keep all clocks fixed. The slowest distinguishing suffix in these fixtures ends by ply 148, hence before a 75-move draw; optional draws are declined and only the automatic fivefold rule is used ([FIDE Laws 9.2.2 and 9.6](https://handbook.fide.com/chapter/E012023)).

The minimum displayed per-page coefficient is 1456 after a3 (1456² = 2,119,936), and the largest is 23330 after Nc3 (23330² = 544,288,900). This improves the universal history lower bound without making the single-board rank-39 read any less exact for the opening labels. All these pages collapse to a single reported board at the shared endpoint. No numerical optimality is asserted.

## Three structural archive draws

- [Erdős #600 triangle tensor splitting](https://github.com/eliottcassidy2000/math/blob/f1086317fde997cb4539b8457fdf22f08440dd8a/research/erdos600_triangle_parity_kernel_tensor_split_20261214.md): the lesson to test is actual intersections of legal factors rather than multiplying counts blindly. Here every writer move is checked at both tag settings; changing a tag is checked at both named ports.
- [Gray selector recursion and the missing phase](https://github.com/eliottcassidy2000/math/blob/f1086317fde997cb4539b8457fdf22f08440dd8a/05-knowledge/results/gray_selector_recursion_20261018e.md): alternative chart choices must be kept named at a common boundary. A tag page is both a geometric chart and a bit of history address.
- [Ordered many-arm Collatz joins](https://github.com/eliottcassidy2000/math/blob/f1086317fde997cb4539b8457fdf22f08440dd8a/research/collatz-rational-parity-loops-and-ordered-many-arm-first-joins.md): a common endpoint can forget exactly the branch distinction that an earlier or later marked test needs. Here there is a uniform future test for each written leaf address, not just an endpoint reunion.

## Independent finite fixture checker

Run after the definitions through `const first=legal(base,true)` in the [opening audit](https://github.com/eliottcassidy2000/math/blob/41bef8a6f2425be9411f6af31979193173aec640/research/chess-opening-nim-obstruction-and-fortress-mirror-audit.md). The search that found the fixtures was heuristic; this certificate directly checks all labeled edges, disjoint preparation and reserve paths, checked positions, early aliases, and the uniform horizon. The combinatorial counting proof above then applies to every assignment without enumerating hundreds of millions of games.

```js
const fixtures=[["b1a3",{"home":16,"tag":6,"tag1":23,"path":[16,26,36,19,34,40,25],"A":[[],[32,20],[21],[29],[24,17,28],[57],[35]],"portal":42,"portalPath":[16,33,27,42],"reads":[[32,42,[16,33,27,42],[42]],[20,37,[16,33,27,37],[42,27,37]],[21,27,[16,33,27],[42,27]],[29,44,[16,33,27,44],[42,27,44]],[24,18,[16,33,18],[42,27,33,18]],[17,27,[16,33,27],[42,27]],[28,18,[16,33,18],[42,27,33,18]],[57,42,[16,33,27,42],[42]],[35,18,[16,33,18],[42,27,33,18]]],"score":7575,"t":10,"prep":108,"latest":136}],["b1c3",{"home":18,"tag":6,"tag1":21,"path":[18,33,27,17,34,28,22,37],"A":[[],[16],[42],[32],[24,40,19],[38],[39],[31,47]],"portal":44,"portalPath":[18,35,29,44],"reads":[[16,26,[18,35,41,26],[44,29,35,41,26]],[42,25,[18,35,25],[44,29,35,25]],[32,26,[18,35,41,26],[44,29,35,41,26]],[24,41,[18,35,41],[44,29,35,41]],[40,25,[18,35,25],[44,29,35,25]],[19,29,[18,35,29],[44,29]],[38,44,[18,35,29,44],[44]],[39,29,[18,35,29],[44,29]],[31,46,[18,35,29,46],[44,29,46]],[47,30,[18,35,20,30],[44,29,35,20,30]]],"score":23330,"t":10,"prep":112,"latest":142}],["g1f3",{"home":1,"tag":21,"tag1":31,"path":[1,16,33,27,44,34,24],"A":[[],[26],[],[42,37],[29,38],[40,19],[41]],"portal":25,"portalPath":[1,18,35,25],"reads":[[26,20,[1,18,35,20],[25,35,20]],[42,25,[1,18,35,25],[25]],[37,20,[1,18,35,20],[25,35,20]],[29,35,[1,18,35],[25,35]],[38,28,[1,18,28],[25,35,18,28]],[40,25,[1,18,35,25],[25]],[19,25,[1,18,35,25],[25]],[41,35,[1,18,35],[25,35]]],"score":2640,"t":9,"prep":100,"latest":128}],["g1h3",{"home":23,"tag":1,"tag1":16,"path":[23,38,44,27,33,18,35,20],"A":[[],[28,21],[],[17,42],[],[24],[25],[37,26,30]],"portal":34,"portalPath":[23,29,19,34],"reads":[[28,34,[23,29,19,34],[34]],[21,36,[23,29,19,36],[34,19,36]],[17,34,[23,29,19,34],[34]],[42,36,[23,29,19,36],[34,19,36]],[24,34,[23,29,19,34],[34]],[25,19,[23,29,19],[34,19]],[37,31,[23,29,46,31],[34,19,36,46,31]],[26,36,[23,29,19,36],[34,19,36]],[30,36,[23,29,19,36],[34,19,36]]],"score":5321,"t":9,"prep":104,"latest":134}],["a2a3",{"home":6,"tag":1,"tag1":18,"path":[6,23,38,28,34,24,41,35,20],"A":[[],[],[44],[22],[17,19],[],[26],[29],[30]],"portal":46,"portalPath":[6,21,36,46],"reads":[[44,27,[6,21,27],[46,36,21,27]],[22,37,[6,21,27,37],[46,31,37]],[17,27,[6,21,27],[46,36,21,27]],[19,36,[6,21,36],[46,36]],[26,36,[6,21,36],[46,36]],[29,46,[6,21,36,46],[46]],[30,36,[6,21,36],[46,36]]],"score":1456,"t":10,"prep":116,"latest":144}],["a2a4",{"home":1,"tag":6,"tag1":21,"path":[1,16,26,36,46,31,37,27,42],"A":[[],[],[41,20],[19],[29],[],[22],[17,44],[48,25]],"portal":8,"portalPath":[1,18,8],"reads":[[41,35,[1,18,35],[8,18,35]],[20,35,[1,18,35],[8,18,35]],[19,34,[1,18,28,34],[8,18,28,34]],[29,35,[1,18,35],[8,18,35]],[22,28,[1,18,28],[8,18,28]],[17,34,[1,18,28,34],[8,18,28,34]],[44,38,[1,18,28,38],[8,18,28,38]],[48,33,[1,18,33],[8,18,33]],[25,8,[1,18,8],[8]]],"score":9327,"t":10,"prep":116,"latest":142}],["b2b3",{"home":1,"tag":6,"tag1":23,"path":[1,16,33,27,37,31,21,36,19],"A":[[],[26],[],[42,44],[22],[46],[38],[30],[9]],"portal":35,"portalPath":[1,18,35],"reads":[[26,20,[1,18,35,20],[35,20]],[42,25,[1,18,35,25],[35,25]],[44,29,[1,18,35,29],[35,29]],[22,28,[1,18,28],[35,18,28]],[46,29,[1,18,35,29],[35,29]],[38,28,[1,18,28],[35,18,28]],[30,20,[1,18,35,20],[35,20]],[9,24,[1,18,24],[35,18,24]]],"score":5472,"t":11,"prep":124,"latest":148}],["b2b4",{"home":1,"tag":6,"tag1":23,"path":[1,18,28,34,44,38,21,36],"A":[[],[24,35],[22],[17,49],[27],[],[31],[19,42]],"portal":20,"portalPath":[1,16,26,20],"reads":[[24,41,[1,16,26,41],[20,26,41]],[35,20,[1,16,26,20],[20]],[22,37,[1,16,26,20,37],[20,37]],[17,32,[1,16,26,32],[20,26,32]],[49,32,[1,16,26,32],[20,26,32]],[27,37,[1,16,26,20,37],[20,37]],[31,37,[1,16,26,20,37],[20,37]],[19,9,[1,16,26,9],[20,26,9]],[42,32,[1,16,26,32],[20,26,32]]],"score":9495,"t":11,"prep":120,"latest":146}],["c2c3",{"home":6,"tag":1,"tag1":16,"path":[6,23,38,28,34,24,41,35,20],"A":[[],[29],[44],[22],[17,19],[],[26],[],[10,30]],"portal":27,"portalPath":[6,21,27],"reads":[[29,46,[6,21,36,46],[27,21,36,46]],[44,27,[6,21,27],[27]],[22,37,[6,21,27,37],[27,37]],[17,27,[6,21,27],[27]],[19,36,[6,21,36],[27,21,36]],[26,36,[6,21,36],[27,21,36]],[10,27,[6,21,27],[27]],[30,36,[6,21,36],[27,21,36]]],"score":3756,"t":10,"prep":116,"latest":142}],["c2c4",{"home":6,"tag":1,"tag1":16,"path":[6,23,29,39,22,37,20,35,41],"A":[[],[],[19,44,46],[],[28],[],[10,30],[25,18],[]],"portal":33,"portalPath":[6,21,27,33],"reads":[[19,36,[6,21,36],[33,27,42,36]],[44,27,[6,21,27],[33,27]],[46,31,[6,21,31],[33,27,21,31]],[28,38,[6,21,38],[33,27,21,38]],[10,27,[6,21,27],[33,27]],[30,36,[6,21,36],[33,27,42,36]],[25,42,[6,21,27,42],[33,27,42]],[18,33,[6,21,27,33],[33]]],"score":1535,"t":8,"prep":100,"latest":128}],["d2d3",{"home":1,"tag":6,"tag1":23,"path":[1,18,33,27,42,25,35,29],"A":[[],[24],[16],[37],[36],[40],[41,20],[44,46]],"portal":28,"portalPath":[1,11,28],"reads":[[24,34,[1,11,17,34],[28,34]],[16,26,[1,11,26],[28,11,26]],[37,31,[1,11,21,31],[28,11,21,31]],[36,21,[1,11,21],[28,11,21]],[40,34,[1,11,17,34],[28,34]],[41,26,[1,11,26],[28,11,26]],[20,26,[1,11,26],[28,11,26]],[44,38,[1,11,28,38],[28,38]],[46,31,[1,11,21,31],[28,11,21,31]]],"score":13650,"t":11,"prep":120,"latest":146}],["d2d4",{"home":1,"tag":6,"tag1":23,"path":[1,16,26,36,19,29,39,22,28],"A":[[],[],[41],[42,51,46],[25],[44],[],[37],[18]],"portal":21,"portalPath":[1,11,21],"reads":[[41,24,[1,11,17,34,24],[21,11,17,34,24]],[42,32,[1,11,17,32],[21,11,17,32]],[51,34,[1,11,17,34],[21,11,17,34]],[46,31,[1,11,21,31],[21,31]],[25,40,[1,11,17,34,40],[21,11,17,34,40]],[44,38,[1,11,21,38],[21,38]],[37,31,[1,11,21,31],[21,31]],[18,24,[1,11,17,34,24],[21,11,17,34,24]]],"score":2986,"t":10,"prep":116,"latest":144}],["e2e3",{"home":6,"tag":1,"tag1":16,"path":[6,21,36,26,41,35,18,28,38],"A":[[],[31],[42,19,46],[32],[],[52],[33],[34],[23]],"portal":37,"portalPath":[6,12,27,37],"reads":[[31,37,[6,12,27,37],[37]],[42,27,[6,12,27],[37,27]],[19,29,[6,12,29],[37,27,12,29]],[46,29,[6,12,29],[37,27,12,29]],[32,17,[6,12,27,17],[37,27,17]],[52,37,[6,12,27,37],[37]],[33,27,[6,12,27],[37,27]],[34,17,[6,12,27,17],[37,27,17]],[23,29,[6,12,29],[37,27,12,29]]],"score":10122,"t":10,"prep":116,"latest":144}],["e2e4",{"home":6,"tag":1,"tag1":16,"path":[6,21,31,37,27,17,34,19],"A":[[],[38],[46],[20,52],[33],[],[44,24],[25]],"portal":18,"portalPath":[6,12,18],"reads":[[38,23,[6,12,29,23],[18,35,29,23]],[46,29,[6,12,29],[18,35,29]],[20,35,[6,12,18,35],[18,35]],[52,35,[6,12,18,35],[18,35]],[33,18,[6,12,18],[18]],[44,29,[6,12,29],[18,35,29]],[24,18,[6,12,18],[18]],[25,35,[6,12,18,35],[18,35]]],"score":3756,"t":10,"prep":112,"latest":138}],["f2f3",{"home":1,"tag":6,"tag1":23,"path":[1,16,33,27,42,25,19,36,53],"A":[[],[26],[],[17,44,37],[],[40],[13],[30,46],[38]],"portal":41,"portalPath":[1,18,24,41],"reads":[[26,41,[1,18,24,41],[41]],[17,34,[1,18,24,34],[41,24,34]],[44,29,[1,18,35,29],[41,35,29]],[37,20,[1,18,35,20],[41,35,20]],[40,34,[1,18,24,34],[41,24,34]],[13,28,[1,18,28],[41,24,18,28]],[30,20,[1,18,35,20],[41,35,20]],[46,29,[1,18,35,29],[41,35,29]],[38,28,[1,18,28],[41,24,18,28]]],"score":7575,"t":10,"prep":116,"latest":144}],["f2f4",{"home":1,"tag":6,"tag1":23,"path":[1,16,33,27,42,32,26,36],"A":[[],[],[],[44,21],[25],[17],[41,20],[19,53,30]],"portal":18,"portalPath":[1,18],"reads":[[44,38,[1,18,28,38],[18,28,38]],[21,38,[1,18,28,38],[18,28,38]],[25,35,[1,18,35],[18,35]],[17,34,[1,18,24,34],[18,24,34]],[41,35,[1,18,35],[18,35]],[20,35,[1,18,35],[18,35]],[19,13,[1,18,28,13],[18,28,13]],[53,38,[1,18,28,38],[18,28,38]],[30,13,[1,18,28,13],[18,28,13]]],"score":5321,"t":9,"prep":104,"latest":126}],["g2g3",{"home":6,"tag":1,"tag1":16,"path":[6,23,29,35,18,24,41,26,20],"A":[[],[],[19,14],[25],[33,28],[34],[],[32],[37,30]],"portal":31,"portalPath":[6,21,31],"reads":[[19,36,[6,21,36],[31,21,36]],[14,31,[6,21,31],[31]],[25,42,[6,21,27,42],[31,21,27,42]],[33,27,[6,21,27],[31,21,27]],[28,38,[6,21,38],[31,21,38]],[34,44,[6,21,27,44],[31,21,27,44]],[32,42,[6,21,27,42],[31,21,27,42]],[37,31,[6,21,31],[31]],[30,36,[6,21,36],[31,21,36]]],"score":9327,"t":10,"prep":116,"latest":142}],["g2g4",{"home":6,"tag":1,"tag1":16,"path":[6,23,29,35,18,28,34,24,41],"A":[[],[],[44,14,46],[20],[33],[22],[19,17],[],[26]],"portal":36,"portalPath":[6,21,36],"reads":[[44,27,[6,21,27],[36,21,27]],[14,31,[6,21,31],[36,21,31]],[46,36,[6,21,36],[36]],[20,37,[6,21,27,37],[36,21,27,37]],[33,27,[6,21,27],[36,21,27]],[22,37,[6,21,27,37],[36,21,27,37]],[19,36,[6,21,36],[36]],[17,27,[6,21,27],[36,21,27]],[26,36,[6,21,36],[36]]],"score":7575,"t":10,"prep":116,"latest":142}],["h2h3",{"home":1,"tag":6,"tag1":21,"path":[1,18,28,22,39,29,35,20],"A":[[],[24],[34,38],[37],[],[19,46],[25],[30]],"portal":42,"portalPath":[1,16,33,27,42],"reads":[[24,41,[1,16,26,41],[42,32,26,41]],[34,44,[1,16,33,27,44],[42,27,44]],[38,44,[1,16,33,27,44],[42,27,44]],[37,27,[1,16,33,27],[42,27]],[19,36,[1,16,26,36],[42,36]],[46,36,[1,16,26,36],[42,36]],[25,42,[1,16,33,27,42],[42]],[30,36,[1,16,26,36],[42,36]]],"score":3756,"t":10,"prep":112,"latest":142}],["h2h4",{"home":1,"tag":6,"tag1":23,"path":[1,16,33,27,42,36,46],"A":[[],[26],[],[17,44,37],[25],[21,19,30],[29]],"portal":28,"portalPath":[1,18,28],"reads":[[26,20,[1,18,35,20],[28,18,35,20]],[17,34,[1,18,24,34],[28,34]],[44,38,[1,18,28,38],[28,38]],[37,22,[1,18,28,22],[28,22]],[25,35,[1,18,35],[28,18,35]],[21,38,[1,18,28,38],[28,38]],[19,34,[1,18,24,34],[28,34]],[30,20,[1,18,35,20],[28,18,35,20]],[29,35,[1,18,35],[28,18,35]]],"score":4297,"t":9,"prep":100,"latest":126}]];
const sameBoard=(A,B)=>A.join("")===B.join("");
function comb(n,k){let x=1;for(let a=1;a<=k;a++)x=x*(n-a+1)/a;return x;}
let lo=Infinity,hi=0,limit=0,count=0;
for(const [name,f] of fixtures){
 const opening=first.find(m=>lab(m)===name), firstBoard=ap(base,opening), mirror=ref(opening);
 if(!legal(firstBoard,false).some(m=>lab(m)===lab(mirror)))throw Error("illegal mirrored opening");
 const S=ap(firstBoard,mirror), sta=S.slice(),A=f.home,T=f.tag,U=f.tag1;
 for(const x of [A,T]){if(sta[x]!=="N"||sta[x^56]!=="n")throw Error("knight assignment");sta[x]=sta[x^56]=".";}
 function board(a,t){
  if(new Set([a,a^56,t,t^56]).size!==4||[a,a^56,t,t^56].some(x=>sta[x]!=="."))throw Error("occupied port");
  const b=sta.slice();b[a]=b[t]="N";b[a^56]=b[t^56]="n";
  if(sameBoard(b,base))throw Error("initial-position alias");
  if([true,false].some(W=>pseudo(b,W,true).some(([_,q])=>b[q]===(W?"k":"K"))))throw Error("checked paired board");
  return b;
 }
 function pair(b,m,want){
  if(b[m[1]]!=="."||!legal(b,true).some(v=>lab(m)===lab(v)))throw Error("white edge "+lab(m));
  const x=ap(b,m),R=ref(m);
  if(sameBoard(x,firstBoard)||x[R[1]]!=="."||!legal(x,false).some(v=>lab(R)===lab(v)))throw Error("black edge "+lab(R));
  if(!sameBoard(ap(x,R),want))throw Error("wrong product endpoint");
 }
 function walk(P){
  if(new Set(P).size!==P.length)throw Error("path repeats");
  for(let i=1;i<P.length;i++)for(const t of [T,U]){
   const a=P[i-1],b=P[i],x=board(a,t),y=board(b,t);
   pair(x,[a,b],y);pair(y,[b,a],x);
  }
 }
 function hop(a){
  const x=board(a,T),y=board(a,U);
  pair(x,[T,U],y);pair(y,[U,T],x);
 }
 const P=f.path,H=P.at(-1),L=f.A,leaves=L.flat();
 if(P[0]!==A||L.length!==P.length||L[0].length||new Set([...P,...leaves]).size!==P.length+leaves.length)throw Error("backbone");
 if(!sameBoard(board(A,T),S))throw Error("initial frozen pieces");
 walk(P);hop(H);hop(f.portal);
 for(let i=0;i<P.length;i++)for(const l of L[i])walk([P[i],l]);
 const used=new Set([...P,...leaves]),seen=new Set();
 for(const [l,n,R,Q] of f.reads){
   if(!leaves.includes(l)||seen.has(l)||R[0]!==A||R.length<2||R.at(-1)!==n||Q[0]!==f.portal||Q.at(-1)!==n||
      R.slice(1).some(x=>used.has(x))||Q.some(x=>used.has(x)))throw Error("blocked reserve route");
   seen.add(l);walk(R);walk(Q);walk([n,l]);
 }
 if(seen.size!==leaves.length||f.portalPath[0]!==A||f.portalPath.at(-1)!==f.portal||
    f.portalPath.slice(1).some(x=>used.has(x)))throw Error("portal");
 walk(f.portalPath);
 let v=[1];
 for(const leaves of L)if(leaves.length){
  let w=Array(v.length+3).fill(0);
  for(let i=0;i<v.length;i++)for(let j=0;j<4;j++)w[i+j]+=v[i]*comb(leaves.length+j-1,j);
  v=w;
 }
 const q=f.t,Hcount=v[q],prep=4*P.length+8*q;
 const radius=Math.max(...f.reads.map(([l,n,R,Q])=>Math.max(R.length-1,f.portalPath.length+Q.length-1)));
 const max=prep+2*radius+14;
 if(Hcount!==f.score||prep!==f.prep||max!==f.latest||max>=150)throw Error("count or clock");
 lo=Math.min(lo,Hcount**2);hi=Math.max(hi,Hcount**2);limit=Math.max(limit,max);count++;
}
if(count!==20||lo!==2119936||hi!==544288900||limit!==148)throw Error([count,lo,hi,limit]);
console.log({count,lo,hi,limit});

```
