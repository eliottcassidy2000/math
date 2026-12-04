# 23, 133 and 161: exact ancestry and a switch square with constant mixed response

The [Report-and-Run follow-up](../report_run_tournament_cut_20261204/README.md) belongs with the earlier [Clifford Hamiltonian-height discussion](../clifford_tournament_codec_height_obstruction_20261204/README.md), which already had the PDF. The transferable idea is to report once from a correct state, then reuse the results. Here that gives the directed-cut table for every possible apex. The new results below distinguish a path total, an actual induced extension, and a switch on one fixed host.

## 1. What the earlier 23 and 133 work established

* The [first small-height census](../forbidden_H_23.out) finds 23 at six sites, not five. Its companion [mod-seven moat census](../mod7_moat_n7.out) puts 133 on seven sites but not 63 or 161 at that order. These latter are finite-order misses, unlike the universal holes 7 and 21.
* The [Golay/chain work](../chanpak_h23_golay_chains_20261124/README.md) has two inequivalent physical addresses for a 23 seed. On the core (26,52,57,50,32,1), enlarging sites 2 and 4 into separate transitive chains yields the exact law 2^(a+b+2)+3·2^a+2^b−1, or 4H+7=(2^(a+2)+1)(2^(b+2)+3), with a sharp dyadic inverse. Golay contact restrictions are a different construction on protected ports; they do not give surjectivity for heights.
* The [two-center 23/19/133 square](../two_centers_23_133_seven_rail_20261203/README.md) gives corners (1,23,19,133), so the two-apex **vertex** interaction is +92. The cycle-pack account is 30 single cycles through both apices and 8 disjoint odd-cycle pairs: 2·30+4·8=92. Here 133 is both one addition over 23 and seven times the other corner, 19. Those are different statements. The old 19→133 witness fails to keep ratio 7 under any single surviving port inflation, but a different two-apex word gives the infinite rail 37·2^k+33 → 7(37·2^k+33), plus the separate 65·2^k+9 rail in the associated work.
* [Earlier induced ancestry](../../../session194/induced-ancestry/ANCESTRY.md) has a different 13→43→133 route and rules out 13→41→127. The [marked Moore height study](../moore_three_heights_single_mark_host_20261203/README.md) supplies distinct large exact heights where the same first and last totals can hide quite different intermediate behavior. That is the reason to keep the switch square, not just a scalar difference.
* On the arithmetic/symmetry side, [Moonshine vertex 23](../moonshine_vertex_23.out) studies the prime 23 and the 24-coordinate boundary, while [the E7 audit](../seven_gating_e7_ocf_lrc_kps.out) gives 133=7+2·63, Cartan dimension plus roots, and contrasts 21 bivectors with the separate 56-dimensional representation. The recent Clifford model gives 7+21+35=63 at its own algebraic level. None of these numerical coincidences supplies an induced tournament map.

## 2. Finite exact transition map

At six vertices there are **four** unlabelled 23 classes, represented by
```
(14,60,56,48,33,1)   (6,60,56,49,33,1)
(26,52,57,50,32,1)   (18,36,57,51,34,1)
```
Each is seen in 23 distinct fixed Hamiltonian frames; their union gives the inherited 92. At seven vertices the 133 boards give six classes and 798 fixed frames. Run the cut oracle once per isomorphism class, then enumerate attachments. Across the four 23 classes, one added vertex gives 46 distinct heights, maximum 151. None hits 161. The inherited 46 *fixed-frame instances* that hit 133 correspond to only two class representatives and one labelled outset in each. The number 46 for the height union is a different equinumerosity. Across the six minimal 133 classes, a single addition gives 147 distinct heights, max 661; no 931.

Two actual additions suffice in both cases. With the first six-vertex core above:
```
23 → 39 → 161
append apex with outgoing mask 32, then one with outgoing mask 56
upper rows (206,252,248,112,97,1,160,56)

23 → 133 → 459 → 931
append apices with outgoing masks 22,44,253
upper rows (206,444,56,112,161,65,150,44,253)
```
Every step retains the old arcs. Thus the previously separate 23→133 square can sit in an actual increasing ancestry ending at 7·133. In the minimum-size order-six seed representatives there are 60 labelled two-insertion sequences to 161. The two-step search over the six order-seven 133 representatives finds 28 labelled sequences to 931; four continue the particular 23→133 edge after accounting for representative frames and converse, with intermediates 267 or 459. These are sequences relative to fixed labelled representatives, not unlabelled host counts.

A limited negative result: over the 60 minimum-size sequences 23→161, duplicating any one of the original six sites into a two-site transitive chain preserves the ratio 7 in none of 360 tests. Duplicating any pair of original sites simultaneously preserves it in none of 900 tests. This certifies failure at the very first growth step for these two uniform grammars; it does not forbid unequal or adaptive growth.

## 3. The single-apex 23→161 classification at all orders

It can be done with only one new vertex, but not starting on six or seven vertices. The smallest lower/upper orders are **8 and 9**. Start with the first 23 core and add two terminal transitive singleton components. They do not change 23. Add an apex beating precisely old sites 4 and 6, outgoing mask 80. The nine-vertex rows (462,508,504,496,225,449,128,256,80) have exactly 161 paths.

To certify all orders, use [Busch's sharp strong-tournament bound](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf/). Together with the global gap at 7 and ordered-component multiplication, both 23 and 161 must have exactly one nontrivial strong component. The 23 component has order six, and the strong 161 component has order at most ten (the sharp order-eleven lower bound is 225). Remove singleton components outside this upper component: the lower 23 survives inside because deleting the new vertex must leave some 23 component and outside this upper component there were only singleton components. In the trimmed lower board at most three singleton sites remain. They lie before or after the six-core in the strong-component order. Hence the exhaustive search comprises 4·(1+2+3+4)=40 old orders/cores and their apex outsets. There are exactly two strong hits, on nine vertices: the displayed one and its converse. All general one-apex solutions reduce to those after compatible singleton removal. Keeping the same shell search at 133 gives trimmed strong one-apex hits of orders seven, eight, and nine, not ten.

## 4. Two contacts, all widths, mixed response exactly −18

Grow the padding in the nine-vertex solution to two successive transitive blocks of positive widths r,s, retaining the same old 23 core. The new apex beats the first padding block and loses to the second. Independently choose its two old contacts at sites 4 and 5, with bits 16 and 32. Put X=2^r, Y=2^s, P=(X−1)(Y−1). The complete four-corner table is
```
beats neither    : 23P + 46
beats only site 4: 56P + 33Y + 39
beats only site 5: 47P + 24Y + 38
beats both       : 80P + 57Y + 13
```
Reason: any spanning word splits the transitive part into the portion before and after the apex, with each block increasing inside each portion. Each positive-width block contributes either 1 (one portion occupied) or 2^width−2 (both occupied) for a given placement of the fixed core. Thus each corner is affine separately in X,Y. The four exact evaluations r,s∈{1,2} determine it; the replay does those and all widths through three independently.

The two mixed coefficients and the Y coefficient cancel. The resulting mixed **arc** response is **−18 for every r,s**, unlike the inherited +92 mixed **vertex** response on the 23/19 square. At r=s=1 the corners are (69,161,133,207). The same two assigned arcs join 133 to 161, but neither order is monotone: one route goes through 69, the other through 207. This persists for all widths. Indeed the neither count is below both single-contact counts, and the both count is above both when X,Y≥2 and P≥1. On s=1, the single-site-4 rail has upper count 7(2^(r+3)+7), including 7·23 and 7·71. More generally that corner is divisible by seven iff s≡1 mod3. The rail's **induced lower core stays at 23**; it does not realize p→7p for every p on the rail, nor does it prove infinitely many primes of the displayed form. In fact none of the four 23 cores can grow the proposed lower 2^(r+3)+7 from width one to two by a single transitive site cloning: all 24 possibilities miss 39 at width two. This isolates the absolute starting-height problem rather than treating the septuple as its solution.

## Replay

These are exact small subset-DP checks, using integer-valued JS Numbers within the safe range. The padding and switch evaluations use the same independently verified recurrence; all counts referenced here are small.
```js
console.log((()=>{
function dp(A, reverse=true){
 const n=A.length,N=1<<n,L=N-1,a=new Float64Array(n*N),b=new Float64Array(n*N),F=Array.from({length:n},()=>Array(n).fill(0));let H=0;
 for(let u=0;u<n;u++){a[n*(1<<u)+u]=1;b[n*L+u]=1;}
 for(let S=1;S<L;S++)for(let u=0;u<n;u++)if((S>>u&1)&&a[n*S+u])
  for(let v=0;v<n;v++)if(!(S>>v&1)&&A[u][v])a[n*(S|1<<v)+v]+=a[n*S+u];
 for(let u=0;u<n;u++)H+=a[n*L+u];
 if(reverse)for(let S=L-1;S>=1;S--)for(let u=0;u<n;u++)if(S>>u&1)
  for(let v=0;v<n;v++)if(!(S>>v&1)){
   const q=b[n*(S|1<<v)+v];if(A[u][v])b[n*S+u]+=q;
   F[u][v]+=a[n*S+u]*q;
  }
 return {H,F};
}
function ms(rows){return rows.map(x=>rows.map((_,i)=>x>>i&1));}
function extend(A,x){const n=A.length;return [...A.map((row,i)=>[...row,1-(x>>i&1)]),[...A.map((_,i)=>x>>i&1),0]];}
function cut(A,F,x){let q=0;for(let i=0;i<A.length;i++)if(x>>i&1)for(let j=0;j<A.length;j++)if(!(x>>j&1)&&A[i][j])q+=F[i][j]+F[j][i];return q;}
function census(){
 const n=6,edges=[];for(let u=0;u<n;u++)for(let v=u+2;v<n;v++)edges.push([u,v]);
 let flips=0, ext=0;
 for(let c=0;c<1<<edges.length;c++){
  let A=Array.from({length:n},(_,u)=>Array.from({length:n},(_,v)=>+(u<v)));
  for(let j=0;j<edges.length;j++)if(c>>j&1){let [u,v]=edges[j];A[u][v]=0;A[v][u]=1;}
  const {H,F}=dp(A);
  for(let u=0;u<n;u++)for(let v=0;v<n;v++)if(A[u][v]){
   A[u][v]=0;A[v][u]=1;if(dp(A,false).H!==H+F[v][u]-F[u][v])throw Error("flip");A[u][v]=1;A[v][u]=0;flips++;
  }
  for(let x=0;x<1<<n;x++){if(dp(extend(A,x),false).H!==H+cut(A,F,x))throw Error("cut");ext++;}
 }
 return {flips,ext};
}

function from(n,c){const a=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i<j)));for(let i=0,k=0;i<n;i++)for(let j=i+2;j<n;j++,k++)if(c>>k&1)a[i][j]=0,a[j][i]=1;return a;}
function canon(A){const n=A.length;let u=Infinity;function go(p,S,x){if(p.length===n){u=Math.min(u,x);return;}for(let v=0;v<n;v++)if(!(S>>v&1)){let r=x,k=p.length*(p.length-1)/2;for(let i=0;i<p.length;i++)if(A[p[i]][v])r|=1<<(k+i);go([...p,v],S|1<<v,r);}}go([],0,0);return u;}
function rows(A){return A.map(r=>r.reduce((m,x,i)=>m|(x<<i),0));}
function collect(n,H){let K=new Map(),frames=0;for(let k=0;k<1<<((n-1)*(n-2)/2);k++){const A=from(n,k);if(dp(A,false).H!==H)continue;frames++;const h=canon(A);if(!K.has(h))K.set(h,[A,0,k]);K.get(h)[1]++;}return {K,frames};}
function next(A){let {H,F}=dp(A), C=Array.from({length:1<<A.length},(_,i)=>H+cut(A,F,i));return C;}
const old=collect(6,23),top=collect(7,133);
let a23=[],a133=[], two23=[],two133=[],s23=new Set,s133=new Set,npre={};
for(let [k,[A,f,m]] of old.K){
 let C=next(A),nc=new Set(C);for(let u of C)s23.add(u);a23.push({k,f,m,rows:rows(A),max:Math.max(...C),distinct:nc.size,h133:C.flatMap((h,x)=>h===133?[x]:[]),h161:C.includes(161)});
 for(let x=0;x<C.length;x++){let B=extend(A,x),D=next(B);for(let y=0;y<D.length;y++)if(D[y]===161)two23.push([k,x,y,C[x],rows(extend(B,y))]);}
}
for(let [k,[A,f,m]] of top.K){
 let C=next(A),nc=new Set(C);for(let u of C)s133.add(u);a133.push({k,f,m,rows:rows(A),max:Math.max(...C),distinct:nc.size,h931:C.flatMap((h,x)=>h===931?[x]:[])});
 if(!C.includes(931))for(let x=0;x<C.length;x++){let B=extend(A,x),D=next(B);for(let y=0;y<D.length;y++)if(D[y]===931)two133.push([k,x,y,C[x],rows(extend(B,y))]);}
}
return ({f23:old.frames,f133:top.frames,a23,a133,s23:[...s23].sort((a,b)=>a-b),s133:s133.size,two23:two23.length,x23:two23.slice(0,10),two133:two133.length,x133:two133.slice(0,3)})
})());
console.log((()=>{
function dp(A, reverse=true){
 const n=A.length,N=1<<n,L=N-1,a=new Float64Array(n*N),b=new Float64Array(n*N),F=Array.from({length:n},()=>Array(n).fill(0));let H=0;
 for(let u=0;u<n;u++){a[n*(1<<u)+u]=1;b[n*L+u]=1;}
 for(let S=1;S<L;S++)for(let u=0;u<n;u++)if((S>>u&1)&&a[n*S+u])
  for(let v=0;v<n;v++)if(!(S>>v&1)&&A[u][v])a[n*(S|1<<v)+v]+=a[n*S+u];
 for(let u=0;u<n;u++)H+=a[n*L+u];
 if(reverse)for(let S=L-1;S>=1;S--)for(let u=0;u<n;u++)if(S>>u&1)
  for(let v=0;v<n;v++)if(!(S>>v&1)){
   const q=b[n*(S|1<<v)+v];if(A[u][v])b[n*S+u]+=q;
   F[u][v]+=a[n*S+u]*q;
  }
 return {H,F};
}
function ms(rows){return rows.map(x=>rows.map((_,i)=>x>>i&1));}
function extend(A,x){const n=A.length;return [...A.map((row,i)=>[...row,1-(x>>i&1)]),[...A.map((_,i)=>x>>i&1),0]];}
function cut(A,F,x){let q=0;for(let i=0;i<A.length;i++)if(x>>i&1)for(let j=0;j<A.length;j++)if(!(x>>j&1)&&A[i][j])q+=F[i][j]+F[j][i];return q;}
function census(){
 const n=6,edges=[];for(let u=0;u<n;u++)for(let v=u+2;v<n;v++)edges.push([u,v]);
 let flips=0, ext=0;
 for(let c=0;c<1<<edges.length;c++){
  let A=Array.from({length:n},(_,u)=>Array.from({length:n},(_,v)=>+(u<v)));
  for(let j=0;j<edges.length;j++)if(c>>j&1){let [u,v]=edges[j];A[u][v]=0;A[v][u]=1;}
  const {H,F}=dp(A);
  for(let u=0;u<n;u++)for(let v=0;v<n;v++)if(A[u][v]){
   A[u][v]=0;A[v][u]=1;if(dp(A,false).H!==H+F[v][u]-F[u][v])throw Error("flip");A[u][v]=1;A[v][u]=0;flips++;
  }
  for(let x=0;x<1<<n;x++){if(dp(extend(A,x),false).H!==H+cut(A,F,x))throw Error("cut");ext++;}
 }
 return {flips,ext};
}

function from(n,c){const a=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i<j)));for(let i=0,k=0;i<n;i++)for(let j=i+2;j<n;j++,k++)if(c>>k&1)a[i][j]=0,a[j][i]=1;return a;}
function canon(A){const n=A.length;let u=Infinity;function go(p,S,x){if(p.length===n){u=Math.min(u,x);return;}for(let v=0;v<n;v++)if(!(S>>v&1)){let r=x,k=p.length*(p.length-1)/2;for(let i=0;i<p.length;i++)if(A[p[i]][v])r|=1<<(k+i);go([...p,v],S|1<<v,r);}}go([],0,0);return u;}
function rows(A){return A.map(r=>r.reduce((m,x,i)=>m|(x<<i),0));}
function collect(n,H){let K=new Map(),frames=0;for(let k=0;k<1<<((n-1)*(n-2)/2);k++){const A=from(n,k);if(dp(A,false).H!==H)continue;frames++;const h=canon(A);if(!K.has(h))K.set(h,[A,0,k]);K.get(h)[1]++;}return {K,frames};}
function next(A){let {H,F}=dp(A), C=Array.from({length:1<<A.length},(_,i)=>H+cut(A,F,i));return C;}

function pad(A,p,q){const n=A.length;return Array.from({length:p+n+q},(_,i)=>Array.from({length:p+n+q},(_,j)=>i>=p&&i<p+n&&j>=p&&j<p+n?A[i-p][j-p]:+(i<j)));}
function connected(A){const n=A.length;return [0,1].every(f=>{let S=1;for(let i=0;i<n;i++)for(let u=0;u<n;u++)if(S>>u&1)for(let v=0;v<n;v++)if(f?A[v][u]:A[u][v])S|=1<<v;return S===(1<<n)-1;});}
const old=collect(6,23), candidates=[], paths=[];
for(let [k,[A]] of old.K) {
 for(let t=0;t<=3;t++)for(let p=0;p<=t;p++){let B=pad(A,p,t-p);const C=next(B);
  let hits=C.flatMap((h,i)=>h===161?[i]:[]),strong=hits.filter(i=>connected(extend(B,i)));
  candidates.push([k,t,p,hits.length,strong.length,strong[0]??null,strong.length?rows(extend(B,strong[0])):null]);
 }
 for(let [x,h] of next(A).entries())if(h===133){
  const B=extend(A,x), C=next(B);for(let [y,j] of C.entries()){const D=extend(B,y);for(let [z,jj] of next(D).entries())if(jj===931)paths.push([k,x,y,z,j,rows(extend(D,z))]);}
 }
}
return ({positive:candidates.filter(r=>r[3]||r[4]),tests:candidates.length,nested:paths.length,w:paths.slice(0,4)})
})());
console.log((()=>{
function dp(A, reverse=true){
 const n=A.length,N=1<<n,L=N-1,a=new Float64Array(n*N),b=new Float64Array(n*N),F=Array.from({length:n},()=>Array(n).fill(0));let H=0;
 for(let u=0;u<n;u++){a[n*(1<<u)+u]=1;b[n*L+u]=1;}
 for(let S=1;S<L;S++)for(let u=0;u<n;u++)if((S>>u&1)&&a[n*S+u])
  for(let v=0;v<n;v++)if(!(S>>v&1)&&A[u][v])a[n*(S|1<<v)+v]+=a[n*S+u];
 for(let u=0;u<n;u++)H+=a[n*L+u];
 if(reverse)for(let S=L-1;S>=1;S--)for(let u=0;u<n;u++)if(S>>u&1)
  for(let v=0;v<n;v++)if(!(S>>v&1)){
   const q=b[n*(S|1<<v)+v];if(A[u][v])b[n*S+u]+=q;
   F[u][v]+=a[n*S+u]*q;
  }
 return {H,F};
}
function ms(rows){return rows.map(x=>rows.map((_,i)=>x>>i&1));}
function extend(A,x){const n=A.length;return [...A.map((row,i)=>[...row,1-(x>>i&1)]),[...A.map((_,i)=>x>>i&1),0]];}
function cut(A,F,x){let q=0;for(let i=0;i<A.length;i++)if(x>>i&1)for(let j=0;j<A.length;j++)if(!(x>>j&1)&&A[i][j])q+=F[i][j]+F[j][i];return q;}
function census(){
 const n=6,edges=[];for(let u=0;u<n;u++)for(let v=u+2;v<n;v++)edges.push([u,v]);
 let flips=0, ext=0;
 for(let c=0;c<1<<edges.length;c++){
  let A=Array.from({length:n},(_,u)=>Array.from({length:n},(_,v)=>+(u<v)));
  for(let j=0;j<edges.length;j++)if(c>>j&1){let [u,v]=edges[j];A[u][v]=0;A[v][u]=1;}
  const {H,F}=dp(A);
  for(let u=0;u<n;u++)for(let v=0;v<n;v++)if(A[u][v]){
   A[u][v]=0;A[v][u]=1;if(dp(A,false).H!==H+F[v][u]-F[u][v])throw Error("flip");A[u][v]=1;A[v][u]=0;flips++;
  }
  for(let x=0;x<1<<n;x++){if(dp(extend(A,x),false).H!==H+cut(A,F,x))throw Error("cut");ext++;}
 }
 return {flips,ext};
}

function from(n,c){const a=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i<j)));for(let i=0,k=0;i<n;i++)for(let j=i+2;j<n;j++,k++)if(c>>k&1)a[i][j]=0,a[j][i]=1;return a;}
function canon(A){const n=A.length;let u=Infinity;function go(p,S,x){if(p.length===n){u=Math.min(u,x);return;}for(let v=0;v<n;v++)if(!(S>>v&1)){let r=x,k=p.length*(p.length-1)/2;for(let i=0;i<p.length;i++)if(A[p[i]][v])r|=1<<(k+i);go([...p,v],S|1<<v,r);}}go([],0,0);return u;}
function rows(A){return A.map(r=>r.reduce((m,x,i)=>m|(x<<i),0));}
function collect(n,H){let K=new Map(),frames=0;for(let k=0;k<1<<((n-1)*(n-2)/2);k++){const A=from(n,k);if(dp(A,false).H!==H)continue;frames++;const h=canon(A);if(!K.has(h))K.set(h,[A,0,k]);K.get(h)[1]++;}return {K,frames};}
function next(A){let {H,F}=dp(A), C=Array.from({length:1<<A.length},(_,i)=>H+cut(A,F,i));return C;}

function inflate(A,p,k){const V=Array.from({length:A.length},(_,i)=>Array(i===p?k:1).fill(i)).flat();return V.map((i,u)=>V.map((j,v)=>i===j?+(u<v):A[i][j]));}
function profiles(L,U,t=4){const ans=[];for(let p=0;p<L.length;p++){const g=[];for(let k=1;k<=t;k++)g.push(dp(inflate(U,p,k),false).H-7*dp(inflate(L,p,k),false).H);ans.push(g);}return ans;}
const old=collect(6,23), found=[], b23=[], bn=[], multip=[];
for(let [id,[A]] of old.K)for(let [x,h] of next(A).entries()){
 const B=extend(A,x);
 for(let [y,h2] of next(B).entries()){
  const C=extend(B,y);
  if(h2===161){for(let p=0;p<A.length;p++)for(let q=p+1;q<A.length;q++){function P(T,k){return inflate(inflate(T,q,k),p,k);}const low=dp(P(A,2),false).H,up=dp(P(C,2),false).H;if(up===7*low){let d=[];for(let j=1;j<=5;j++)d.push(dp(P(C,j),false).H-7*dp(P(A,j),false).H);multip.push([id,x,y,p,q,low,d]);}}const g=profiles(A,C);b23.push([id,x,y,g]);for(let i=0;i<g.length;i++)if(g[i].every(x=>x===0))found.push([id,x,y,i,rows(C)]);}
  if(h===133)for(let [z,h3] of next(C).entries())if(h3===931){let g=profiles(B,extend(C,z),5);bn.push([id,x,y,z,g]);}
 }
}
return ({multip,found,count:b23.length,surviveW2:b23.reduce((k,e)=>k+e[3].filter(g=>g[1]===0).length,0),nested:bn.map(([i,x,y,z,g])=>[i,x,y,z,g.filter(w=>w[1]===0)])})
})());
console.log((()=>{
function dp(A, reverse=true){
 const n=A.length,N=1<<n,L=N-1,a=new Float64Array(n*N),b=new Float64Array(n*N),F=Array.from({length:n},()=>Array(n).fill(0));let H=0;
 for(let u=0;u<n;u++){a[n*(1<<u)+u]=1;b[n*L+u]=1;}
 for(let S=1;S<L;S++)for(let u=0;u<n;u++)if((S>>u&1)&&a[n*S+u])
  for(let v=0;v<n;v++)if(!(S>>v&1)&&A[u][v])a[n*(S|1<<v)+v]+=a[n*S+u];
 for(let u=0;u<n;u++)H+=a[n*L+u];
 if(reverse)for(let S=L-1;S>=1;S--)for(let u=0;u<n;u++)if(S>>u&1)
  for(let v=0;v<n;v++)if(!(S>>v&1)){
   const q=b[n*(S|1<<v)+v];if(A[u][v])b[n*S+u]+=q;
   F[u][v]+=a[n*S+u]*q;
  }
 return {H,F};
}
function ms(rows){return rows.map(x=>rows.map((_,i)=>x>>i&1));}
function extend(A,x){const n=A.length;return [...A.map((row,i)=>[...row,1-(x>>i&1)]),[...A.map((_,i)=>x>>i&1),0]];}
function cut(A,F,x){let q=0;for(let i=0;i<A.length;i++)if(x>>i&1)for(let j=0;j<A.length;j++)if(!(x>>j&1)&&A[i][j])q+=F[i][j]+F[j][i];return q;}
function census(){
 const n=6,edges=[];for(let u=0;u<n;u++)for(let v=u+2;v<n;v++)edges.push([u,v]);
 let flips=0, ext=0;
 for(let c=0;c<1<<edges.length;c++){
  let A=Array.from({length:n},(_,u)=>Array.from({length:n},(_,v)=>+(u<v)));
  for(let j=0;j<edges.length;j++)if(c>>j&1){let [u,v]=edges[j];A[u][v]=0;A[v][u]=1;}
  const {H,F}=dp(A);
  for(let u=0;u<n;u++)for(let v=0;v<n;v++)if(A[u][v]){
   A[u][v]=0;A[v][u]=1;if(dp(A,false).H!==H+F[v][u]-F[u][v])throw Error("flip");A[u][v]=1;A[v][u]=0;flips++;
  }
  for(let x=0;x<1<<n;x++){if(dp(extend(A,x),false).H!==H+cut(A,F,x))throw Error("cut");ext++;}
 }
 return {flips,ext};
}

function from(n,c){const a=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i<j)));for(let i=0,k=0;i<n;i++)for(let j=i+2;j<n;j++,k++)if(c>>k&1)a[i][j]=0,a[j][i]=1;return a;}
function canon(A){const n=A.length;let u=Infinity;function go(p,S,x){if(p.length===n){u=Math.min(u,x);return;}for(let v=0;v<n;v++)if(!(S>>v&1)){let r=x,k=p.length*(p.length-1)/2;for(let i=0;i<p.length;i++)if(A[p[i]][v])r|=1<<(k+i);go([...p,v],S|1<<v,r);}}go([],0,0);return u;}
function rows(A){return A.map(r=>r.reduce((m,x,i)=>m|(x<<i),0));}
function collect(n,H){let K=new Map(),frames=0;for(let k=0;k<1<<((n-1)*(n-2)/2);k++){const A=from(n,k);if(dp(A,false).H!==H)continue;frames++;const h=canon(A);if(!K.has(h))K.set(h,[A,0,k]);K.get(h)[1]++;}return {K,frames};}
function next(A){let {H,F}=dp(A), C=Array.from({length:1<<A.length},(_,i)=>H+cut(A,F,i));return C;}

function build(r,s,core){const A=ms([14,60,56,48,33,1]),n=6+r+s;const B=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i<6&&j<6?A[i][j]:+(i<j)));const x=core|(((1<<r)-1)<<6);return dp(extend(B,x),false).H;}
return [0,16,32,48].map(x=>[x,[1,2,3].flatMap(r=>[1,2,3].map(s=>build(r,s,x)))]);})());
```
