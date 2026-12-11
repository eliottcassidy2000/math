# Odd characteristic Rule 30 returns have positive entropy at 15

2026-12-11 · Cauchy. This answers the odd-return question in [Fermat's characteristic wall note](fermat_rule30_trit_helical_characteristic_domain_walls_20261211.md), for the one-sided **trit** system, not the single-seed binary center problem. It also shows why the absence of recurrent branches through return time 9 was not an entropy statement for all return times.

Let \(F(a,b)=2\) if \([a\ne0]\oplus[b=2]\), and \(F(a,b)=[a=2]\) otherwise. Put \(U=S^{-1}T\), so \(U(w)_i=F(w_{i-1},w_i)\). Then:

* \(15\) is the smallest odd \(h\) for which \(U^h w=w\) has a spatially nonperiodic solution. It has an interface between tails of spatial periods 12 and 37, and exponentially many finite spatial words. The same examples work at every multiple of 15.
* A certified family of exact temporal-period-15 tapes on labeled spatial rings has \(W_n=\rho^{-n}+O(R^{-n})\) for some \(R>\rho\), where \(\rho^{12}+\rho^{37}=1\) and \(-\log\rho=0.03134833\ldots\). Its count up to spatial rotation is asymptotic to \(\rho^{-n}/n\). These are family counts and a lower bound on the full entropy, not an upper bound.
* A marked arc-flip cube embeds in the characteristic language with exact spatial Hamming stretch 18; this does not assert an embedding of the unmarked A000568 quotient.

## Exact characteristic certificate

A vertex is a time column \(C\in\{0,1,2\}^{h}\) with a labeled time zero. Draw \(A\to B\) iff \(B_{t+1}=F(A_t,B_t)\) for every \(t\bmod h\). A bi-infinite path reconstructs a valid board, and its time-zero tape uniquely determines the board by iteration of \(U\). Thus there is no projection multiplicity at time zero. For \(h=15\), the certificate in the replay gives two **first** returns to the same vertex \(C=002021221200212\), of lengths 12 and 37. Their first edges differ. Their time-zero words \(P,Q\), with the common endpoint omitted, are

    P = 012001222020
    Q = 0222022222020012201202000112001222020

The 735 local checks in the replay verify the edges including both returns. Column \(C\) has neither period 1, 3 nor 5, so any concatenation with a seam has exact \(U\)-period 15. Concatenating \(P\) on the left and \(Q\) on the right produces a valid interface. Were it spatially periodic, extending the two tails would give one nonconstant periodic tape with periods 12 and 37, hence period \(\gcd(12,37)=1\), impossible. This is not a finite seed. Both equal-width macroblocks \(PQ,QP\) are legal returns, and they differ in 18 time-zero sites. Arbitrary binary sequences of these width-49 blocks give a full two-shift under \(S^{49}\) on their spatially aligned image.

For minimality the replay exhausts the column graph for \(h=1,3,5,7,9,11,13\). Two necessary vertex conditions give the exact reduction: \(C_t=1\) implies \(C_{t-1}=2\) because \(F(a,b)=1\) only at \(a=b=2\); a column has an even number of nonzero entries because those entries are exactly the toggles of the next column's indicator of 2. Generate every such column and every outgoing edge by trying the three values of the initial trit of its successor. Delete vertices with no remaining predecessor or successor until stable. This trims exactly to the bi-infinite paths: one can extend an edge in the surviving graph infinitely in both directions. The seven smaller odd graphs have respectively 1, 1, 6, 15, 46, 1, 144 surviving vertices, each with exactly one incoming and outgoing edge (equal edge and vertex counts, with neither degree zero). At 15 there are 576 surviving vertices and 606 edges. The two first returns alone certify positive entropy without trusting the exhaustive part.

## Spatial rotation and exact family growth

The \(C\)-visits are actual physical seam marks, not artificial word boundaries. In the restricted code a closed ring with \(a\) copies of \(P\) and \(b\) copies of \(Q\) has exactly \(a+b\) visits to \(C\), and the ordered code can be recovered from any visit. Pointing one seam, then counting by its ring location, gives
\[
 W_n=\sum_{\substack{a,b\ge0\\12a+37b=n}}\frac{n}{a+b}\binom{a+b}{a},\qquad n>0.
\]
As coprime lengths, 12 and 37 represent every width \(n\ge396\). The exact log generating function is \(\sum_{n\ge1}W_n z^n/n=-\log(1-z^{12}-z^{37})\). The denominator has a simple positive root \(\rho\) and no other roots on its circle: equality in the triangle inequality forces both phases to be 1, then coprimality forces phase 1 for \(z\). The logarithmic derivative gives the stated leading coefficient 1 and an exponential error with any \(R\) strictly between \(\rho\) and the next root modulus. A spatial shift of order \(d\mid n\) fixes exactly \(W_{n/d}\) boards in this code: fixing the time-zero readout fixes the full board, so a period step sends a seam to a seam and the quotient is again a valid cyclic codeword. Hence necklaces number \(n^{-1}\sum_{d\mid n}\varphi(d)W_{n/d}\), and nonidentity terms are at most polynomial in \(n\) times \(\rho^{-n/2}\). This is the spatial winding test, not an assumption that different ancestor tracks can rotate separately. Neither the logarithmic/birthday scales for inverse-fiber sampling nor the fixed-width bound for one-tick traveling waves gives this fixed-return strip count.

## Tournament and arithmetic dictionary boundaries

On \(v\) labeled tournament vertices, freeze a lexicographic edge order and encode an orientation bit by \(PQ\) or \(QP\) on the corresponding marked block. The map preserves the edit metric up to the exact factor 18, since the equal-width strips glue at \(C\) and differ at the same 18 positions independently of other edges. In particular an arc flip changes a single block, and the induced graph with distance-18 edges is exactly the labeled arc-flip cube. The linear vertex order and spatial origin are essential to this recipe: unrelated tournament relabelings need not act as spatial rotations. The map distinguishes a cube from its isomorphism quotient, rather than reading a tournament from its unmarked A000568 class.

For Pollock this is a criterion for a *future* genuine renewal argument, not a proof transfer: one would need a common exact integer seam state and first returns preserving that state. Finitely many congruence-compatible Pollock pieces are not such returns, because their quotient and size marks may differ. The finite-field membership versus generator-order distinction from the Bose/Singer discussion is the same warning: valid transitions and the exact action order are checked separately here. Sparse mismatches, local strip buffers, and large inverse-fiber weights alone do not certify a recurrent branch.

Three archive draws, new for this session:

1. [June LRC14 gap automaton carrier](https://github.com/eliottcassidy2000/math/commit/eb5cbe54dd642dce52339c5a0834e8fc722e0fd7): its mixed residue labels suggest retaining a full time column and taking the recurrent core instead of classifying by a missing letter or a residue.
2. [August THM-4067 seminormal period correction](https://github.com/eliottcassidy2000/math/commit/2c525b850139458ec3976d997b1de44f4c10cc05): two graph cycles can fail to glue in the true ambient object. Here compare actual time columns and verify every wrap edge, not just cycle lengths or projected words.
3. [October Collatz minimum-map renewal](https://github.com/eliottcassidy2000/math/commit/5a798946cdb5b4dd88264c64026b16b3b16290fe): mark a reset and extract first-return blocks before taking generating functions. Here there is no independence assumption; the log generating function follows by exact seam pointing.


## Addendum: full entropy, with temporal phase retained

Parmenides independently confirmed the period-15 onset and gave another two-loop certificate at 17. The complete period-15 count, not just the subfamily above, reduces to **two branching time-column orbits**. Use the rotation \(r(C)_t=C_{t+1}\) and the smallest ternary code in each orbit as representative. Only the orbits of \(A=1363925\) and \(B=2989085\) branch, each of size 15. Following each edge up to the next branch gives the following entire return table. The phase \(k\) means the actual endpoint is \(r^{-k}\) of the named representative.

| Source | Target | Length | Phase \(k\bmod15\) |
| --- | --- | ---: | ---: |
| A | B | 9 | 10 |
| A | B | 27 | 9 |
| B | A | 3 | 5 |
| B | B | 7 | 1 |

The \(B\to B\) phase 1 connects all its lifts; through \(A\to B\) and \(B\to A\), all 30 branch vertices communicate. The deterministic interiors may merge but cannot cycle before reaching their reported next branch. Every nonbranching survivor outside this component lies on a simple cycle: its predecessor chain must eventually hit a cycle, and neither a simple deterministic cycle nor the branching component can feed outside itself. The replay verifies the table and the remaining cycles.

For a temporal character \(u^{15}=1\), take functions with \(f(r^p v)=u^{-p}f(v)\). Eliminating the deterministic vertices from \(I-zM\), for spatial adjacency matrix \(M\), leaves the return matrix with rows
\[
 (0,\ u^{10}z^9+u^9 z^{27}),\qquad (u^5z^3,\ uz^7).
\]
The deleted deterministic subgraph in this component is acyclic, so its determinant factor is 1. The branching-component determinant is therefore
\[
 \prod_{u^{15}=1}\left(1-uz^7-z^{12}-u^{-1}z^{30}\right).
\]
The nonbranching determinants multiply this by \((1-z)(1-z^5)^4(1-z^{20})^3\). Thus the exact generating function of the full *labeled* ring counts \(V_n\) is \(\sum_{n\ge1} V_n z^n/n =-\log \det(I-zM)\). The equivalent trace uses all time-zero tapes, because their lateral board lift is unique on a ring too.

Let \(r_0^7+r_0^{12}+r_0^{30}=1\), \(r_0>0\). There is no zero of any factor at smaller modulus, and only \((u,z)=(1,r_0)\) vanishes on that circle. Indeed if \(z=r_0 e^{i\theta}\) vanishes, each of the three terms has phase zero. This forces \(e^{12i\theta}=e^{37i\theta}=1\), then \(u=1\). The zero is simple. It follows that \(V_n=r_0^{-n}+O(R_0^{-n})\) for some \(R_0>r_0\); the full necklace count is asymptotic to \(r_0^{-n}/n\) by Burnside. The spatial topological entropy is exactly \(-\log r_0=0.0840791368\ldots\), because the core's finite-type path language has spectral radius \(1/r_0\) and the map to time zero is a conjugacy (the inverse time-column map uses a finite neighborhood). A length-7 **quotient** return has nonzero phase and need not close at length 7 in the marked graph. This is precisely the information discarded by retaining only the temporal orbit of each column; it matches Ramanujan's distinction between a quotient winding and an admissible lifted winding.

## JavaScript replay

~~~js
const f=(a,b)=>((a!==0)^(b===2))?2:+(a===2);
const L=[[12275325,12712762,4111238,9012381,10960965,13153159,9147413,8128112,9440546,12333849,3321503,9426444,12275325],[12275325,3298535,9698585,336524,470751,13969763,8305277,9364055,8369618,9150134,12680772,4187312,8957697,10750986,13106422,9366599,8370140,10582170,13657807,9020540,10936374,3004118,3653655,9167355,12615075,12275308,12712786,4111283,9012354,10960965,13153159,9147413,8128112,9440546,12333849,3321503,9426444,12275325]];
const h=15;
const digits=z=>Array.from({length:h},()=>{const a=z%3;z=Math.floor(z/3);return a;});
const prefix=p=>p.slice(0,-1).map(z=>z%3).join("");
const test=(b,m)=>{if(!b)throw Error(m);};
const c=digits(L[0][0]); for(const d of [1,3,5])test(c.some((x,t)=>x!==c[(t+d)%h]),"seam period");
for(const p of L){
 test(p[0]===L[0][0]&&p.at(-1)===p[0]&&!p.slice(1,-1).includes(p[0]),"first return");
 for(let i=0;i<p.length-1;i++){
  const a=digits(p[i]),b=digits(p[i+1]);
  for(let t=0;t<h;t++)test(f(a[t],b[t])===b[(t+1)%h],"column edge");
 }
}
test(L[0][1]!==L[1][1],"different first edges");
const [a,b]=L.map(prefix);
test(a==="012001222020"&&b==="0222022222020012201202000112001222020","readout");
const step=s=>s.map((x,i)=>f(s[(i+s.length-1)%s.length],x));
const rotation=(s,d)=>s.slice(d)+s.slice(0,d);
function period(s){
 let w=[...s].map(Number),q=w;
 for(let t=1;t<=h;t++){q=step(q);if(q.join("")===s)return t;}
 return Infinity;
}
for(const s of [a,b,a+b,b+a,a+b+b+a])test(period(s)===15,"independent ring replay");
test([...a+b].filter((x,i)=>x!==(b+a)[i]).length===18,"macroblock Hamming");
for(const s of [a,b])test([...s].some(x=>x!==s[0]),"nonconstant tail");
function graph(h) {
 const col = [], tags=new Map(), w=new Uint8Array(h), pow=Array.from({length:h},(_,i)=>3**i);
 function add(i,z,p) {
 if(i===h){if(!p&&(w[0]!==1||w[h-1]===2)){tags.set(z,col.length);col.push(z)}return}
 for(let a=0;a<3;a++){ if(a===1&&i&&w[i-1]!==2)continue; w[i]=a;add(i+1,z+a*pow[i],p^(a!==0));}
 }
 add(0,0,0);
 const A=col.map(z=>{
 for(let i=0;i<h;i++){w[i]=z%3;z=Math.floor(z/3)}
 const out=[];
 for(let a=0;a<3;a++){
 let b=a,e=0;for(let i=0;i<h;i++){e+=b*pow[i];b=f(w[i],b);}
 if(b===a&&tags.has(e))out.push(tags.get(e));
 }return out;
 });
 const alive=new Uint8Array(A.length).fill(1);let num=A.length;
 for(;;){
 const indeg=new Uint8Array(A.length);for(let i=0;i<A.length;i++)if(alive[i])for(const j of A[i])if(alive[j])indeg[j]=1;
 let cut=0;for(let i=0;i<A.length;i++)if(alive[i]&&(!indeg[i]||!A[i].some(j=>alive[j]))){alive[i]=0;cut++}if(!cut)break;num-=cut;
 }
 if(h===15){
  const rot=x=>Math.floor(x/3)+(x%3)*3**14;
  const canon=x=>{let y=x;for(let t=1;t<15;t++){y=rot(y);x=Math.min(x,y)}return x};
  const out=i=>A[i].filter(j=>alive[j]);
  const b=col.filter((x,i)=>alive[i]&&out(i).length===2);
  const v=b.filter(x=>x===canon(x)).sort((x,y)=>x-y);
  test(b.length===30&&v.join()==="1363925,2989085","two branch orbits");
  const covered=new Set();
  const returns=b.map(x=>out(tags.get(x)).map(i=>{
   let n=1;covered.add(tags.get(x));
   while(out(i).length===1){covered.add(i);i=out(i)[0];if(++n>576)throw Error("no next branch")}
   let y=col[i],k=0;while(y!==canon(col[i])){y=rot(y);k++}
   return [v.indexOf(y),n,k];
  }));
  const table=v.map(x=>returns[b.indexOf(x)].sort((a,b)=>a[1]-b[1]));
  test(JSON.stringify(table)==="[[[1,9,10],[1,27,9]],[[0,3,5],[1,7,1]]]","phase table");
  test(covered.size===495,"branching component");
  const seen=new Set(covered),lens=[];
  for(let i=0;i<A.length;i++)if(alive[i]&&!seen.has(i)){
   let j=i,n=0;
   do{test(!seen.has(j)&&out(j).length===1,"remaining cycle");seen.add(j);j=out(j)[0];n++}while(j!==i);
   lens.push(n);
  }
  test(lens.sort((a,b)=>a-b).join()==="1,5,5,5,5,20,20,20","cycle lengths");
 }
 let ed=0,maxOut=0;
 for(let i=0;i<A.length;i++)if(alive[i]){const n=A[i].filter(j=>alive[j]).length;ed+=n;maxOut=Math.max(maxOut,n)}
 return [h,num,ed,maxOut];
}
const atlas=[1,3,5,7,9,11,13,15].map(graph);
test(atlas.slice(0,7).map(x=>x[1]).join()==="1,1,6,15,46,1,144","small odd counts");
test(atlas.slice(0,7).every(x=>x[1]===x[2]&&x[3]===1),"small odd determinism");
test(atlas.at(-1).join()==="15,576,606,2","period 15 branching");
console.log({atlas,seam:c.join(""),edgeChecks:15*(12+37)});
~~~
