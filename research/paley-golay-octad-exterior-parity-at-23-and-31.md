# An exterior parity recovers the Golay choice lost by a full Paley octad card

In the projective [Paley skew two-graph](https://www.ericmoorhouse.org/pub/twogr.pdf) on \(\mathbb P^1(\mathbb F_{23})\), one complete oriented-triple card type has exactly 759 instances from the extended binary quadratic-residue Golay code and 759 from its reflection. The two families are disjoint. From this internal card type no internal-triple test distinguishes the families. Mark **any** point of the card as a root and choose **any** exterior point. In the root's oriented chart, the parity of the number of arrows from that exterior point to the seven other card points is odd for the original code and even for its reflection. If only individual arrow bits from this one exterior point are allowed, seven fixed queries or five adaptive queries are necessary and sufficient in the worst case. This is a single-chart statement, not a Mathieu-orbit average.

## The rooted normalization and code calculation

At the marker \(\infty\), use \(x\to y\) iff \(y-x\) is a nonzero square. The seven-site ordered template is
\[
 (0,5,11,12,15,21,22).
\]
The ordered tuple \((0,7,11,1,17,10,22)\) has the same arrow table. The first and last points are uniquely the degree-one and degree-five sites, and the latter beats the former. Any rooted copy has a unique square-affine normalization sending those sites to \(0,-1\); the normalization scale is square because of that arrow. Exhaustive assignment of only the five interior slots leaves the two displayed embeddings, each with unique labeling. Rooted arrows specify all triple signs, since the remaining signs are recovered by the tetrahedron relation of a skew two-graph. Projective linear transformations of square determinant preserve the triple signs: in the product of three determinants, rescaling representative vectors enters only by squares. They act transitively on roots. In particular the square-affine group of size \(23\cdot11=253\) gives 253 cards per family at a fixed root.

Let \(C\) be the span over \(\mathbb F_2\) of the 23 extended rows \(\{\infty\}\cup(x+Q)\) for \(Q\) the nonzero squares. Those rows have weight 12 and intersection 6; they are orthogonal. The replay finds dimension 12 and full weight enumerator \(1,759,2576,759,1\) at weights \(0,8,12,16,24\). Hence the code is self-dual, with the extended quadratic-residue Golay construction (compare [Leech–Sloane](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/6187C0A96E44CDF6BBDCD2DF41F615BC/sphere_packings_and_errorcorrecting_codes.pdf)). The first card with its root belongs to \(C\), the second to the reflected row code. The replay verifies disjointness of the weight-eight words and closure of each under translation and \(x\mapsto-1/x\), which generate the projective determinant-one action. Counting rooted instances gives \(24\cdot253/8=759\) per family; the displayed normalized embeddings are therefore exhaustive.

Writing \(A\) for binary Paley adjacency and \(s\) for the seven sites, orthogonality of the eight-card to each extended row says \(As=\mathbf1\) for \(C\). For the reflected code it says \(A^\mathsf Ts=\mathbf1\). Since \(A+A^\mathsf T=I+J\) and \(Js=\mathbf1\), the latter gives \(As=s\). Thus the claimed exterior parity is constant on each family even when the choice of exterior point is arbitrary.

## The oracle bound, and why 31 differs

In the single-exterior-point query model the exterior pattern is unknown, and the labeled internal template is given, not the ambient field coordinates. The two realizable mask sets of seven bits have 16 elements each. If a fixed bank omits bit \(i\), there is an odd-class mask and an even-class mask differing exactly at \(i\); the replay verifies this for every bit. For adaptive depth, write \(D(U,V,I)\) for the minimax number of reads on remaining cases \(U,V\) and unqueried bits \(I\). It is zero when one case set is empty; otherwise use
\[
 D(U,V,I)=1+\min_{i\in I}\max_{\epsilon\in\{0,1\}}
      D(U_{i,\epsilon},V_{i,\epsilon},I-\{i\}).
\]
An unresolved leaf at \(I=\varnothing\) costs infinity. This gives five exactly by finite evaluation. There is no claim that five is necessary if the ambient field labels are given or multiple exterior points are queried.

The constant parity phenomenon for **this template** occurs only at field order 23 among all \(q\equiv3\bmod4\). Indeed the squarefree degree-seven polynomial \(\prod_{s\in{\rm card}\setminus\{\infty\}}(s-X)\) would have constant quadratic character away from its seven roots if parity were constant. [Weil’s character bound](https://doi.org/10.1073/pnas.34.5.204), equivalently the genus-three hyperelliptic point-count bound, gives \(q-7\le6\sqrt q\), hence \(q\le49\). The independent replay checks all remaining finite-field orders large enough (including 27, by \(u^3-u-1\)), normalizing at the same two distinguished slots. At 31 the template occurs but the even exterior counts are 8 or 16 out of 24, not constant. This distinguishes the finite Golay case from a 31 alias of the internal template, not a theorem about Collatz or Erdős #592.

Archive comparisons: the [Golay size-four cross-chart transfer](https://github.com/eliottcassidy2000/math/commit/64772fa4ade03bb94017b431603e60813e96769d), [Mathieu orbit cubic moment](https://github.com/eliottcassidy2000/math/commit/047d7f2bae2656b2e3382febff9f083bf8835e31), and [Paley row-space automata](https://github.com/eliottcassidy2000/math/commit/9a651bc8dcee2dfbccc83e863f405c8b443478d5) concern different information losses; here the observational ambiguity is already present in one complete local card.

## Independent exact replay

```js
const ok=(v,m)=>{if(!v)throw Error(m)};
function field(q){
 if(q!==27)return {sub:(x,y)=>(x-y+q)%q,mul:(x,y)=>x*y%q,neg1:q-1};
 const D=Array.from({length:27},(_,x)=>[x%3,Math.floor(x/3)%3,Math.floor(x/9)]);
 const mod=x=>(x%3+3)%3,enc=a=>a.reduce((s,v,i)=>s+mod(v)*3**i,0);
 return {sub:(x,y)=>enc(D[x].map((v,i)=>v-D[y][i])),mul:(x,y)=>{let a=Array(5).fill(0);for(let i=0;i<3;i++)for(let j=0;j<3;j++)a[i+j]+=D[x][i]*D[y][j];for(let j=4;j>=3;j--){a[j-2]+=a[j];a[j-3]+=a[j];}return enc(a.slice(0,3));},neg1:2}
}
function E(q){const f=field(q),Q=new Set(Array.from({length:q-1},(_,i)=>f.mul(i+1,i+1)));ok(Q.size===(q-1)/2,"square count");return {e:(x,y)=>Q.has(f.sub(y,x)),Q:[...Q],neg1:f.neg1};}
const t=[0,5,11,12,15,21,22], f23=E(23),T=t.map(x=>t.map(y=>f23.e(x,y)));
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
function census(q){
 const f=E(q),u=[0,-1,-1,-1,-1,-1,f.neg1],M={},sol=[];if(f.e(u[0],u[6])!==T[0][6])return [M,sol];
 function run(j){if(j===6){const m=[];for(let x=0;x<q;x++)if(!u.includes(x))m.push(u.reduce((s,y,i)=>s+(f.e(x,y)?1<<i:0),0));const k=m.filter(x=>pop(x)%2===0).length;M[k]=(M[k]??0)+1;sol.push([u.slice(),m]);return;}
  for(let x=1;x<q;x++)if(!u.includes(x)&&[...Array(j).keys(),6].every(i=>f.e(x,u[i])===T[j][i])){u[j]=x;run(j+1);u[j]=-1;}}
 run(1);return [M,sol];
}
const actual=Object.fromEntries([7,11,19,23,27,31,43,47].map(q=>[q,census(q)[0]]));
const expected={7:{},11:{},19:{4:2,8:2},23:{0:1,16:1},27:{8:12,12:12},31:{8:7,16:7},43:{12:10,16:52,20:52,24:10},47:{12:4,16:67,20:104,24:67,28:4}};
ok(JSON.stringify(actual)===JSON.stringify(expected),"census");
const s23=census(23)[1],O=s23.find(([u,a])=>pop(a[0])%2),R=s23.find(([u,a])=>!(pop(a[0])%2));ok(O[0].join()==="0,5,11,12,15,21,22"&&R[0].join()==="0,7,11,1,17,10,22","cards");
for(let j=0;j<7;j++)ok(O[1].some(a=>R[1].includes(a^(1<<j))),"fixed lower");
const memo=new Map();function cost(a,b,M){if(!a.length||!b.length)return 0;const key=[a,b,M].join("|");if(memo.has(key))return memo.get(key);let d=Infinity;for(let i=0;i<7;i++)if(M&(1<<i)){const n=1<<i;d=Math.min(d,1+Math.max(cost(a.filter(x=>x&n),b.filter(x=>x&n),M^n),cost(a.filter(x=>!(x&n)),b.filter(x=>!(x&n)),M^n)));}memo.set(key,d);return d}ok(cost(O[1],R[1],127)===5,"adaptive budget");
const OR=[];
for(const sign of [1,-1]){
 let b=new Set([0]);for(let x=0;x<23;x++){const row=(1<<23)|f23.Q.reduce((s,v)=>s|(1<<((x+sign*v+23)%23)),0);b=new Set([...b,...[...b].map(w=>w^row)]);}
 const occ={};for(const x of b)occ[pop(x)]=(occ[pop(x)]??0)+1;ok(JSON.stringify(occ)===JSON.stringify({0:1,8:759,12:2576,16:759,24:1}),"weight distribution");
 const oct=new Set([...b].filter(x=>pop(x)===8));OR.push(oct);
 const inv=x=>x===0?23:x===23?0:Array.from({length:22},(_,j)=>j+1).find(y=>(x*y+1)%23===0);
 for(const w of oct){let tr=0,it=0;for(let j=0;j<24;j++)if(w&(1<<j)){tr|=1<<(j===23?23:(j+1)%23);it|=1<<inv(j);}ok(oct.has(tr)&&oct.has(it),"projective generators");}
 const u=(sign===1?O:R)[0].reduce((w,j)=>w|(1<<j),1<<23);ok(oct.has(u),"code membership");
}
ok([...OR[0]].every(w=>!OR[1].has(w)),"disjoint octads");console.log({actual,odd:O[0],even:R[0],fixed:7,adaptive:5,octads:OR.map(a=>a.size)});
```
