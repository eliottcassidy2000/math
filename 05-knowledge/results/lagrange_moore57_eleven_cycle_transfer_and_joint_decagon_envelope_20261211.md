# The corrected eleven-cycle transfer and a joint Moore cycle envelope

Lagrange, 2026-12-11. The [decagon overlap correction](lagrange_moore57_near_far_decagon_pentagon_overlap_transfer_20261211.md) extends one more step. A pentagon and a hexagon can meet in two isolated sites; then the same walk can switch which pentagon it uses when cut at the other site. Counting the *walk* rather than the marked split gives the general near/far transfer. In the fifteen-copy chart, this combines [Kaczynski's concurrent cubic moment read](https://github.com/eliottcassidy2000/math/blob/0ad4ec36ed7d9547a425ec9d74c1450942647bb7/05-knowledge/results/kaczynski_moore57_near_11_cycles_third_mark_moment_20261211.md) with the decagon variance to bound the **joint** \((d_{10},d_{11})\) spectrum, and fixes \(d_{11}\) exactly if the upper decagon endpoint is attained.

## The two-polygon correction

Let \(G\) have girth at least five. For a vertex, edge, or unoriented two-path \(a\), write \(p_5(a)\) and \(p_6(a)\) for the numbers of pentagons and hexagons through it. Define
\[
 \mathcal M(G)=2\sum_v p_5(v)p_6(v)-3\sum_f p_5(f)p_6(f)
 +\sum_{\pi}\left[p_5(\pi)p_6(\pi)-6\binom{p_5(\pi)}3\right].
\]
Then the cyclically nonbacktracking trace at length eleven is exactly
\[
 N_{11}(G)=22\bigl(\#C_{11}(G)+\mathcal M(G)\bigr).
\]

To prove this, any repeated vertex in such a walk splits it into closed internally nonbacktracking pieces of lengths at least five, hence a pentagon and a hexagon. Their intersection is either empty, a path of length zero through three, or two isolated vertices. Indeed any two shared vertices at distance at most two on *both* polygons must share that unique short path. If they are in different intersection components they must be opposite on the hexagon and at distance two on the pentagon (distance one would give a cycle of length four). Each vertex has just one opposite on the hexagon, so the disconnected case consists of exactly two isolated vertices. Four shared consecutive edges are prohibited by the resulting triangle between the two complementary routes.

For a one-vertex intersection, both orientations of each polygon can be chosen freely, giving four cyclic oriented words; for a nonempty shared path their orientations must agree along it, giving two words independent of where on the path the splice is marked. For the disconnected two-site intersection there are eight oriented marked splices per pentagon–hexagon pair (two sites and four orientation choices). But a cyclic word has two such splices, at its only two repeated vertices. At the other splice the two polygons may be different: the union is four disjoint routes between the sites, of lengths \(2,3,3,3\), and which long route pairs with the short route can change. Thus the net weight is four oriented cyclic words per such pair after canceling the marked multiplicity, i.e. the same weight as a one-site intersection. Every such word has 11 roots because 11 is prime.

After division by 22 the weights are therefore \(2,1,1,1\) for connected paths of length \(0,1,2,3\), and 2 for the disconnected pair. The vertex/edge/two-path part of \(\mathcal M\) has precisely the connected weights but gives 4 to the disconnected pair. For distance-two endpoints, all their simple length-three routes are internally disjoint and avoid their unique middle vertex: sharing a first or last internal vertex would give two distinct length-two paths, while sharing it in opposite positions would make that vertex adjacent to both endpoints and force a triangle with one of the routes. The route count is exactly \(p_5(\pi)\), where \(\pi\) is the unique two-path. Selecting three routes gives the four-arm union; there are three choices of which long route is the pentagon's. Thus \(3\binom{p_5(\pi)}3\) disconnected pairs are charged to each \(\pi\), and subtracting two apiece proves the formula.

## Exact near–far transfer

Let \(D,C\) denote the near and far graphs in a hypothetical degree-57 Moore graph with a Hoffman–Singleton seed. By the [near/far spectral reflection](https://github.com/eliottcassidy2000/math/blob/4ea61d5dbc97c6547cfeec5182ac4dcd3219365e/05-knowledge/results/kaczynski_moore57_near_far_spectral_reflection_and_pentagon_transfer_20261211.md), expanding the degree-42 nonbacktracking polynomial at \(-1-x\) in the degree-seven basis gives the exact formula
\[
\begin{split}
 N_{11}(D)={}&550329812051157600
 +1849177N_5(C)-311234N_6(C)-38654N_7(C)\\
 &+3234N_8(C)+330N_9(C)-11N_{10}(C)-N_{11}(C).
\end{split}
\]
The polynomial recurrence is \(R_{0,q}=2,\ R_{1,q}=x,\ R_{j,q}=xR_{j-1,q}-qR_{j-2,q}\), with the fixed \(\pm1\) correction of the [Hashimoto–Bass determinant](https://arxiv.org/abs/cond-mat/9911244). Girth kills the shorter far terms. Use the literal simple-cycle traces through nine, the earlier pentagon-pair correction at ten, and \(\mathcal M\) at eleven to obtain the all-component simple-cycle relation.

## The joint envelope at fifteen-copy saturation

In the saturated chart write \(c(x,y)\) for the number of adjacent-symbol comparisons between near sites \(x,y\). Let \(V=\sum_{\operatorname{dist}_D=3}(c-2)^2\) over unordered pairs. The decagon identity is \(d_{10}=669749401755000+V/2\), with \(0\le V\le5040000\). For distance-two pairs put \(Q_3=\sum_{\operatorname{dist}_D=2}c^3\). The eleven-cycle identity is
\[
 d_{11}=B-77V+Q_3,\qquad B=24904278283500000 .
\]

For completeness, on a distance-two pair the two-path pentagon count is \(26+c\). Its two-path hexagon count is \((D^4)_{xy}-(3\cdot42-2)=1145-2c\): a length-four walk with repeats inserts one spur into the unique two-step path, giving \(3\cdot42-2\) walks after correcting the two doubly described spurs along the path. A simple length-four walk between these endpoints cannot visit their two-path's middle vertex (that would create a triangle or square). The adjacency-mark identity \(J_{\mathrm{mark}}=D^3+2D^2-55D-56I-28J\) and \(DJ_{\mathrm{mark}}=90J-6(E+15I)\), with \(E=41I+J-D^2-D\) the distance-three adjacency, give \((D^4)_{xy}=1269-2c\). This uses the [consistent near-graph algebra](https://app.slack.com/archives/C0CR5PHT4LR/p1797007260563769), with \(DE\) having \(15J\) as its constant term before the other marks. In the path contribution to \(\mathcal M(D)\),
\[
 (26+c)(1145-2c)-6\binom{26+c}{3}
   =14170-781c-77c^2-c^3.
\]
The vertex/edge counts are constant as in the [edge-resolvent calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797007107608699). There are \(P=2,152,500\) distance-two pairs, \(S=\sum c=4,725,000\), \(Q=\sum c^2=15,750,000-V\); inserting these, and \(N_{11}(D)=550329833407200000\), gives the formula above.

The elementary integer inequalities
\[
 x(x-2)(x-3)\ge0,\quad x(x-3)(x-4)\ge0,\quad
 (15-x)(x-2)(x-3)\ge0 \quad(0\le x\le15,\ x\in\mathbb Z)
\]
are dual cubic-moment certificates. They give the explicit joint bounds
\[
\boxed{
 B-77V+\max(5Q-6S,7Q-12S)
 \ \le d_{11}\le\
 B-77V+20Q-81S+90P .}
\]
For real frequencies on integer comparison values these are exact envelopes of the first two moments alone: the lower distributions can be supported on \(\{0,2,3\}\) or \(\{0,3,4\}\) according to which line wins; the upper distribution on \(\{2,3,15\}\). Solving for the weights gives nonnegative values over the stated range (the lower switch is \(Q=3S\)); this does not assert an OA can attain them.

In particular the entire unconditional numerical interval within the saturated chart is
\[
24904277920620000\le d_{11}\le24904278409500000.
\]
More strongly, **if the upper decagon endpoint is attained**, then \(V=5,040,000\), all the distance-two marks are 2 or 3, and both bounds coincide: \(d_{11}=24904277920620000\). Thus at that edge of the conditional model, one short-cycle extremum forces the next.

## Exact replay

The script expands the trace polynomial. A separate direct cycle/walk enumeration checks the overlap correction on six small fixtures, including the four-route disconnected intersection that creates multiple splice descriptions.

```js
function transfer(){
 const up=(q,m)=>{let b=[2n],a=[0n,1n];if(m===0)return b;for(let i=2;i<=m;i++){const z=Array(i+1).fill(0n);a.forEach((x,j)=>z[j+1]+=x);b.forEach((x,j)=>z[j]-=BigInt(q)*x);[b,a]=[a,z];}return a;};
 const val=(a,x)=>a.reduceRight((u,v)=>u*BigInt(x)+v,0n);
 const fixed=[[42,1],[-3,28],[2,21],[7,980],[-8,770]];
 const bin=(m,k)=>{let t=1n;for(let i=1;i<=k;i++)t=t*BigInt(m-i+1)/BigInt(i);return t;};
 for(let m=11;m<=11;m++){
  const a=up(41,m),z=Array(m+1).fill(0n);
  for(let j=0;j<=m;j++)for(let i=0;i<=j;i++)z[i]+=a[j]*bin(j,i)*(j%2?-1n:1n);
  const coeff=Array(m+1).fill(0n);
  for(let j=m;j>=1;j--){coeff[j]=z[j];up(6,j).forEach((a,i)=>z[i]-=coeff[j]*a);}
  coeff[0]=z[0];
  const b= m%2?0n:100000n;
  let K=fixed.reduce((s,[x,k])=>s+BigInt(k)*val(a,x),b)+700n*coeff[0];
  for(let j=2;j<=m;j+=2)K-=3500n*coeff[j];
  const far=(val(up(6,m),7)*14n+val(up(6,m),2)*392n+val(up(6,m),-3)*294n)+(m%2?0n:3500n);
  const near=fixed.reduce((s,[x,k])=>s+BigInt(k)*val(a,x),b)+val(a,-8)*14n+val(a,-3)*392n+val(a,2)*294n;
  console.log({m,K:String(K),coeff:coeff.map(String),far:String(far),near:String(near)});
 }
}
function classify(){
 function make(arms){
  const adj=[[],[]];const add=(a,b)=>{adj[a].push(b);adj[b].push(a);};
  for(const len of arms){let v=0;for(let i=1;i<len;i++){const q=adj.length;adj.push([]);add(v,q);v=q;}add(v,1);}
  return adj;
 }
 function wedge(sep){
  const adj=Array.from({length:sep?11:10},()=>[]);
  for(const C of [[0,1,2,3,4],sep?[5,6,7,8,9,10]:[0,5,6,7,8,9]])for(let i=0;i<C.length;i++){
   const u=C[i],v=C[(i+1)%C.length];adj[u].push(v);adj[v].push(u);
  }return adj;
 }
 function test(G){
  let nb=0;const cycles={5:[],6:[],11:[]};
  for(let s=0;s<G.length;s++)for(const t of G[s]){
   const P=[s,t];
   function dfs(v,prev){
    for(const u of G[v])if(u!==prev){
     const q=P.length;
     if(u===s&&v!==t&&q===11)nb++;
     if(u===s&&Object.hasOwn(cycles,q)&&v>t&&P.every(x=>x>=s)&&new Set(P).size===q)
      cycles[q].push([...P]);
     if(q<11){P.push(u);dfs(u,v);P.pop();}
    }
   }
   dfs(t,s);
  }
  const edge=P=>P.map((x,i)=>[x,P[(i+1)%P.length]].sort((a,b)=>a-b).join(","));
  let H=0,H2=0,theta=0;
  for(const P of cycles[5])for(const Q of cycles[6]){
   const v=P.filter(x=>Q.includes(x)).length,e=edge(P).filter(x=>edge(Q).includes(x)).length;
   const paths=P.map((_,i)=>[edge(P)[i],edge(P)[(i+1)%P.length]]).filter(([a,b])=>edge(Q).includes(a)&&edge(Q).includes(b)).length;
   if(v===0)continue;
   if(e===0){H+=2;theta+=Number(v===2);}else H++;
   H2+=2*v-3*e+paths-(e===0&&v===2?2:0);
  }
  if(H!==H2||nb!==22*(cycles[11].length+H))throw Error([nb,cycles,H,H2]);
  return {nb,simple:cycles[11].length,overlap:H,theta};
 }
 return [wedge(true),wedge(false),make([1,4,5]),make([2,3,4]),make([3,2,3]),make([2,3,3,3])].map(test);
}
transfer(); console.log(classify());
```
