# Exact one-axis census for the hypothetical 51-rectangle cover

In the three-factor vacancy problem, let D be the off-diagonal relation on six labels. A rectangle is a product of three directed cuts, a cut S meaning source S, sink its complement. Start from [Euler's exact nine-unbalanced projection law](https://github.com/eliottcassidy2000/math/commit/71707c80789c39bd958be5f935e5338a09e34124): in a putative 51-cover of D³ each axis has nine 2+4 cuts, 42 balanced cuts, pair multiplicities exactly 15, and a 3+6 split of the small-side orientations.

**At one axis, after normalizing the minority small sides to be sources, there are exactly 25,705,380 cut multisets on named labels, or 36,684 up to permutations of the six labels.** Every one of the 36,960 colored cubic small-side profiles is realizable at this marginal level. This is not a count of three-coordinate covers: simultaneous alignment of their rectangle indices has not been imposed.

## Delete one marked label: the remaining state is a K5 b-matching

Let m_uv count occurrences of the small pair uv among the nine cuts. Color the three minority small-source cuts, record their edge multiplicities z_uv, and put a_u=Σ_v z_uv. Then m is loopless cubic on six labels, 0≤z≤m, and Σ z=3. Mark label 0. Each complementary pair of balanced triples has unique representative {0,i,j}, indexed by the edge ij of K5. Let x_ij count occurrences with that representative as source, y_ij count its complement as source, and s_ij=x_ij+y_ij.

Each unordered label pair is separated thirty times. Its unbalanced separation count is 6−2m_uv, so its balanced separation is 24+2m_uv. For pair (0,i), the 42 balanced cuts separate it exactly when slot ij is not incident to i, giving the slot-degree Σ_j s_ij=18−2m_0i. For two nonzero labels i,j, subtracting twice their common slot from the sum of slot-degrees now gives

    s_ij = 6−m_0i−m_0j−m_ij.

Equivalently, a slot capacity is six minus the physical small-side mass of the triangle through the apex. In particular these capacities lie between 2 and 6. The inversion is literal: from s recover each m_0i via its slot-degree, then each m_ij from the displayed formula.

At each label u the total outgoing pair count is 75. If R_u is its number of balanced source occurrences, the outgoing total is 3R_u+6a_u+6. Hence R_u=23−2a_u. The total number of x slots, with multiplicities, is R_0. For i>0, comparing R_i with R_0 gives exactly the K5 degree constraints

    0 ≤ x_ij ≤ s_ij,          Σ_j x_ij = 11−m_0i−a_0−a_i.

Conversely any such integral x produces the oriented balanced cuts by y=s−x. Every label is source in 26 of the 51 cuts, and every unordered pair is split 30 times, so each directed split has count 15. Thus these conditions are necessary and sufficient for the named *one-axis marginal*. The coefficient of the prescribed degree monomial in the product over ij of (1+(t_i t_j)+⋯+(t_i t_j)^s_ij is another exact count.

Five named cut-multiplicity reads reconstruct the balanced part given (m,z): read three incident edges at label 1 and infer its fourth, then read two still unassigned edges at label 2 and infer the third. The residual triangle has a unique solution, given by half-sums of its residual degrees. The five free coordinates match the rank-five kernel of the unoriented K5 incidence matrix. Balanced counts alone still forget an actual choice: for m=K3,3, any of its six perfect matchings can serve as z, giving the same degrees a and the same 945 possibilities for the entire balanced multiset. A subsequent join may need the marked matching, not just its degree observer.

For a fixed colored profile, differences between solutions are signed edge vectors of degree zero. Pair positive and negative incidences at each vertex: this decomposes every difference as alternating closed trails. Applying those trails one at a time stays coordinatewise between the two endpoints, hence inside all capacities. This is a precise recursive move system for the marginal fibers, not the full A000568 edge-flip metagraph.

## Tight four-cut fibers are exactly signed Petersen matchings

For any two axes, fix a directed pair on each. The remaining one-axis slice needs at least four cuts. Indeed source incidences of the six labels must be an antichain of subsets of the cuts. In four positions, six incomparable subsets force all six two-subsets (the LYM sum bounds each term below by 1/6, with equality only in rank two). Thus the four cuts are the four vertex-stars of a tetrahedron, using its edges as the six labels; the opposite sides are its faces. In the same marked K5 slots, there are exactly two x cuts and two y cuts. The two x edges are disjoint, a Petersen edge. The two y edges are one of the two crossed matchings on those four endpoints. Conversely each such pattern gives the four-cut cover: this enumerates all 15·2=30 choices, with no unbalanced cut in any.

More than half of all two-pair slices are tight. If I is the number of rectangle indices unbalanced on both selected axes, their 30×30 slice count matrix sums to 51·81−9·18+I=3969+I, while all 900 entries are at least 4. Thus at least 531−I≥522 entries equal 4 and must carry the signed Petersen matching above. This supplies explicit tests on step-two gluing after the one-axis census. It does not establish a compatible choice of all these matchings.

## Exact census

The recurrence enumerates cubic multigraphs by successively satisfying one row of the degree list, colors three small pairs, and evaluates x by the two-row plus residual-triangle rule. In the 36,960 fixed colored profiles, counts range from 190 to 945 with no empty fiber. For the quotient, Burnside needs the following fixed-point counts, by permutation cycle type:

    1^6: 25,705,380     1^4 2: 10,232     1^3 3: 15
    1^2 2^2: 9,964      1^2 4: 0           1 2 3: 5
    1 5: 0               2^3: 336           2 4: 12
    3^2: 2,421           6: 9

Weighted by the class sizes, the quotient sums are 9 uncolored cubic profiles, 99 colored profiles, and 36,684 complete marginals. If orientation reversal is not normalized, the labeled census doubles; quotienting by reversal returns the normalized census. A cover with ordered rectangle indices is not counted by these multiset figures.

Three archive draws used in the proof: tetrahedral free-chord geometry (exact four-cut fibers); apex-relative binary marks (the slot masses reconstruct the uncolored graph, not its coloring); and Collatz residue versus branch data (a projected admissible state need not lift without a shared assignment). This is an explicit finite gluing problem and a test of information loss, not a construction of absolute shtukas or a proof of the [Chan–Pak Hamilton-path conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf).

### Replay (JavaScript)

```
const N=6,V=[0,1,2,3,4,5],E=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)E.push([i,j]);const id=Array.from({length:N},()=>Array(N).fill(-1));E.forEach(([i,j],k)=>{id[i][j]=id[j][i]=k});
const E5=E.filter(([i])=>i>0), id5=Array.from({length:N},()=>Array(N).fill(-1));E5.forEach(([i,j],k)=>{id5[i][j]=id5[j][i]=k});
function graphs(m,d,u,visit){
 if(u===N-1){if(!d[u])visit(m);return;}
 let to=[];for(let j=u+1;j<N;j++)to.push(j);
 function row(k,r){if(k===to.length){if(!r)graphs(m,d,u+1,visit);return;}
 const j=to[k],e=id[u][j];for(let z=0;z<=Math.min(r,d[j]);z++){m[e]=z;d[j]-=z;row(k+1,r-z);d[j]+=z;}}
 row(0,d[u]);
}
function signs(m,z,k,r,visit){
 if(k===15){if(!r)visit(z);return;}
 if(r===0){z.fill(0,k);visit(z);return;}
 for(let a=0;a<=Math.min(r,m[k]);a++){z[k]=a;signs(m,z,k+1,r-a,visit);}
}
function balances(S,d,visit=null){
 let x=Array(10).fill(0), count=0;
 function row2(i,r){
  if(i===6){if(r)return;let v=d[3],w=d[4],z=d[5],a=(v+w-z)/2,b=v-a,c=w-a;
   if(!Number.isInteger(a)||a<0||b<0||c<0||a>S[7]||b>S[8]||c>S[9])return;
   count++;if(visit){x[7]=a;x[8]=b;x[9]=c;visit(x);}return;}
  let e=id5[2][i];for(let t=0;t<=Math.min(S[e],d[i],r);t++){x[e]=t;d[i]-=t;row2(i+1,r-t);d[i]+=t;}
 }
 function row1(i,r){
  if(i===6){if(r===0)row2(3,d[2]);return;}
  let e=id5[1][i];for(let t=0;t<=Math.min(S[e],d[i],r);t++){x[e]=t;d[i]-=t;row1(i+1,r-t);d[i]+=t;}
 }
 row1(2,d[1]);return count;
}
function params(m,z){
 let a=Array(N).fill(0);E.forEach(([i,j],k)=>{a[i]+=z[k];a[j]+=z[k]});
 let S=E5.map(([i,j])=>6-m[id[0][i]]-m[id[0][j]]-m[id[i][j]]);
 let d=V.map(i=>11-m[id[0][i]]-a[0]-a[i]);return {S,d,a};
}
let G=0,F=0,C=0,zero=0,min=Infinity,max=0;
graphs(Array(15).fill(0),Array(6).fill(3),0,m=>{
 G++;signs(m,Array(15).fill(0),0,3,z=>{
  F++;let {S,d}=params(m,z),k=balances(S,d);
  C+=k;if(!k)zero++;min=Math.min(min,k);max=Math.max(max,k);
 });
});
if([G,F,C,zero,min,max].join()!=="760,36960,25705380,0,190,945")throw Error([G,F,C,zero,min,max]);
function* partitions(n,min=1){if(!n){yield [];return}for(let d=min;d<=n;d++)for(let q of partitions(n-d,d))yield [d,...q]}
const fact=n=>n<2?1:n*fact(n-1);
const tm=E5.map(([i,j])=>1|(1<<i)|(1<<j)), ts=tm.concat(tm.map(s=>63^s));
let classes=[];for(let L of partitions(6)){let P=[],k=0,f={};for(let d of L){f[d]=(f[d]??0)+1;for(let i=0;i<d;i++)P.push(k+(i+1)%d);k+=d;}let size=720;for(let [d,m] of Object.entries(f))size/=d**m*fact(m);
 let EM=E.map(([i,j])=>id[P[i]][P[j]]),SM=ts.map(s=>ts.indexOf(V.reduce((b,i)=>b|((s>>i&1)<<P[i]),0)));
 classes.push({L,P,size,EM,SM,count:0,gc:0,sc:0});}
let c0=classes.shift(), invariant=(v,p)=>v.every((t,i)=>t===v[p[i]]);
graphs(Array(15).fill(0),Array(6).fill(3),0,m=>{
 let ok=classes.filter(c=>invariant(m,c.EM));if(!ok.length)return;for(let c of ok)c.gc++;
 signs(m,Array(15).fill(0),0,3,z=>{
  let kz=ok.filter(c=>invariant(z,c.EM));if(!kz.length)return;for(let c of kz)c.sc++;
  let {S,d}=params(m,z);balances(S,d,x=>{let W=x.concat(S.map((s,i)=>s-x[i]));
   for(let c of kz)if(invariant(W,c.SM))c.count++;
  })
 })
});
c0.count=C;c0.gc=G;c0.sc=F;classes.unshift(c0);
let report=classes.map(c=>[c.L.join(""),c.size,c.gc,c.sc,c.count]);
let q=[2,3,4].map(i=>report.reduce((s,r)=>s+r[1]*r[i],0)/720);
if(q.join()!=="9,99,36684")throw Error(report); console.log(report,q);
```
