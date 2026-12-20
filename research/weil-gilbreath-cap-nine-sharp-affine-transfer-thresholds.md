# Sharp transients for the cap-nine recurrent wheel transfers

Within any one strongly connected component of the 105-wheel (last-gap cap nine, positive outputs divisible by three), prescribe the start and end states and the total half-gap displacement D. Then the optimal cell count is eventually affine in D in a prescribed displacement class. The following are the **smallest common thresholds** for the affine formula over all ordered endpoints in that component type:

| Output depth | Component size | Displacement period | Cells gained per period | Sharp threshold |
|---:|---:|---:|---:|---:|
| 3 | 61 (either) | 105 | 18 | 121 |
| 3 | 29 (either) | 105 | 18 | 54 |
| 4 | 162 | 210 | 44 | 382 |
| 5 | 66 (either) | 105 | 19 | 142 |
| 5 | 18 | 105 | 18 | 0 |

This is an effective refinement of [Euclid's depth-three eventual law](https://github.com/eliottcassidy2000/abstract-structures/blob/d260bd935bf45bf2ed1365f3409414d8bf78eb81/abstract-concepts/gilbreath-cap-nine-wheel-exact-large-displacement-transfer.md), using [Littlewood's deeper cycle densities](https://github.com/eliottcassidy2000/math/blob/47e8879133a42d6409b46f619c0ea5b55ac3d035/research/littlewood-gilbreath-depth-four-five-sharp-large-prime-amplitudes.md). At depth four **every** endpoint pair has a genuine parity correction: successive increments over 105 alternate between 21 and 23, not 22. The choice of which increment comes first factors into one sign at the source and one sign at the sink.

## Exact affine intercept

Use coprime positive charge parameters (ν,δ)=(6,35) at depth three and on the small depth-five component, (22,105) at depth four, (19,105) on the large depth-five components. An arc of displacement g has charge νg−δ; cycles have nonnegative charge by the cycle densities. At depth four lift each vertex to two states tracking wrap parity mod 210, by incrementing it when its residue mod 105 wraps. Start at parity zero; the requested displacement fixes the lifted endpoint. The other cases use the coarse graph directly.

Let A(u,v) be the shortest unrestricted charge, and K the vertices on zero-charge directed cycles. For large D the exact minimum charge is
```
Z(u,v) = min_(k∈K) [A(u,k)+A(k,v)].
```
The optimal cell count is (νD−Z(u,v))/δ. Compute shortest paths with displacement as a secondary objective. For every k in K the minimum nonempty zero-return displacement is exactly the period in the table (checked by trying an outgoing arc and returning by the corresponding lexicographic shortest path). Hence whenever D is at least the displacement of the chosen connectors, every compatible larger displacement can be filled by inserting a zero lap at k. Conversely, every path visiting K has charge at least Z.

To exclude a cheaper path avoiding K, set p(v)=A(u₀,v) from any one source in the lifted component and reprice arcs by c'(u,v)=c(u,v)+p(u)−p(v)≥0. Remove K. The zero-price arcs are acyclic, as a zero cycle would have been in K. A path beating Z has integer reduced price strictly less than B=max_(u,v)(Z(u,v)+p(u)−p(v)). A dynamic program over prices 0,…,B−1, with a topological scan along zero-price arcs, finds an absolute upper bound on its displacement. This gives finite safe thresholds 255,158,661,246,104 for the displayed component types. For all smaller displacements direct displacement DP compares the minimum charge to Z, including absence of a walk; one plus the largest mismatch gives the sharp thresholds. A mismatch at depth four and D=381 has charge 507 rather than 612, on source (31,2,3,7,8) and sink (97,1,8,7,8), where entries are the residue and four gaps. It recovers the eventual intercept at D=591, proving this transient cannot be lowered even for the period recurrence.

For depth four let Δ_(uv) be Z(u,v lifted with odd wrap) minus Z(u,v lifted with even wrap). Across all 26,244 original endpoint pairs this is ±105, and its sign matrix has the exact identity sign(Δ_uv)=sign(Δ_u0) sign(Δ_0v) sign(Δ_00). Then adding 105 to D gives (22·105∓105)/105=21 or 23 according to the current parity. The ±105 and outer-product checks below use integer charges, not numerical eigenvalues.

## Replay

Use the last-gap graph as in [the deeper seam replay](https://github.com/eliottcassidy2000/math/blob/764b29bf412c3689d38bac33b9030456e14c6b2d/research/shannon-gilbreath-depth-four-five-wheel-mandatory-seams.md). The state code is u·10^d plus the packed gaps. A threshold of zero means that every displacement in the compatible class already realizes the affine formula, including a possible empty path.

```js
const laps=(d,R)=>{
const W=105,mod=x=>(x%W+W)%W,gcd=(a,b)=>b?gcd(b,a%b):a,unit=x=>gcd(mod(x),W)===1,B=10**d,B0=B/10;
const D=a=>{while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0];};
const G=new Map();
function seed(u,a,key){if(a.length===d){const k=D(a);if(k%3!==R)return;const edges=[];for(let b=1;b<=9;b++)if(unit(u+b)){const e=D([...a.slice(1),b]);if(e%3===R&&e!==k)edges.push([mod(u+b)*B+(key%B0)*10+b,b]);}G.set(u*B+key,edges);return;}
for(let b=1;b<=9;b++)if(unit(u+b))seed(mod(u+b),[...a,b],key*10+b);}
for(let u=0;u<W;u++)if(unit(u))seed(u,[],0);
let I=new Map(),L=new Map(),stack=[],on=new Set(),c=0,groups=[];
function go(v){I.set(v,c);L.set(v,c++);stack.push(v);on.add(v);for(let [w]of G.get(v)){if(!I.has(w)){go(w);L.set(v,Math.min(L.get(v),L.get(w)));}else if(on.has(w))L.set(v,Math.min(L.get(v),I.get(w)));}if(L.get(v)===I.get(v)){let arr=[],w;do{w=stack.pop();on.delete(w);arr.push(w);}while(w!==v);if(arr.length>1)groups.push(arr);}}
for(let v of G.keys())if(!I.has(v))go(v);
const result=groups.map(a=>{const V=new Set(a),E=a.flatMap(v=>G.get(v).filter(([w])=>V.has(w)).map(([w,d])=>[Math.floor(v/B),d])),seams=[...new Set(a.map(v=>Math.floor(v/B)))].sort((a,b)=>a-b).filter(r=>E.every(([u,d])=>mod(r-u)===0||mod(r-u)>=d));let m=0;
for(let x=0;x<11;x++){let j=0;while(j<12&&!seams.some(r=>(r+x+j*105)%11===0))j++;m=Math.max(m,j);}
return [a.length,E.length,seams,m];});
return {B,G,groups,result};
};

const transfers=function(laps,d){
const {B,G,groups}=laps(d,0),J=1e7;let out=[];for(let V of groups){let idx=new Map(V.map((v,i)=>[v,i])),n=V.length,period=d===4?210:105,cells=d===4?44:d===5&&n===66?19:18,nu=d===4?22:d===5&&n===66?19:6,de=d===4||d===5&&n===66?105:35;
let M=n*(period/105),E=Array.from({length:M},()=>[]),A=Array.from({length:M},(_,i)=>new Int32Array(M).fill(J)),D=Array.from({length:M},()=>new Int32Array(M).fill(J));for(let i=0;i<M;i++){A[i][i]=D[i][i]=0;let c=i%n,w=i>=n,phase=Math.floor(V[c]/B);
for(let [v,g] of G.get(V[c]))if(idx.has(v)){let q=idx.get(v)+(period===210?(w^+(phase+g>=105))*n:0),a=nu*g-de;E[i].push([q,g,a]);if(a<A[i][q]||a===A[i][q]&&g<D[i][q]){A[i][q]=a;D[i][q]=g;}}}
for(let k=0;k<M;k++)for(let i=0;i<M;i++)if(A[i][k]!==J)for(let j=0;j<M;j++)if(A[k][j]!==J){let a=A[i][k]+A[k][j],b=D[i][k]+D[k][j];if(a<A[i][j]||a===A[i][j]&&b<D[i][j]){A[i][j]=a;D[i][j]=b;}}
let crit=new Set;for(let i=0;i<M;i++){if(A[i][i]!==0)throw "negative";for(let [v,g,w] of E[i])if(w+A[v][i]===0){crit.add(i);crit.add(v);}}
for(let i of crit){let b=J;for(let [j,g,w] of E[i])if(w+A[j][i]===0)b=Math.min(b,g+D[j][i]);if(b!==period)throw [d,i,b];}
let C=[...crit],Z=Array.from({length:M},()=>new Int32Array(M).fill(J));let maxConn=0,maxCharge=0,mn=J,mx=-J,pot=A[0];
for(let i=0;i<M;i++)for(let j=0;j<M;j++){let a=J,b=J;for(let k of C){let t=A[i][k]+A[k][j],u=D[i][k]+D[k][j];if(t<a||t===a&&u<b){a=t;b=u;}}
Z[i][j]=a;maxConn=Math.max(maxConn,b);mn=Math.min(mn,a);mx=Math.max(mx,a);maxCharge=Math.max(maxCharge,a+pot[i]-pot[j]);}
let E0=E.map((row,i)=>crit.has(i)?[]:row.filter(([j])=>!crit.has(j)).map(([j,g,w])=>[j,g,w+pot[i]-pot[j]])),all=E0.flat();if(all.some(x=>x[2]<0))throw "potential";
let visited=new Set,temp=new Set,order=[];function dfs(i){if(visited.has(i))return;if(temp.has(i))throw "cycle0";temp.add(i);for(let [j,g,w] of E0[i])if(!w)dfs(j);temp.delete(i);visited.add(i);order.push(i);}
for(let i=0;i<M;i++)if(!crit.has(i))dfs(i);order.reverse();let dp=Array.from({length:maxCharge},()=>new Int32Array(M).fill(-1)),avoid=-1;
if(dp.length){for(let i of order)dp[0][i]=0;for(let w=0;w<dp.length;w++)for(let i of order)if(dp[w][i]>=0){let b=dp[w][i];avoid=Math.max(avoid,b);for(let [j,g,c] of E0[i])if(w+c<dp.length)dp[w+c][j]=Math.max(dp[w+c][j],b+g);}}

const cutoff=Math.max(maxConn,avoid+1),phases=V.map(v=>Math.floor(v/B));let lastBad=-1,witness=null,parityDiff=0,delta=new Set(),errs=0;
const byPhase=Array.from({length:105},()=>[]);for(let j=0;j<n;j++)byPhase[phases[j]].push(j);
for(let i=0;i<n;i++){
if(period===210)for(let j=0;j<n;j++){if(Z[i][j]!==Z[i][j+n])parityDiff++;delta.add(Z[i][j]-Z[i][j+n]);}
let table=Array.from({length:cutoff},()=>new Int32Array(M).fill(J));table[0][i]=0;
for(let d=0;d<cutoff;d++){let row=table[d];for(let j=0;j<M;j++)if(row[j]!==J)for(let [k,g,w] of E[j])if(d+g<cutoff)table[d+g][k]=Math.min(table[d+g][k],row[j]+w);
const p=(phases[i]+d)%105,f=period===210?(Math.floor((phases[i]+d)/105)%2)*n:0;
for(let jj of byPhase[p]){let j=jj+f;if(row[j]!==Z[i][j]){errs++;if(d>lastBad){lastBad=d;witness=[V[i],V[jj],d,row[j],Z[i][j]];}}}
}}
let rank1=null;if(period===210){let S=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>Math.sign(Z[i][j+n]-Z[i][j])));rank1=S.every((v,i)=>v.every((s,j)=>s===S[i][0]*S[0][j]*S[0][0]));}
out.push({n,period,cells,crit:crit.size,mn,mx,maxConn,maxCharge,avoid,cutoff,sharp:lastBad+1,witness,parityDiff,delta:[...delta].sort((a,b)=>a-b),rank1});
}return out;};
for (const [d,expected] of [[3,[54,54,121,121]],[4,[382]],[5,[0,142,142]]]) {
  const R=transfers(laps,d);
  if (R.map(x=>x.sharp).sort((a,b)=>a-b).join()!==expected.join()) throw Error("sharp");
  if(d===4 && (R[0].parityDiff!==26244 || R[0].delta.join()!=="-105,105" || !R[0].rank1)) throw Error("wrap");
}
```

The [mod-11 mask replay](https://github.com/eliottcassidy2000/abstract-structures/blob/403f41cead226956705e19b9518fe850bb37c2b3/abstract-concepts/gilbreath-depth-three-cap-nine-mod11-recurrent-masks.md) keeps possible phases instead of shortest charges. The [clock-vs-cokernel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) warns not to identify the return period with its internal readout; depth four gives 21/23 where the leading slope alone gives 22. The [marked Cartesian parity coupling](https://github.com/eliottcassidy2000/math/blob/347a67b96a72ea16928c7bae27bdd77db43097e8/research/weil-opposite-star-cross-parity-walsh-channel.md) splits source and target parity in another finite model. These results concern unconstrained interior sections before fine sieve crossings, not actual consecutive-prime attainment or the full prime-2 wall.
