# The optimal three-dimensional gap mask is a plane partition, not a spheroid

On the actual prefix through **84,047**, the earlier [geometric shape comparison](https://github.com/eliottcassidy2000/math/blob/d34af82cceea3fd52df36f6146c05d0d49e4b220/research/fermat_gilbreath_pascal_geometry_exact_rank_and_young_cap_20261214.md) obtained the 35 late paid drivers needed for the 72-gap cap with 69 spherical cells or 71 spheroidal cells. The optimal coordinatewise ideal in the same **8×8×8** frame has exactly **52 cells**. All cells are marked Rule 90 Pascal readouts. This is an exact calibrated mask on one real prefix, not a universal gap bound.

The archive's named observations are the [rank and Young-mask card](https://github.com/eliottcassidy2000/abstract-structures/blob/eefe653d7f35b2187c37df8b3e33d81fc3068ca6/abstract-concepts/pascal-shape-rank-young-gap-certificates.md) and [wheel continuation/Pareto pruning](https://github.com/eliottcassidy2000/math/blob/004e7ca3ede890dde810b81df697f1ed88a4d374/research/gilbreath_wheel_chain_pareto_and_symbolic_radius_inverse_20261214.md). The common move is to minimize over all previous states that can continue into the current state, without examining every pair of states. The order here is inclusion of Ferrers masks, not numerical wheel phase.

## Exact dynamic program via the superset minimum on the Young lattice

Slice a lower ideal in [b]×[b]×[d] at fixed z. Its planar slices S_z are Young diagrams within the b-square, nested S_0 ⊇ S_1 ⊇ … . Conversely every such sequence is a lower ideal. With supplied nonnegative integer payment a_z(x,y) let A_z(S) be the sum on a slice. If C_z(S,k) is minimum cumulative cell cost through z, exact current slice S, and total payment at least k, then
\[
 C_z(S,k)=|S|+\min_{T\supseteq S} C_{z-1}(T,\max(0,k-A_z(S))).
\]
The initial empty accumulated mask has a dummy preceding *full* allowable slice of cost zero for k=0 and infinite cost for k>0. Every physical cell is charged only in its own actual slice.

For each k, the minimum over all T⊇S is computed by a single pass over the cover graph of planar ideals from large to small. Initialize at C_(z−1)(T,k) and propagate every value to all diagrams formed by deleting one exposed corner. Every containing diagram reaches exactly those diagrams contained in it; no noncontaining diagram can reach S. This is the min-analogue of a digital zeta transform, on a different poset from the Pascal input transform. There are binom(2b,b) planar ideal states and at most b downward edges per state. With target K the work is O(d b(K+1) binom(2b,b)) arithmetic/comparison operations plus slice payments, not quadratic in the number of ideal states. A row-prefix sum supplies each slice payment in O(b). For backtracking, keep the arg-min from the cover pass and the remaining lower payment. Arbitrary nonnegative cell costs work by replacing |S| with the cost of S in its slice; neither a homogeneous tape nor an integer-rounded ellipsoid is assumed.

## Actual mask and an obstruction to scalar prices

Using the same odd-prime parity tape and late dyadic block as the earlier audit, the optimal slices for the 35-payment target have nonzero rows
\[
 z=0:(8,8,4,4,4,3),\quad
 z=1:(8),\quad z=2:(8),\quad z=3:(5).
\]
All later slices vanish. These sizes sum to 52, and the exact paid count is 35. The proof examines all 12,870 planar states in the 8-square and thereby all nested configurations, without enumerating each plane partition. A separate explicit enumeration validated 370 target checks in small two- and three-side cubes.

The optima for at least 34, 35, 37 paid drivers are **50, 52, 54**. In particular simply putting a price λ≥0 on each paid driver and minimizing (#cells − λ·#paid), a single closure/min-cut objective, cannot retrieve this particular 35-target optimum. Its 52-cell solution has exactly 35 paid. To beat the 50-cell solution for 34 (which must have exactly 34), it needs λ≥2. To beat the 54-cell solution for at least 37, it needs λ≤1. Thus the 35 point is unsupported even though every mask is an order ideal. Retaining the quota coordinate is essential in this example. It is not a hardness claim for any fixed class of prime charts.

At fixed calibrated output shape the raw lane cost falls from 16·69=1104 individual prime-label bits to 16·52=832. This does not price the work of learning the shape, proving the final small suffix inequalities, or knowing the next gap is ≤72. All-cap certification on this prefix still needs the separately checked exact late drivers as in the previous note; the new optimum strengthens only the selected late parity read.

## Replay

Run the following JavaScript; it uses the actual 8192-prefix labels and independently checks each transformed lane against the full absolute-difference edge before doing the quota dynamic program.

```js

function optimal3(cube,b,target) {
 const rad=b+1, pow=new Array(b).fill(1);for(let i=1;i<b;i++)pow[i]=pow[i-1]*rad;
 const states=[];
 function gen(y,cap,L,size,key){if(y===b){states.push({L:L.slice(),size,key});return;}for(let k=0;k<=cap;k++){L.push(k);gen(y+1,k,L,size+k,key+k*pow[y]);L.pop();}}
 gen(0,b,[],0,0);states.sort((x,y)=>y.size-x.size);const m=states.length, map=new Map(states.map((s,i)=>[s.key,i]));
 const w=target+1, INF=1<<28;
 const kids=states.map(s=>s.L.flatMap((k,i)=>k>(s.L[i+1]??0)?[map.get(s.key-pow[i])]:[]));
 let dp=new Int32Array(m*w);dp.fill(INF);dp[0]=0;const back=[];
 for(let z=0;z<b;z++){
  const down=dp.slice(), pred=new Int32Array(m*w);for(let i=0;i<m;i++)for(let k=0;k<w;k++)pred[i*w+k]=i;
  for(let i=0;i<m;i++)for(const j of kids[i])for(let k=0;k<w;k++)if(down[j*w+k]>down[i*w+k]){down[j*w+k]=down[i*w+k];pred[j*w+k]=pred[i*w+k];}
  const sums=[];for(let y=0;y<b;y++){const p=[0];for(let x=0;x<b;x++)p.push(p.at(-1)+cube[x+b*y+b*b*z]);sums.push(p);}
  const pay=states.map(s=>s.L.reduce((a,k,i)=>a+sums[i][k],0));
  dp=new Int32Array(m*w);
  for(let i=0;i<m;i++)for(let k=0;k<w;k++){let kk=Math.max(0,k-pay[i]);dp[i*w+k]=down[i*w+kk]+states[i].size;}
  back.push({pred,pay});
 }
 let best=0;for(let i=1;i<m;i++)if(dp[i*w+target]<dp[best*w+target])best=i;
 const size=dp[best*w+target]; if(size>=INF)return null;let k=target, shape=[], got=0;
 for(let z=b-1;z>=0;z--){shape.unshift(states[best].L);const p=back[z].pay[best];got+=p;k=Math.max(0,k-p);best=back[z].pred[best*w+k];}
 return {states:m,size,paid:got,shape};
}

const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];
let D=[],last=p.slice(1,N+1).map((x,i)=>x-p[i]);
for(let t=0;last.length>1;t++){D.push(last.at(-1));const nxt=[];for(let j=0;j<last.length-1;j++)nxt.push(Math.abs(last[j+1]-last[j]));last=nxt;}D.push(last[0]);
for(let u=0;u<L;u++)if(row[u]!==((D[h*L+u-1]/2)&1))throw Error("not the actual folded block");
const G=Math.max(...p.slice(1,N+2).map((q,i)=>q-p[i]));


const hits=[34,35,37].map(k=>optimal3(row,8,k));if(hits.map(x=>x.size).join()!=="50,52,54")throw Error("frontier");
if(hits[1].paid!==35||p[N]!==84047)throw Error("witness");
console.log(hits);

```
