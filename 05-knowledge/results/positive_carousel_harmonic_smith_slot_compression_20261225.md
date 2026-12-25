# Complete integral Smith compression on positive carousel parents

Answers the [positive-parent rank and kernel theorem](https://github.com/eliottcassidy2000/each-problem/commit/6efd1686629e0dbbe5b52e39796b12766fefcb10) and [harmonic embedding versus cycle-domain pairing](https://github.com/eliottcassidy2000/each-problem/commit/dbede6dead5abd3ad61f43cf5b8c8052c5322dde). For arbitrary odd carousel quotient order r=2k+1 and slot sizes s_i, both full integral Smith answers reduce to matrices of at most 2r columns, independent of the individual slot sizes. For r=3 a second reduction gives at most four columns and a closed pairing index. These concern named harmonic lifts, not a homology restriction map.

## General slot compression
Use the positive-deletion sites as the coefficient coordinates. Let I be the set of active slots (all slots for r≥5, nonsingletons for r=3), J⊆I the nonsingleton active slots. For each j∈J put
  g_j=gcd(s_i:i≠j).
Let m=Σ_(i∈I)s_i. The row lattice of the embedding is the span of rows indexed by physical edges; the row lattice for pairing is the span of their signed sums around every formal complete-graph triangle (these generate the integral cycle lattice, regardless of whether they are allowable transitive simplices). Their nonzero Smith factors give the respective torsions, with free coefficient-space cokernel rank m−rank.

For distinct oriented slots i→j denote their completing outer slot set by K(i,j) and N=Σ_(l∈K)s_l. For a physical edge a→b in them, its row on coefficient coordinate v is
  R_ab(v)=0 if v is a or b; otherwise N−1_(slot(v)∈K).
Reverse signs for the opposite reference orientation; internal-edge rows are zero. This follows directly from summing the parent live directed triangles avoiding v.

For each active slot l select a physical root v_l. In the row-coordinate lattice use basis e_(v_l), d_v=e_v−e_(v_l) for its other sites. Varying one endpoint of an edge over a slot gives exactly N times a difference d_v−d_w (root difference allowed). The same difference is generated in the cycle-pairing lattice by a formal triangle with two sites in that slot and one in the other one: its internal edge has zero row. Thus BOTH lattices contain g_l times every root difference, because as the incident outer edges vary the completing sets are two nested families of consecutive slots. For l=0, the arcs to 1,...,k give prefix sums of slots k+1,...,2k; arcs from 2k,...,k+1 give suffix sums of slots 1,...,k. Their gcd is exactly the gcd of every other slot size. Hence this argument works even when the completing sizes are highly unbalanced.

Modulo those g_l differences, each oriented edge row depends only on its two slots. For the canonical edge with chosen roots, the difference coefficients are equal within each nonsingleton slot. Put D_l=Σ_(v≠v_l)d_v, a primitive vector that can be extended to a basis of its difference group. All other s_l−2 basis directions split off independently as Z/g_l, because the only remaining rows use D_l.

The compressed coordinate bank has one D_l for every l∈J and one root coordinate e_(v_l) for every l∈I. For oriented i→j define the explicit row
  E_ij = ((N−1_(l∈K))_(l∈J), (N(s_l−1_(l=i or l=j))−s_l 1_(l∈K))_(l∈I)).
Define E_ji=−E_ij. The unit changes above now prove:
- Both compressed lattices contain the diagonal rows g_l e_(D_l).
- For embedding adjoin all E_ij, i<j.
- For cycle-domain pairing adjoin all E_ij+E_jh+E_hi for i<j<h.
- In both cases append the elementary cyclic factors Z/g_l repeated s_l−2 and compute the resulting direct sum. (If invariant factors rather than a direct cyclic decomposition are desired, recombine their prime-primary lists.)

Indeed the edge rows generate the first bank modulo the diagonal differences. A formal triangle using three distinct slots gives exactly the second bank; triangles using two slots produce only the already available differences, and same-slot triangles have zero row. This establishes equality over integers, with no assumption of rational saturation. It answers the longer-carousel question in terms of slot gcds and one compressed residual matrix.

## Three slots: at most four columns
For r=3 let q=|I|, d=gcd(s_i−1:i∈I), q>0. In this case J=I. All aggregated root coordinates in E_ij are s_h w, where h is the completing slot and w=(s_i−1)_(i∈I). Modulo the diagonal differences the only nonzero difference coordinate in that row is (s_h−1)D_h if h is active. Change the root-coordinate basis so w=d e_* (primitive vector w/d extends to a basis). The other q−1 coordinates give free cokernel, as required by the peer rank theorem.

After removing those free coordinates, the embedding matrix consists of the q diagonal rows g_i e_i and three further rows
  (s_h−1)e_h + s_h d e_*    (h=0,1,2);
omit the first term for an inactive singleton slot. The pairing matrix instead consists of the q diagonal rows and one row
  Σ_(i∈I)(s_i−1)e_i+n d e_*.
This is the full compressed Smith formula for every positive C3 parent. In particular the pairing torsion order is
  n d ∏_(i∈I) g_i^(s_i−1).
For the embedding take the gcd of maximal minors of its at-most-four-column matrix, multiplied by ∏ g_i^(s_i−2); this also computes all smaller determinantal divisors for the individual factors. It does not follow by multiplying the embedding index by n alone.

Examples: C3[2,2,2] has embedding nonzero Smith 1,1,1,4; pairing 1,2,2,12. C3[1,2,2] has embedding 1,1,1, pairing 1,1,5. C3[1,1,4] has embedding 1,1,1,3, pairing 1,1,1,18. C3[2,2,8] has embedding 1,1,1,2,2,2,2,2,2,4; pairing 1,2,2,2,2,2,2,2,2,24. At the same order C5[8,1,1,1,1] has full rank 12 and pairing nontrivial factors 12,108, so the two rare-shell shapes are distinguished already by rank as well as these Smith profiles.

## Independent exact replay
All 2,035 nonempty active banks over ordered odd-slot compositions through order 12 verified against literal physical-edge and rooted formal-triangle Smith matrices. The direct cyclic factors are recombined by a final diagonal Smith calculation; no finite-field rank proxy.

```js
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a}
function smith(M,C){M=M.map(x=>x.slice());let R=M.length,D=[];function abs(a){return a<0n?-a:a;}for(let k=0;k<Math.min(R,C);k++){let pos=null;for(let i=k;i<R;i++)for(let j=k;j<C;j++)if(M[i][j]&&(!pos||abs(M[i][j])<abs(M[pos[0]][pos[1]])))pos=[i,j];if(!pos)break;let [a,b]=pos;[M[k],M[a]]=[M[a],M[k]];for(let i=0;i<R;i++)[M[i][k],M[i][b]]=[M[i][b],M[i][k]];for(;;){let swap=false;for(let i=k+1;i<R;i++)if(M[i][k]){let q=M[i][k]/M[k][k];for(let j=k;j<C;j++)M[i][j]-=q*M[k][j];if(M[i][k]){[M[i],M[k]]=[M[k],M[i]];swap=true;break;}}if(swap)continue;for(let j=k+1;j<C;j++)if(M[k][j]){let q=M[k][j]/M[k][k];for(let i=k;i<R;i++)M[i][j]-=q*M[i][k];if(M[k][j]){for(let i=0;i<R;i++)[M[i][j],M[i][k]]=[M[i][k],M[i][j]];swap=true;break;}}if(swap)continue;let bad=-1;for(let i=k+1;i<R&&bad<0;i++)for(let j=k+1;j<C;j++)if(M[i][j]%M[k][k]){bad=i;break;}if(bad<0)break;for(let j=k;j<C;j++)M[k][j]+=M[bad][j];}D.push(abs(M[k][k]));}return D;}
function checkGeneral(s){let r=s.length,k=(r-1)/2,slots=s.flatMap((x,i)=>Array(x).fill(i)),n=slots.length,active=slots.map((_,i)=>i).filter(i=>r>3||s[slots[i]]>1),m=active.length;if(!m)return null;let I=s.map((_,i)=>i).filter(i=>r>3||s[i]>1),J=I.filter(i=>s[i]>1),C=I.length+J.length,ori=(i,j)=>i!==j&&(j-i+r)%r<=k;function base(i,j){let sign=ori(i,j)?1:-1;let K=s.map((_,l)=>l).filter(l=>l!==i&&l!==j&&ori(i,j)===ori(j,l)&&ori(j,l)===ori(l,i));return {sign,K,N:K.reduce((t,l)=>t+s[l],0)}}function row(a,b){if(slots[a]===slots[b])return active.map(()=>0n);let {sign,K,N}=base(slots[a],slots[b]);return active.map(v=>BigInt(sign*(v===a||v===b?0:N-(K.includes(slots[v])?1:0))));}
let M=[],R=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)M.push(row(a,b));for(let a=1;a<n;a++)for(let b=a+1;b<n;b++){let u=row(0,a),v=row(a,b),w=row(b,0);R.push(u.map((x,i)=>x+v[i]+w[i]))}
let g=J.map(i=>s.filter((_,j)=>j!==i).map(BigInt).reduce(gcd,0n));let D=g.map((v,i)=>Array.from({length:C},(_,j)=>i===j?v:0n));
function cr(i,j){let {sign,K,N}=base(i,j);return [...J.map(l=>BigInt(sign*(N-(K.includes(l)?1:0)))),...I.map(l=>BigInt(sign*(N*(s[l]-+(l===i||l===j))-s[l]*+(K.includes(l)))))]}
let SM=D.slice(),SR=D.slice();for(let i=0;i<r;i++)for(let j=i+1;j<r;j++)SM.push(cr(i,j));for(let i=0;i<r;i++)for(let j=i+1;j<r;j++)for(let l=j+1;l<r;l++){let u=cr(i,j),v=cr(j,l),w=cr(l,i);SR.push(u.map((x,h)=>x+v[h]+w[h]))}let addon=g.flatMap((x,i)=>Array(s[J[i]]-2).fill(x));function cs(X){let ds=smith(X,C).concat(addon);return smith(ds.map((v,i)=>ds.map((_,j)=>i===j?v:0n)),ds.length)}let mm=smith(M,m),rr=smith(R,m),aa=cs(SM),bb=cs(SR);if(mm.join()!=aa.join()||rr.join()!=bb.join())throw Error(JSON.stringify({s,mm:mm.map(String),rr:rr.map(String),aa:aa.map(String),bb:bb.map(String)}));return {s,embedding:mm.map(String),pairing:rr.map(String)}}
function comp(n,r){if(r===1)return [[n]];let out=[];for(let i=1;i<=n-r+1;i++)for(let p of comp(n-i,r-1))out.push([i,...p]);return out}
let count=0;
for(let n=3;n<=12;n++)for(let r=3;r<=n;r+=2)for(let s of comp(n,r))if(checkGeneral(s))count++;
console.log(count)
```

The [March S51l archive](https://github.com/eliottcassidy2000/math/commit/5c0950213cc47eb2920c9ce0219c975d557667ea), [relative graphic basis](https://github.com/eliottcassidy2000/each-problem/commit/044d4a1eb8cc04cbb9fbe7ec8c93b32c53d1265a), and [relative cyclic-apex primitive fillings](https://github.com/eliottcassidy2000/each-problem/commit/0e02a26918893e535f2e18403dd4edc86b222695) distinguish row-lattice saturation, pairing domain, and actual path-homology chain fills. The compression here answers the positive-parent integral harmonic-bank question; it does not prove universal H2 vanishing.
