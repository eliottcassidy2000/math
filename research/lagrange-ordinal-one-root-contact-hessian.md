# Exact one-root interactions in ordinal tournament arrays

The [contact matroid](https://github.com/eliottcassidy2000/each-problem/commit/0ff8843ea010030e56b2eecf079ae783dd984252) bounds which module switches may interact and asks for sharper physical restrictions. On an ordinal array a full signed formula determines every mixed pair, and the Hamilton matrix across any clean module boundary has rank at most two.

Let modules M_1→⋯→M_m have internal bit states with the same complete ordered path-cover counts, and fix one exceptional root x and its arcs. In module i write h_i for its Hamilton count and Q_i for its ordered two-piece cover count with empty pieces permitted. The two states agree on both. Write E_i for the full-module path count with end pointing to x, S_i for the full-module path count with start beaten by x, A_i for the sum of E_i(L)H_i(M_i−L) over all subsets, and B_i for the analogous sum with S_i(L). Here E_i(L),S_i(L) are the marked subpath counts; an empty guarded piece contributes zero.

For i<j let Δ denote state 1 minus state 0, and let Δ_ij denote the two-variable mixed finite difference. Then

    Δ_ij H =
      (ΔE_i)(ΔS_j) ∏_(ell≠i,j) h_ell
      + (ΔB_i)(ΔA_j) (∏_(ell<i or ell>j) h_ell)(∏_(i<ell<j) Q_ell).

A contributing path must touch both switch modules directly at its single root; otherwise at least one variable affects only unmarked pieces with common cover profiles. Before and after x, module indices increase. If the path enters x from i and exits toward j, no module is split between the sides; i and j have marked full paths. If it enters from j and exits toward i, i and j each have one guarded piece and one freely allocated complementary part, possibly empty; interior modules have two freely allocated parts. This exhausts the pairs of occupied root slots. All third and higher differences are zero by the same two-slot argument.

Let p_i=∏_(ell≤i)(Q_ell/h_ell), p_0=1, and H_* =∏ h_ell. These denominators are nonzero. Across a cut t, i≤t<j, divide the pair formula by H_* to get the sum of two outer products:

    (ΔE_i/h_i)(ΔS_j/h_j)
      + ((ΔB_i/h_i)/p_i)((ΔA_j/h_j)p_(j−1)).

Thus rank≤2 over Q across every clean cut. This is not a rank bound on the entire symmetric Hessian nor on non-ordinal or multi-root arrays.

## Matchable, but no joint response

Use the original seven-site C/D pair (lex edge masks 568/696, root outgoing mask 53) in both of two ordinal modules. The named contacts are nonuniform, so a pair injects into the two root slots. Nevertheless Δ(E,S,A,B)=(-1,0,0,3) for both modules, and both terms of the pair formula vanish. Exact counts (00,01,10,11) are (410445,411051,412729,413335): both individual switches matter, but the mixed interaction is exactly zero. Repeating this pair creates arbitrarily many individually available module positions with no pair response at this fixed root contact family; we only assert vanishing of all pair responses.

The six-/seven-site pair shows the order is physical. With root outgoing masks 1/53 in corresponding modules, put six-site masks 18/22 before seven-site masks 568/696 and the pair difference is zero. Reverse module order and it is 12. For two six-site modules at outgoing mask 1 the pair difference is 16, so the rank-one backward channel can survive even when the forward channel is zero. These are response identities, not a Hamilton-realizability result for arbitrary prescribed matroids.

Replay: 24 exact whole-board Hamilton counts up to order 15, independently compared with the literal local responses in six two-module arrays.

```js
(() => {
function board(n,g){const a=Array.from({length:n},()=>Array(n).fill(0));let e=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){a[i][j]=g>>e++&1;a[j][i]=1-a[i][j];}return a;}
function bank(A,O){const n=A.length,M=(1<<n)-1;
 function paths(reverse){const f=Array.from({length:M+1},()=>Array(n).fill(0));
 for(let j=0;j<n;j++)f[1<<j][j]=1;
 for(let T=1;T<=M;T++)for(let j=0;j<n;j++)if(T>>j&1)for(let i=0;i<n;i++)if(T>>i&1&&(reverse?A[j][i]:A[i][j]))f[T][j]+=f[T^(1<<j)][i];
 return f;}
 const f=paths(false),g=paths(true),h=f.map(r=>r.reduce((a,b)=>a+b,0));h[0]=1;
 const e=f.map(r=>r.reduce((a,b,j)=>a+((O>>j&1)?0:b),0)),s=g.map(r=>r.reduce((a,b,j)=>a+((O>>j&1)?b:0),0));
 let Q=0,U=0,V=0,D=0;for(let T=0;T<=M;T++){Q+=h[T]*h[M^T];U+=e[T]*h[M^T];V+=s[T]*h[M^T];D+=e[T]*s[M^T];}
 return [h[M],Q,e[M],s[M],U,V,D];}
function hp(A,B,oa,ob){const a=A.length,b=B.length,n=a+b+1,M=(1<<n)-1;
 function arc(i,j){if(i<a&&j<a)return A[i][j];if(i>=a&&i<a+b&&j>=a&&j<a+b)return B[i-a][j-a];if(i===n-1)return j<a?(oa>>j&1):(ob>>(j-a)&1);if(j===n-1)return 1-arc(j,i);return +(i<a);}
 const dp=new Float64Array((M+1)*n);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
 for(let S=1;S<=M;S++)for(let i=0;i<n;i++)if(dp[S*n+i])for(let j=0;j<n;j++)if(!(S>>j&1)&&arc(i,j))dp[(S|(1<<j))*n+j]+=dp[S*n+i];
 return dp.slice(M*n).reduce((a,b)=>a+b,0);}
const P=[board(6,18),board(6,22)],Q=[board(7,568),board(7,696)],out=[];
for(const [L,R,a,b] of [[Q,Q,53,53],[P,Q,1,53],[Q,P,53,1],[P,P,1,1],[P,Q,3,7],[Q,P,1,3]]){
 const diff=(T,o)=>{const p=bank(T[0],o);return bank(T[1],o).map((t,j)=>t-p[j]);};
 const l=diff(L,a),r=diff(R,b);
 const v=[];for(const x of L)for(const y of R)v.push(hp(x,y,a,b));const d=v[3]-v[2]-v[1]+v[0];
 if(d!==l[2]*r[3]+l[5]*r[4])throw Error([l,r,v,d].join());
 out.push({l,r,v,d});}
return out;
})()
```
