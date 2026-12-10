# A matching-two seam realizes an exact ternary child, not just ternary growth

December 10, 2026. [Shannon's reverse-seam expansion](chan_pak_seam_matching_exact_growth_and_binary_classification_20261210.md) shows that matching number two forces leading base three, but intermediate base-two terms can obscure any exact ternary recursion. They can cancel completely. A seven-vertex backbone with four reverse edges has
    H_m=60·3^m−1    for every m≥0.
Thus inserting a transitive vertex at this fixed cut realizes the exact child 3H+2 repeatedly: 59→179→539→1619→⋯. This is an exact affine chain, not coverage of all the ternary digits.

## Coefficient as an endpoint-weighted matching count

Take the same cut B→A with a reverse bipartite graph E. For a set U of k marked vertices in A, let E_A(U) count ordered covers of A by k+1 paths with distinct prescribed last vertices U on k of the paths (in any one fixed assignment), with the remaining path unrestricted and allowed to be empty. Define S_B(V) with prescribed first vertices of k paths and one additional unrestricted path. These counts do not depend on the order chosen for the marked paths, by permuting their slots.

The number of auxiliary old words using exactly k backward crossings, ignoring how many forward contacts must be filled, is
    N_k = k! sum_(M⊂E matching, |M|=k) E_A(endpoints_A M) · S_B(endpoints_B M).
Fix an ordered matching (a₁,b₁),…,(a_k,b_k). The word consists of k+1 successive stretches B_i A_i. The first k A-stretches must end at their a_i; the last k B-stretches must start at their b_i. Once these marked ordered covers are chosen independently on the two sides, all intervening B→A contacts are allowed in the auxiliary count and the ordered seams reconstruct the word. Distinct choices recover uniquely. In particular the top coefficient at base r+1, where r is matching number, is N_r. This reads the full return-weighted matching count rather than only its maximal size. When both sides are transitive,
    E_A(U)=product_(x∈A−U) [1+#(a∈U later than x)],
    S_B(V)=product_(x∈B−V) [1+#(b∈V earlier than x)].
The free slot and every compatible anchored slot are independent choices for each unmarked vertex; intrinsic transitive order then fixes the paths.

## An exact cancellation example

Let B have transitive order b₀,b₁,b₂ and A have transitive order a₀,a₁,a₂,a₃. The reverse arcs are
    a₀→b₀, a₁→b₀, a₂→b₂, a₃→b₂.
The four maximum matchings all select b₀,b₂ and give S_B=2. The four A weights for endpoint sets {0,2},{0,3},{1,2},{1,3} are 2,4,3,6, summing to 15. Consequently N₂=2!·2·15=60. By the reverse-seam expansion, for m≥1 the count has the form 60·3^m+c₂·2^m+c₁. The first two counts 179 and 539 force c₂=0,c₁=−1. The zero-padding count is checked independently as 59.

```js
function make(n,mask){
 let k=0;const S=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){S[i][j]=(mask>>k++&1)?1:-1;S[j][i]=-S[i][j];}
 return S;
}
function endpoint(S){
 const n=S.length,N=1<<n,dp=new Int32Array(n*N);
 for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
 for(let m=1;m<N;m++)for(let i=0;i<n;i++){let h=dp[m*n+i];
  if(h)for(let j=0;j<n;j++)if(!(m>>j&1)&&S[i][j]>0)dp[(m|1<<j)*n+j]+=h;
 }
 return Array.from(dp.slice(-n));
}
function extra(S,j){
 const n=S.length,T=Array.from({length:n+1},(_,i)=>Array.from({length:n+1},(_,k)=>{
 if(i<n&&k<n)return S[i][k];if(i===k)return 0;if(i===n)return k===j?1:-1;return i===j?-1:1;}));
 return T;
}
const tot=S=>endpoint(S).reduce((a,x)=>a+x,0);
function pad(b,a,edges,m){
const n=a+b+m;const S=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:i<j?1:-1));
for(const [i,j] of edges){const k=b+m+j;S[i][k]=-1;S[k][i]=1;}return S;
}
function match(b,a,e){const A=Array.from({length:b},()=>[]);for(const [i,j] of e) A[i].push(j);const vs=Array(a).fill(-1);function go(i,seen){for(const j of A[i])if(!seen[j]){seen[j]=true;if(vs[j]<0||go(vs[j],seen)){vs[j]=i;return true;}}return false;}
let c=0;for(let i=0;i<b;i++)c+=go(i,Array(a).fill(false));return c;}
const E=[[0,0],[0,1],[2,2],[2,3]];
if(match(3,4,E)!==2)throw Error("matching");
for(let m=0;m<=4;m++)
 if(tot(pad(3,4,E,m))!==60*3**m-1)throw Error("padding count");
```

The rank-two seam does not behave like two additive binary knobs: its intermediate term cancels, leaving a pure ternary child. The proof does not constrain the possible offsets for all nonstar seams or construct both ternary branches from arbitrary parents.

## The opposite ternary digit also occurs

Take B and A both of length four in transitive order, with seams
    a₀→b₀, a₁→b₀, a₃→b₂, a₃→b₃.
The two A endpoint choices contribute weights 4 and 6, and the two B choices contribute 6 and 4. Hence the leading coefficient is 2!·(4+6)·(6+4)=200. The direct counts at m=0,1,2,3 are 201,601,1801,5401. As before the first two positive-padding values force the other two coefficients: the base-two term vanishes and the constant is +1. Thus
    H_m=200·3^m+1   for m≥0,
giving the exact opposite child H↦3H−2. Both digit types occur on infinite fixed-cut chains; nothing in these two examples puts them at the same parent or supplies a full ternary tree.
