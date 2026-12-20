# Noisy reconstruction of the pooled Riesel multiplicity seam

[Euler's noiseless reconstruction result](https://github.com/eliottcassidy2000/math/blob/3dcebd926f4745ac738e1b6447bb1de7f4825526/research/euler-riesel-erasure-mask-exact-threshold-reconstruction.md) leaves depth multisets (0,2), (0,1,2), (0,1,2,2) at critical wheels 24,80,112. The read is whether a phase at dyadic threshold j has a second guard, i.e. [depth ≤j]. All useful thresholds are j=0,1. Distinct physical positions with the same column and valuation are equivalent questions, but there are 2^{a-j-1} of them available. The following results forbid rereading a physical phase and recover the *entire hidden multiplicity*, not just validating a reference word.

## Fixed banks: all fault budgets

With t lies and e announced erasures require distance D=2t+e+1. At periods 80 and112, n=3 or4 uncertain columns respectively. Swapping depths 0 and1 affects only threshold-0 queries at those two columns; swapping 1 and2 affects only threshold-1 queries at those two columns. Let w_i^j be the number of physical questions of threshold j on column i. Thus for each j, every pair must have w_i^j+w_k^j≥D. Conversely this is sufficient: any two distinct depth assignments differ in their threshold-0 set or threshold-1 set, and the symmetric difference of two equal-cardinality sets contains at least two columns. The fixed optimum is therefore
[
2n\lfloor D/2\rfloor+2(n-1)(D\bmod2),\qquad D≤8.
]
For even D every column can use exactly D/2 questions per threshold. For odd D choose one column with floor(D/2) and all others ceil(D/2) on each threshold independently. Sorting weights proves the minimum: if the smallest is a≤D/2, the other n−1 must have at least D−a, so moving a toward floor(D/2) decreases the sum. Capacity at threshold 1 is four, so for D>8 reconstruction is impossible even with every physical bit. This also rules out adaptive reconstruction in that regime: two depth assignments exchanged at a threshold-1 pair differ in exactly eight distinct physical bits and an adversary can erase/split the disagreements.

At period 24 the two words differ on all twelve nonconstant raw bits (two columns, four threshold-0 and two threshold-1 positions each). Any D distinct useful bits suffice, and fewer cannot. The maximum possible distance is 12.

## Adaptive exact worst-case attempts

With available distinct physical copies kept in the state, the budgets are:
```
period       no lies, e=0,1,2     one lie, e=0,1,2     two lies, e=0,1,2    three lies,e=0
24                 1,2,3                  3,4,5                5,6,7                7
80                 3,4,5                  6,7,8                9,10,11             12
112                4,5,6                  7,8,9                11,12,13            15
```
At 112 the adaptive no-erasure optimum is **exactly half the fixed optimum** for each of 1,2,3 silent lies: 7 vs14, 11 vs22, 15 vs30. At 80 those budgets are 6 vs10, 9 vs16, 12 vs22. This is a particularly sharp finite instance of the advantage of repair feedback over fixed redundant copies.

## Exact minimax recurrence

List all distinct permutations of the depth multiset. Keep disjoint masks A_j of possible words having spent exactly j lies. For an answer mask M, replace A_j by (A_j intersect M) union (A_{j−1} minus M); the complementary answer uses the complementary mask. An erasure leaves the masks unchanged and consumes one remaining erasure. Each queried column/threshold increments the used-physical-copy count and may not exceed its capacity. Stop as soon as the union of all remaining masks has at most one candidate.

For pruning, with s remaining nonerased attempts a word in A_j needs a disjoint response ball of size sum_{k=0}^{t−j} binom(s,k) in the future binary transcript tree. This is valid even with feedback: every placement of k lies on the same word gives a different transcript; pad policies until the common depth. First spending all remaining erasures gives the necessary bound on this sphere weight. Enumerating both possible answers and the erasure branch then proves the minimax optima.

```js
const results=(()=>{
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;},choose=(n,k)=>{if(k>n)return 0;let r=1;for(let i=1;i<=k;i++)r=r*(n-i+1)/i;return r;};
function calc(L,a,t,e){
 const P=[];function perm(R,x){if(!R.length){P.push(x);return;}for(let i=0;i<R.length;i++)if(!i||R[i]!==R[i-1])perm(R.slice(0,i).concat(R.slice(i+1)),x.concat(R[i]));}perm(L,[]);
 const n=L.length,F=(1<<P.length)-1,Q=[];for(let i=0;i<n;i++)for(let b=0;b<=1;b++){let m=0;for(let j=0;j<P.length;j++)if(P[j][i]<=b)m|=1<<j;if(m&&m!==F)Q.push({i,b,m,cap:1<<(a-b-1)});}
 let memo=new Map;
 function solve(A,E,r,U){
  let T=A.reduce((s,x)=>s|x,0);if(!T||!(T&(T-1)))return true;if(r<=E)return false;
  let s=r-E,weight=A.reduce((v,x,j)=>v+pc(x)*Array.from({length:t-j+1},(_,k)=>choose(s,k)).reduce((a,b)=>a+b,0),0);if(weight>2**s)return false;
  const key=[A.join(","),E,r,U.join(",")].join(":");if(memo.has(key))return memo.get(key);
  for(let i=0;i<Q.length;i++)if(U[i]<Q[i].cap){
   const m=Q[i].m;let u=U.slice();u[i]++;
   let yes=A.map((x,j)=>(x&m)|((A[j-1]??0)&~m)),no=A.map((x,j)=>(x&~m)|((A[j-1]??0)&m));
   if(!solve(yes,E,r-1,u)||!solve(no,E,r-1,u)||E&&!solve(A,E-1,r-1,u))continue;
   memo.set(key,true);return true;
  }
  memo.set(key,false);return false;
 }
 for(let r=0;r<=20;r++)if(solve([F,...Array(t).fill(0)],e,r,Array(Q.length).fill(0)))return {r,calls:memo.size};
 return {r:null,calls:memo.size};
}
return [[24,[0,2],3],[80,[0,1,2],4],[112,[0,1,2,2],4]].flatMap(([N,L,a])=>[[0,0],[0,1],[0,2],[1,0],[1,1],[1,2],[2,0],[2,1],[2,2],[3,0]].map(([t,e])=>({N,t,e,...calc(L,a,t,e)})));
})();
for(const [N,w] of [[24,[1,2,3,3,4,5,5,6,7,7]],[80,[3,4,5,6,7,8,9,10,11,12]],[112,[4,5,6,7,8,9,11,12,13,15]]])
 if(String(results.filter(z=>z.N===N).map(z=>z.r))!==String(w))throw Error("budget");
```

This separates the old [reflected normalizer topology](https://github.com/eliottcassidy2000/math/blob/4f6994b294c62fe92b5c4378b3a639a5101e95e3/research/riesel-erasure-affine-normalizer-ladders-topology.md) from the bits actually needed to restore valuation depths, and transfers the Gilbreath distinction between physical raw reads and abstract pooled labels. Equal-depth prime identities remain deliberately unobserved. The result does not establish a robust covering bank for all exponents.
