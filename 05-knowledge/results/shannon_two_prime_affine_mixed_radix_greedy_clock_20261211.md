# The two-prime affine clock has a greedy exact optimum

The [prime-rail matching reduction](kaczynski_mixed_radix_affine_prime_rail_matching_20261211.md) and [two-prime squarefree overlap forest](https://github.com/eliottcassidy2000/math/commit/24c1e75b7e90e04a6672c5f07a3d01f5aa4d0113) simplify further: with at most two primes and nondecreasing exponents on each rail, the optimum can be found by a single scan of the carry positions. No matching search is needed. Nondecreasing higher powers, not just squarefree radices, are allowed. This counts physical changes after affine recoding and is not a statement about arbitrary nonlinear Gray recoding.

Write q_j for the sequence of radices, and let w_j count ticks whose active carry reaches exactly digit j. Then w_k=q_k at the top digit and w_j=(q_j−1)∏_(i>j)q_i for j<k. Therefore
```
w_j ≥ Σ_(i>j) w_i.
```
An alignment between the two prime rails saves exactly one physical flip per tick on every carry where it is active. At a given j its unique possible pair is the current phase of each rail (ignore a not-yet-active rail).

## Greedy rule

Start with the separate-rail cost. Each phase is unpaired. For each ordered exponent pair (a,b), give it a capacity equal to the number of shared physical digits of radix p^a r^b. Scan j from earliest to latest.

* If both rails are active and their phase pair was already selected, save w_j.
* Otherwise, if neither phase is paired and the pair's exponent type has remaining capacity, select it, decrement that capacity and save w_j.
* Otherwise save nothing.

The selected phase pairs form a matching. Their per-type capacities are necessary and sufficient: assign them injectively to the shared slots of that exponent pair, then complete a permutation independently for each prime within each exponent type. The completion may add alignments, but cannot remove any selected ones. For an unselected pair that the scan already rejected, a previously occupied endpoint or exhausted type capacity cannot be undone, so the completion cannot improve a rejected position without breaking a selected earlier one. Conversely any affine optimum can be sparsified to these type-wise rail permutations by the earlier determinant argument.

The greedy sequence is lexicographically maximum among binary saving profiles: retain every earlier accepted pair, and at each position accept the first feasible new one. Feasibility is just the matching-and-capacity test already described, with no constraint on later choices. If another profile first differs by losing the greedy saving at j, it can gain at most the total weight of all subsequent carries. The displayed inequality gives optimum weighted saving. If some radix is 2, weights can tie; the theorem does not assert that every optimum must be greedy.

Space and the number of decisions are linear in the number of digits, given the primary factorizations (large-integer arithmetic still has its bit cost). For (2,3,6), the early match saves 12 ticks, giving 42 changes. For (2,3,6,36), the only early compatible shared exponent type is (1,1), giving 1,476 flips on 1,296 ticks. This typed higher-power case distinguishes the result from the squarefree forest formulation. With three or more primes the saving can exceed one per tick, so the binary lexicographic dominance argument no longer applies as stated.

## Exact replay

Compare the greedy answer with all type-valid permutation pairs for 363 squarefree words and 210 further nondecreasing prime-power examples, 573 in total.
```javascript
const run=()=>{
const exps=(q,p)=>{let e=0;while(q%p===0){q/=p;e++;}return e;};
function data(rad){
 const k=rad.length,ph=[[],[]],active=[];let cur=[-1,-1],w=[];
 for(let j=0;j<k;j++){for(let z=0;z<2;z++){let e=exps(rad[j],[2,3][z]);if(e){cur[z]=j;ph[z].push([j,e]);}}active.push([...cur]);w.push(j===k-1?rad[j]:(rad[j]-1)*rad.slice(j+1).reduce((a,b)=>a*b,1));}
 let cap={};for(let q of rad){let t=exps(q,2)+','+exps(q,3);if(q%6===0)cap[t]=(cap[t]??0)+1;}
 return {k,ph,active,w,cap};
}
function greedy(rad){let {k,active,w,cap}=data(rad),used=[new Set(),new Set()],keep=new Set(),save=0;
 for(let j=0;j<k;j++){const [a,b]=active[j];if(a<0||b<0)continue;let h=a+','+b,T=exps(rad[a],2)+','+exps(rad[b],3);
 if(!keep.has(h)&&!used[0].has(a)&&!used[1].has(b)&&cap[T]>0){keep.add(h);used[0].add(a);used[1].add(b);cap[T]--;}
 if(keep.has(h))save+=w[j];}
 return w.reduce((s,x,j)=>s+x*active[j].filter(k=>k>=0).length,0)-save;
}
function brute(rad){let {ph,active,w}=data(rad),K=ph.map(P=>{let ans=[],r={};function dfs(j,S){if(j===P.length){ans.push({...r});return;}let [i,e]=P[j];for(let [h,t] of P)if(e===t&&!S.has(h)){S.add(h);r[i]=h;dfs(j+1,S);S.delete(h);}}dfs(0,new Set());return ans;});
 let min=Infinity;for(const u of K[0])for(const v of K[1])min=Math.min(min,w.reduce((s,x,j)=>{let [a,b]=active[j];return s+x*new Set([u[a],v[b]].filter(z=>z!==undefined)).size;},0));return min;}
let tested=0;function rec(A,n){if(A.length===n){if(greedy(A)!==brute(A))throw Error(A);tested++;return;}for(const q of [2,3,6])rec([...A,q],n);}
for(let n=1;n<=5;n++)rec([],n);
let seed=371;const rnd=m=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return(seed>>>0)%m;};
for(let i=0;i<210;i++){let A=[],last=[1,1];for(let j=0;j<1+i%5;j++){let u=rnd(3)+1,v=1;for(let k=0;k<2;k++)if(u>>k&1){last[k]=Math.max(last[k],1+rnd(2));v*=[2,3][k]**last[k];}A.push(v);}if(greedy(A)!==brute(A))throw Error(A);tested++;}
return {tested,examples:[[2,3,6],[2,3,6,6],[2,3,6,36],[3,2,6,6],[6,6,3,2]].map(a=>[a,greedy(a)])};};
console.log(run());
```
