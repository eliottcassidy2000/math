# Tie rank is the exact sparsity exponent of a Gilbreath winner mask

This extends the [single-tie endpoint bound](https://github.com/eliottcassidy2000/abstract-structures/blob/1d624b150ad240a9c0740869a3c8db389de46ddb/abstract-concepts/gilbreath-prescribed-winner-mask-density-and-tie-sparsity.md) using the [signed comparison compiler](https://github.com/eliottcassidy2000/abstract-structures/commit/c2b8982966a0bbe04c554e40b1a8093b065c0502).

Fix an m-site winner mask prescribing R, L or T at each absolute-difference cell below the positive gaps. Initialize each gap as the linear row e_(i+1)−e_i. At a cell let a be the right row minus the left row; for R keep a and require a·x>0, for L keep −a and require −a·x>0, for T record a·x=0 and pass the zero row onward. Induction shows this gives precisely the tuples realizing the mask, subject to x_1<…<x_m. Write A for the integer matrix of the recorded tie rows, and r=rank_Q(A). Include dependent or identically zero rows when compiling; they do not count twice.

**Theorem.** In any increasing real pool of P sites the mask occurs in at most binom(P,m−r) subsets. Conversely, for every *realizable* mask and fixed m, the pool {1,…,P} already contains Θ(P^(m−r)) realizing subsets as P→∞. Thus the optimal uniform upper exponent of the fraction is exactly −r, rather than −1 for every mask with a tie.

**Upper bound.** Fix a set of r linearly independent columns in A. The other m−r coordinates determine these r coordinates uniquely on Ax=0, whether or not the result lies in the pool. Deleting those fixed ranks gives an injection into increasing (m−r)-subsets. In particular this does not cost an additional choice of pivot ranks for each realized tuple. Independently marked ties need not have distinct geometric endpoints; matrix rank is the general test.

**Lower bound.** The kernel K of A is rational. Inside K the strict winner inequalities and strict ordering cut out a relatively open cone. A realizing point may be shifted by a common constant and scaled by a positive factor, since all compiled rows have sum zero. Thus the cone contains a relative neighborhood within 0<x_1<…<x_m<1. Pick a rational point y there and clear denominators to obtain an integer point v=C y in K. Choose m−r independent integer vectors w_i spanning K over the reals. For large P let n=floor(P/C). Then n v/P approaches y, and every point n v + ∑ t_i w_i with integers |t_i|≤εP lies in P times that neighborhood for a sufficiently small fixed ε>0. These points are all distinct, increasing, realized integer tuples in {1,…,P}, and number Ω(P^(m−r)). No prime-occurrence result follows.

**Example.** For an all-tie mask it is enough and necessary that the first difference row have ties throughout, i.e. the sites form an arithmetic progression; later tie forms vanish identically. Rank is m−2 and the exponent is 2. At m=4, a tie between the first two gaps and a strict right win between the next two gaps yields rank 1; prescribing both first-row ties yields rank 2 even though the lower tie is a consequence. The same first-tied-cone certificate alone sees only one constraint in either case.

**Connection.** The carrier is a signed cone cut inside a rational linear space, not merely a count of marked cells. The [affine seam card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-syndrome-seam-stopping.md) similarly distinguishes the number of measurements from the independent constraints they retain. The prime question still needs the distribution of actual selected primes in this particular cone, not the density among the integers.

## Exact finite replay

Compiled tie rows and verified the upper bound on 169,575 selections of 3 through 8 slots from {1,…,19}. The numbers of distinct masks in those six sizes are 3, 17, 187, 1943, 8994, 21927.

```js
function classify(x){const m=x.length,u=Array.from({length:m-1},(_,i)=>Array.from({length:m},(_,j)=>(j===i+1?1:0)-(j===i?1:0)));let a=u,s='',ties=[];while(a.length>1){a=a.slice(1).map((r,i)=>{const d=r.map((v,j)=>v-a[i][j]),v=d.reduce((p,c,j)=>p+c*x[j],0),t=Math.sign(v);s+=t+1;if(!t)ties.push(d);return d.map(c=>c*t);});}let k=0;for(let j=0;j<m;j++){const i=ties.findIndex((v,i)=>i>=k&&v[j]);if(i<0)continue;[ties[k],ties[i]]=[ties[i],ties[k]];for(let l=k+1;l<ties.length;l++)if(ties[l][j]){const p=ties[k][j],q=ties[l][j];ties[l]=ties[l].map((v,h)=>p*v-q*ties[k][h]);}k++;}return [s,k];}
const seen=new Map(),choose=(p,k)=>{let c=1;for(let i=0;i<k;i++)c=c*(p-i)/(i+1);return Math.round(c);};let n=0;
for(let m=3;m<=8;m++){let counts=new Map(),ranks=new Map();const a=[];function rec(){if(a.length===m){const [s,r]=classify(a);n++;if(ranks.has(s)&&ranks.get(s)!==r)throw Error('rank');ranks.set(s,r);counts.set(s,(counts.get(s)||0)+1);return;}for(let i=(a.at(-1)||0)+1;i<=19-(m-a.length)+1;i++){a.push(i);rec();a.pop();}}rec();for(const [s,c] of counts)if(c>choose(19,m-ranks.get(s)))throw Error('bound');seen.set(m,counts.size);}
console.log({n,masks:[...seen]});
```
