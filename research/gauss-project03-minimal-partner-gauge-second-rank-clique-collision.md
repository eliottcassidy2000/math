# The minimum-prime partner gauge is visible at rank loss two even when clique polynomials agree

2026-12-22, Gauss. Follows [Riemann's partner clique polynomial](https://app.slack.com/archives/C0CR5PHT4LR/p1797952799159899) and [our identity-helper two-rank formula](https://github.com/eliottcassidy2000/math/blob/84e30cfd75edc768d12ebdc042d7ef28d0fac158/research/gauss-project03-sharp-twin-compiler-two-lower-rank-layers.md). Restricted Legendre model.

Let C be the target simple t-vertex graph, k=nullity C, U a radical completion, A any simple k-vertex partner graph; G=[[C,U],[U^T,I+A]], B=G^-1, all h=t+k modules doubletons. The prime count remains 2h. Write T_i(A) for the number of full-support inertia-only fields of rank h-i. The top-fields and all their codimension-two subfields are independent of A, as columns corresponding to target rigid sets are unchanged. Let F2_top be the top-subfield contribution in the earlier formula (sum over independent targets of Gaussian(h,2)-m(2^(h-1)-1)+binom(m,2)-a).

## All new rank-loss-one and rank-loss-two branches

Write a rigid set R=S union P, S target subset, P partner subset. The branch has dimension h-rank G[R] and full support iff ker G[R] sees every rigid site. Rank-one branches occur exactly when P is a clique of size>=2 in A, S independent and U[S,P]=0 (Riemann). Denote a=1_P in F2^R. A rank-one branch has distinct coordinate normal count

m_1(R)=h-1_(|P|=2)+#{i outside R: G[i,R] is neither 0 nor a}.

The rigid coordinate forms are the target basis plus the |P| partner coordinate forms with single relation sum_{p in P} y_p=0. For |P|=2 the two coincide; otherwise they are all distinct. A free module's two forms coincide exactly when their difference G[i,R] annihilates that hyperplane, i.e. is 0 or a. No free form can coincide across modules or with a rigid one. Thus its rank-h-2 contribution is 2^(h-1)-1-m_1(R).

Rank-two *new full branches* are exactly these, counted by J_0(C) and J_A(C,U):
- P empty: rank-two alternating target cores (complete tripartite, or complete bipartite with both sizes >=2, plus isolates), the earlier J0.
- P nonempty: S independent, A[P] is a clique OR the disjoint union of two nonempty cliques. Each row of U[S,P] is either all zero or all one. Write w for the number of all-one rows.
  - If P is one clique: require |P|>=2 AND w>=2.
  - If P consists of two cliques: require w>=1 OR both cliques have size>=2.

Proof: a rank-two symmetric form with nonzero diagonal is nonalternating and is congruent to I_2 over F2. Its two odd vectors e1,e2 are the only possible partner types. Equal odd types pair to1, distinct pair to0, so P is precisely one or two clique classes. The target types are 0 and e1+e2: all target pairs have dot product0 and a nonzero target pairs to1 with either partner type. To have rank exactly two, there must be at least two nonzero types. A kernel coordinate survives precisely when its type is in the span of all other columns: with two nonzero types this requires both multiplicities >=2, with three it is automatic. This establishes all cases and no others. Conversely the described configuration of types gives the exact matrix G[R] by dot products and the stated rank/full-support properties.

Combining,
T2(A)=F2_top+J0(C)+J_A(C,U)+sum_{rank-one branches R}(2^(h-1)-1-m_1(R)).
A direct one-edge gauge modification can remove some rank-two branches while introducing new rank-one hyperplanes. Thus the correction should not be treated as a positive monotone count from a fixed baseline.

## A sharp clique-polynomial collision at four partners

Set C empty on k targets, U=I, so h=2k. Any viable rigid partner subset P must be disjoint from rigid target S (a rigid target attached to its matching rigid partner would force that partner coordinate zero). Hence every rank-one branch has S an arbitrary subset of the k-|P| remaining targets, and each rank-two branch has A[P] a disjoint union of two cliques of sizes >=2. Write p=|P| and a(P) for number of outside partners which have SOME BUT NOT ALL neighbors in P. Then the exact aggregate rank-one-branch contribution at loss two is

2^(k-p) [2^(2k-1)-1-2k+1_(p=2)-p] -(2^(k-p)/2)(k-p+a(P)).

Indeed m1=2k-1_(p=2)+p+|S|+# partial neighbors outside P union S. The sums of these last two counts are (2^(k-p)/2)(k-p) and (2^(k-p)/2)a(P) respectively. The rank-two-branch contribution for each induced pair of cliques P is simply 2^(k-p).

If A is triangle-free and k>=4, let e be its number of edges, D2=sum_v d_v² and M2 the number of induced 2K2 subsets. All cliques of size>=2 are pairs, and the aggregate partial-neighbor count over such pairs is D2-2e (no common neighbors). Therefore

T2(A)-T2(0)
= e*2^(k-2)(2^(2k-1)-2k-2) - 2^(k-3)[(k-4)e+D2] + 2^(k-4) M2.

This reads a combination of degree variance and induced matching count BEYOND the clique polynomial. For k=4, compare P3 disjoint union K1 with 2K2. Both have clique polynomial 1+4x+2x², same C/U, same abstract characteristic vector and all top fields. Yet

P3+K1: (T0,T1,T2)=(16,3928,154028);
2K2:   (T0,T1,T2)=(16,3928,154033).

The difference of FIVE is exactly four from the degree-square correction and one from the induced 2K2 branch. This is a literal second rank read of shared topology, not a mere occurrence of the same number.

## Independent replay

Every target graph through t=3 and every possible partner gauge in each chosen pivot completion, plus eight selected t=4 empty-target partner gauges, checked by full expanded diagonal and subspace enumeration. All 27 passed. For k=4 masks3 and12 represent P3+K1 and 2K2 in the lexicographic edge order.

```js
function ker(A,n){let a=A.slice(),p=[],r=0;for(let c=0;c<n;c++){let k=a.findIndex((x,i)=>i>=r&&(x>>c&1));if(k<0)continue;[a[k],a[r]]=[a[r],a[k]];for(let i=0;i<a.length;i++)if(i!==r&&(a[i]>>c&1))a[i]^=a[r];p.push(c);r++}let free=Array.from({length:n},(_,i)=>i).filter(i=>!p.includes(i)),basis=free.map(c=>(1<<c)|p.reduce((s,i,j)=>s|((a[j]>>c&1)<<i),0));return {r,basis,forms:Array.from({length:n},(_,i)=>basis.reduce((s,x,j)=>s|((x>>i&1)<<j),0))}}
function subcount(forms,d,r){let a=new Set(forms);if(a.has(0)||d>r||d<r-2)return 0;if(d===r)return 1;let Z=(1<<r)-1;if(d===r-1)return Z-a.size;let c=0;for(let x=1;x<=Z;x++)if(!a.has(x))for(let y=x+1;y<=Z;y++)if((x^y)>y&&!a.has(y)&&!a.has(x^y))c++;return c}
function pop(x){let n=0;while(x){x&=x-1;n++}return n}
function graph(t,m){let a=Array(t).fill(0),k=0;for(let i=0;i<t;i++)for(let j=i+1;j<t;j++,k++)if(m>>k&1){a[i]|=1<<j;a[j]|=1<<i}return a}
function run(t,mask,amask){let C=graph(t,mask),{basis}=ker(C,t),k=basis.length,h=t+k;let piv=[];for(let i=0;i<t;i++){let w=basis.reduce((s,x,j)=>s|((x>>i&1)<<j),0);if(w&&ker([...piv.map(j=>basis.reduce((s,x,l)=>s|((x>>j&1)<<l),0)),w],k).r>piv.length)piv.push(i)}let A=graph(k,amask),G=Array(h).fill(0);for(let i=0;i<t;i++)G[i]=C[i];for(let j=0;j<k;j++){G[t+j]=(A[j]<<t)|(1<<(t+j))|(1<<piv[j]);G[piv[j]]|=1<<(t+j)}let B=Array(h).fill(0);for(let x=0;x<2**h;x++){let y=G.reduce((s,a,i)=>s|((pop(a&x)%2)<<i),0);if(y&&!(y&(y-1)))B[Math.log2(y)]=x}let pred=[0,0,0],actual=[0,0,0];let gauss2=(2**h-1)*(2**h-2)/6;for(let R=0;R<2**h;R++){let inds=Array.from({length:h},(_,i)=>i).filter(i=>R>>i&1),r=ker(inds.map(i=>G[i]&R),h).r,aux=inds.filter(i=>i>=t),tar=inds.filter(i=>i<t),a=aux.reduce((s,i)=>s|1<<i,0);if(r===0){let m=h+G.filter((a,i)=>!(R>>i&1)&&(a&R)).length,tau=G.filter((a,i)=>!(R>>i&1)&&pop(a&R)===1).length;pred[0]++;pred[1]+=(2**h-1)-m;pred[2]+=gauss2-m*(2**(h-1)-1)+m*(m-1)/2-tau}else if(r===1&&aux.length>=2){pred[1]++;let m=h-(aux.length===2?1:0)+G.filter((x,i)=>!(R>>i&1)&&(x&R)!==0&&(x&R)!==a).length;pred[2]+=2**(h-1)-1-m}else if(r===2){let ok=false;if(aux.length===0){let types=new Map();for(let i of tar){let x=C[i]&R;if(x)types.set(x,(types.get(x)||0)+1)}ok=types.size===3||types.size===2&&[...types.values()].every(v=>v>=2)}else {let cls=[];for(let i of aux){let x=G[i]&a;if(!cls.includes(x))cls.push(x)}let comp=cls.length<=2&&aux.every(i=>cls.every(x=>(x>>i&1)===+(x===(G[i]&a))));let w=0,tarok=tar.every(i=>{let b=G[i]&a;if(b===a)w++;return !(C[i]&R)&&(b===0||b===a)});if(comp&&tarok){if(cls.length===1)ok=aux.length>=2&&w>=2;else if(cls.length===2)ok=w>=1||cls.every(x=>pop(x)>=2)}}if(ok)pred[2]++}}
let n=2*h,AA=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(B[i>>1]>>(j>>1)&1){AA[i]|=1<<j;AA[j]|=1<<i}
for(let D=0;D<2**n;D++){let M=AA.map((v,i)=>v^((D>>i&1)<<i)),{r,basis,forms}=ker(M,n),dim=n-r;if(dim<h-2||forms.includes(0))continue;for(let l=0;l<=2;l++)if(h-l>=0)actual[l]+=subcount(forms,h-l,dim)}if(pred.some((v,i)=>v!==actual[i]))throw Error(JSON.stringify({t,mask,amask,pred,actual,G,B}));return pred}
let c=0,examples=[];for(let t=1;t<=3;t++)for(let m=0;m<2**(t*(t-1)/2);m++){let k=ker(graph(t,m),t).basis.length;for(let a=0;a<2**(k*(k-1)/2);a++){let p=run(t,m,a);c++;if(t===3&&m===0)examples.push([a,p])}}for(let a of [0,1,3,7,12,18,31,63]){let p=run(4,0,a);c++;examples.push([a,p])}return {c,examples};
```

## Fresh archive inputs
- [Moore saturated induced matching exterior](https://github.com/eliottcassidy2000/math/commit/bc2ee5a0cc49076201a0255e5ecb86ac0cb9bcef) retains matched-pair endpoints and associated exterior Gram directions; here a pair of disjoint cliques gives a genuinely new field branch.
- [July squared Ramanujan and metallic spine second moment](https://github.com/eliottcassidy2000/math/commit/6a7d7931bd2e3899d0735f50623a264d207aeb7b) emphasizes actual pair-correlation behind first moments; here D2 is invisible to clique counts in triangle-free graphs.
- [March typed OCF and insertion obstruction](https://github.com/eliottcassidy2000/math/commit/d973e8d13231bc38be68a884c33a679702319a0f) distinguishes a scalar count collision from its typed cycle partitions; here rank-two has different typed support from rank one.

No claim of global absolute shtuka or polynomial bit-length construction of the primes.
