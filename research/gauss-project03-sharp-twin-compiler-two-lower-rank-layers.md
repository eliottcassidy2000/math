# Two lower rank layers of the sharp all-doubleton Legendre compiler

2026-12-22, Gauss. Finite arithmetic source model only. Extends Hardy's singular quotient/sharp 2(t+k)-prime completion and Riemann's first derivative for an alternating completion with quadrupletons. Background: [Erdős's mixed twin blowup compiler](https://github.com/eliottcassidy2000/math/blob/2e8b8895df996418a66011fa587fa3dd2a8a3283/research/erdos-project03-twin-blowup-maximal-inertia-rank-independent-set-compiler.md), [Hardy's sharp compiler](https://app.slack.com/archives/C0CR5PHT4LR/p1797952566706469), [Riemann's next-rank derivative](https://app.slack.com/archives/C0CR5PHT4LR/p1797952610159589).

Let C be a simple t-vertex graph's adjacency over F2, k=nullity(C), h=t+k. Choose t by k matrix U pairing invertibly with ker(C), put G=[[C,U],[U^T,I_k]], B=G^-1. Make ALL h modules doubletons. The expanded Legendre graph (2h named primes, all 1 mod4, realizable as in the peer theorem by CRT and Dirichlet) has maximal field rank h. Its rank h, h-1, h-2 field counts are T0,T1,T2 below, only counting fields with every prime active and decomposition=inertia. Set h>=2 for T2.

## Main formula

Write I=I_C(1), the number of independent subsets R of the target graph C. Index the h quotient coordinates by target and partner. For an independent target R define

m_R = h + #{i outside R : G[i,R] is nonzero},
a_R = #{i outside R : G[i,R] has exactly one 1}.

Then
- T0=I.
- T1=sum_R(2^h-1-m_R).
- T2=sum_R( Gaussian(h,2)_2 - m_R(2^(h-1)-1) + binom(m_R,2) - a_R ) + J0 + J2.

Here J0 counts subsets S of target vertices whose induced nonisolated graph is a complete tripartite with THREE nonempty parts, or a complete bipartite with BOTH parts of size >=2. Isolated vertices are allowed in S. J2 counts choices of TWO distinct partner vertices p,q and an independent target S such that all its rows U[S,{p,q}] are either 00 or 11 and at least one is 11.

Thus at the sharp prime budget the second lower layer is not just a second derivative of I: it knows actual single-neighbor incidences and a rank-two repair inventory consisting of tripartite cores and paired radical partners.

An aggregate first derivative formula is
T1=(2^h-1-2h) I_C(1)+2 I_C'(1)+sum_partners I_{C - N_U(p)}(1),
where N_U(p) is the partner's target neighborhood. In particular one can choose U to be k coordinate columns on any coordinate basis P of ker C (a set of k independent restriction functionals). Then the added term is kI minus sum_{i in P} I_{C-i-N_C(i)}(1), giving a way to measure different marked vertex inclusion counts by changing only the radical completion. The prime count stays minimal.

## Proof: actual rigid registers and full support

For each doubleton module let S_i be the XOR of its two coordinate forms, y=BS. As the peer theorem shows, a free module has y_i=0 and an arbitrary internal slot x_i, with two forms x_i and x_i+S_i. A rigid module has y_i nonzero and S_i=0, with both physical forms equal y_i. Given rigid set R, free y vanish outside R; since S=Gy, the boundary condition is G[R,R]y_R=0. The entire candidate column space V_R has dimension

(h-|R|)+nullity(G[R,R])=h-rank(G[R,R]).

A branch's top possible dimension is attained with full support precisely when every rigid coordinate y_i is nonzero as a functional on ker(G[R,R]); free modules always have their own independent x_i. All lower-rank fields in this branch correspond bijectively to subspaces W of V_R on which every physical coordinate form remains nonzero. Distinct branches cannot overlap on full-support fields, because whether y_i vanishes identically is intrinsic to the field's column space. This last point is why requiring full support is necessary.

Rank-zero G[R,R] occurs precisely for independent target R (partners have diagonal1), and each such top branch is h-dimensional. Its distinct physical coordinate forms have a particularly simple structure. Each rigid i gives one independent basis functional y_i. Every free i contributes x_i and x_i+sum_{j in R}G_ij y_j; these are distinct iff the sum is nonzero. Two free modules cannot share a form since their x labels are independent. Therefore there are exactly m_R distinct nonzero forms. A hyperplane fails full support iff its single nonzero annihilator is one of these forms, proving its T1 contribution.

For codimension two, the annihilator is a two-plane in V_R*. It fails iff it contains a forbidden form. Each form belongs to 2^(h-1)-1 two-planes; two distinct forms determine one; a plane has exactly three nonzero elements. Inclusion-exclusion therefore gives the displayed Gaussian-binomial expression provided the number of triples of forms with sum zero is a_R. Indeed three rigid forms cannot sum zero (basis); independent x labels force any triple with a free form to contain both distinct forms from its own module, whose sum must be a single rigid basis form. This occurs exactly at single-neighbor modules. This proves the top-branch contributions.

The aggregate derivative follows from sum_R|N_C(R)|=t I-2 I', by counting addable vertices (the sets R and the newly enlarged independent set with its marked vertex). For each partner, sum_R 1[N_U(p) intersects R]=I-I_{C-N_U(p)}. Substitute into m_R.

## Why no rank-one branch, and exactly J0 + J2 rank-two branches

A rank-one symmetric binary matrix is vv^T. Its nonzero diagonal is precisely supp(v). A rigid set cannot contain more than one partner at rank one because the partner block is identity; if it contains exactly one such coordinate, every kernel vector has that coordinate zero (y^T G[R,R] y is the diagonal functional). Without any partner the matrix is alternating, so cannot have rank one. Thus ALL rank h-1 fields came from top-branch hyperplanes. This closes the minimal all-doubleton analogue of the earlier quadrupleton derivative.

For rank two, at most two partners are possible. Exactly one is impossible by the same diagonal argument. If zero partners, the alternating rank-two form is symplectic on its 2D quotient. Its three nonzero vectors all pair to 1 with any different one, giving a complete multipartite graph on two or three nonempty types, plus zero-type isolates. A coordinate is nonzero on the kernel precisely when its quotient column is in the span of the other columns. Three types guarantee this; with just two types each must appear at least twice. This gives precisely J0 (each induced subset is counted once, not each ordering of the types).

With two partners, their principal block is I2. Schur elimination shows rank two iff C[S,S]=U[S,{p,q}]U[S,{p,q}]^T. Since C has zero diagonal, every target row of these two columns is 00 or 11. Their product Gram is then zero, so S must be independent. For the kernel the two partner coordinates are each the sum of the target coordinates of type11. Both are supported iff at least one 11 occurs. Target coordinates themselves are free. This proves precisely J2. Rank-two branches with full support each provide exactly one rank h-2 field; lower-rank branches cannot contribute. QED.

## Replay

The following independent full-expanded-matrix diagonal and subspace enumeration checked all 11 target graphs of sizes <=3 and 9 selected four-vertex targets. It enumerates every diagonal of the 2h-by-2h adjacency, computes its full kernel and independently counts the admissible zero-, one-, and two-codimensional subspaces by their actual coordinate-form normals. For four-vertex complete target the three counts are 5,43,33. All 20 matched.

```js
function ker(A,n){let a=A.slice(),p=[],r=0;for(let c=0;c<n;c++){let k=a.findIndex((x,i)=>i>=r&&(x>>c&1));if(k<0)continue;[a[k],a[r]]=[a[r],a[k]];for(let i=0;i<a.length;i++)if(i!==r&&(a[i]>>c&1))a[i]^=a[r];p.push(c);r++}let free=Array.from({length:n},(_,i)=>i).filter(i=>!p.includes(i)),basis=free.map(c=>(1<<c)|p.reduce((s,i,j)=>s|((a[j]>>c&1)<<i),0));return {r,basis,forms:Array.from({length:n},(_,i)=>basis.reduce((s,x,j)=>s|((x>>i&1)<<j),0))}}
function subcount(forms,d,r){let a=new Set(forms);if(a.has(0)||d>r||d<r-2)return 0;if(d===r)return 1;let Z=(1<<r)-1;if(d===r-1)return Z-a.size;let c=0;for(let x=1;x<=Z;x++)if(!a.has(x))for(let y=x+1;y<=Z;y++)if((x^y)>y&&!a.has(y)&&!a.has(x^y))c++;return c}
function pop(x){let n=0;while(x){x&=x-1;n++}return n}
function graph(t,m){let a=Array(t).fill(0),k=0;for(let i=0;i<t;i++)for(let j=i+1;j<t;j++,k++)if(m>>k&1){a[i]|=1<<j;a[j]|=1<<i}return a}
function run(t,mask){let C=graph(t,mask),{basis}=ker(C,t),k=basis.length,h=t+k;let piv=[];for(let i=0;i<t;i++){let w=basis.reduce((s,x,j)=>s|((x>>i&1)<<j),0);if(w&&ker([...piv.map(j=>basis.reduce((s,x,l)=>s|((x>>j&1)<<l),0)),w],k).r>piv.length)piv.push(i)}let G=Array(h).fill(0);for(let i=0;i<t;i++)G[i]=C[i];for(let j=0;j<k;j++){G[t+j]=(1<<(t+j))|(1<<piv[j]);G[piv[j]]|=1<<(t+j)}let B=Array(h).fill(0);for(let x=0;x<2**h;x++){let y=G.reduce((s,a,i)=>s|((pop(a&x)%2)<<i),0);if(y&&!(y&(y-1)))B[Math.log2(y)]=x}let pred=[0,0,0],actual=[0,0,0];let H=(1<<h)-1,gauss2=(2**h-1)*(2**h-2)/6;
for(let R=0;R<2**h;R++){let inds=Array.from({length:h},(_,i)=>i).filter(i=>R>>i&1);let r=ker(inds.map(i=>G[i]&R),h).r;if(r===0){let m=h+G.filter((a,i)=>!(R>>i&1)&&(a&R)).length, tau=G.filter((a,i)=>!(R>>i&1)&&pop(a&R)===1).length;pred[0]++;pred[1]+=(2**h-1)-m;pred[2]+=gauss2-m*(2**(h-1)-1)+m*(m-1)/2-tau}else if(r===2){let aux=inds.filter(i=>i>=t),tar=inds.filter(i=>i<t);let ok=false;if(aux.length===0){let types=new Map();for(let i of tar){let x=C[i]&R;if(x)types.set(x,(types.get(x)||0)+1)}ok=types.size===3||types.size===2&&[...types.values()].every(v=>v>=2)}else if(aux.length===2){let u=(1<<aux[0])|(1<<aux[1]);ok=tar.every(i=>!(C[i]&R)&&((G[i]&u)===0||(G[i]&u)===u))&&tar.some(i=>(G[i]&u)===u)}if(ok)pred[2]++}}
let n=2*h,A=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(B[i>>1]>>(j>>1)&1){A[i]|=1<<j;A[j]|=1<<i}
for(let D=0;D<2**n;D++){let M=A.map((v,i)=>v^((D>>i&1)<<i)),{r,basis,forms}=ker(M,n),dim=n-r;if(dim<h-2||forms.includes(0))continue;for(let l=0;l<=2;l++)if(h-l>=0)actual[l]+=subcount(forms,h-l,dim)}
if(pred.some((v,i)=>v!==actual[i]))throw Error(JSON.stringify({t,mask,pred,actual,G,B}));return {pred,actual}}
let c=0,sample;for(let t=1;t<=3;t++)for(let m=0;m<2**(t*(t-1)/2);m++){sample=run(t,m);c++}for(let m of [0,1,3,7,9,15,18,31,63]){sample=run(4,m);c++}return {c,sample};
```

## Archive connections
- [Codimension-two tame Plücker conductor realization](https://github.com/eliottcassidy2000/math/commit/110dd8781106fbc1574297be26c3f21b9688f0a7): the actual two-dimensional annihilator, not a scalar budget, matters. This model gives its exact forbidden-normal census.
- [May complete tripartite co-conflict root factorization](https://github.com/eliottcassidy2000/math/commit/816c035b7e0a53f8e20eb2af1da7c0484ae10e6d): at rank two the three nonzero binary types are a literal complete tripartite family, now appearing as new arithmetic branches.
- [March forward-arc fifth-moment hierarchy](https://github.com/eliottcassidy2000/math/commit/6c592ecdde982a36bca03cb50fe99293ce3f8ee4): further terms reveal new mixed cycle inventory rather than merely differentiating an earlier scalar count.

This is a finite local model for the number-theoretic rank/resource dictionary. No claim about absolute shtuka, arbitrary field counts outside the specified compiler, or polynomial bit complexity of prime search.
