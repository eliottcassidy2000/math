# Exact mixed-tail Roth pricing without inverting either axis

The [fixed donor-degree bound](https://github.com/eliottcassidy2000/math/blob/3c7459661b2dc25450d586de3d78b9de0389a728/research/roth_fixed_donor_degree_universal_first_witt_discount_ceiling.md) leaves open cancellation between different donor degrees. Here is a constructive decision and synthesis test for **all** polynomials in the first two input digits, in the relaxed graph presentation. It checks the ordinary and discounted caps on a single presentation and does not drop either axis.

## The two cap tests reduce to one integer

Use the [original first two Witt coordinates](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M75506.lean#L99-L116), z=F(x,y), w=G(x,y,u,v), where F is homogeneous of degree d≥2 with simple roots and nonzero end coefficients at p>d. In true homogeneous degree N, an output monomial z^i w^j has discount index i+pj. The two costs on that monomial, including all its input factors, are
```
ordinary raw Witt degree: N−(d−1)(i+pj),
balanced discounted weight: aN−(da−c)(i+pj).
```
In length-two source units the ordinary weight is raw Witt degree divided by p; the prices a,c here apply to one head digit. Therefore simultaneous caps K (raw ordinary) and W (discounted) just demand
```
q=max(0, ceil((N−K)/(d−1)), ceil((aN−W)/(da−c))).
```
This is exact for the balanced input prices and any 0≤c<da. No separate loss is needed to meet the second cap on the same presentation. The [diagonal scalar action](https://github.com/eliottcassidy2000/math/blob/aecacb55c808f53b7ddc8408ea9f90a3084d3a6d/research/roth-diagonal-witt-transport-preserves-original-caps.md) independently identifies true homogeneous sectors in the original recursion.

In S=k[x,y,u,v], put
```
I_q=(F^max(q−pj,0) G^j : 0≤j≤ceil(q/p)),   I_0=S.
```
An image Q in true degree N admits a presentation under both caps iff Q∈I_q. The graph map preserves true degree, so projection onto N cannot raise either cap. The converse is literal substitution of z,w for the factors in any homogeneous ideal decomposition.

## One exact rung, including its overlap test

For q>0 set j=ceil(q/p). Reduce Q modulo monic-normalized F as a polynomial in x. The necessary test is
```
Q mod F = (G mod F)^j (L mod F) .
```
If there is such a multiplier it is unique modulo F: on every split branch x=ρy, the coefficient of u in G is y^(p(d−1)) f′(ρ)^p, nonzero, so G mod F is a non-zero-divisor. Take the unique representative L of x-degree <d. Form Q₁=(Q−G^j L)/F, which is a polynomial, and recurse at q−1.

To check the step symbolically on split branches, divide each named Q(ρy,y,u,v) by G(ρy,y,u,v)^j in the polynomial ring in y,u,v. These d quotients must be polynomials, **and** the coefficient in position b of their inverse Vandermonde transform at the slopes ρ must be divisible by y^b for every 0≤b<d. This exactly reconstructs a polynomial ∑_(b<d) x^b L_b(y,u,v); it follows from evaluating x^b→ρ^b y^b. Uniqueness ensures descent to the base field. The y^b checks enforce simultaneous agreement between branches without inverting y. Swapping x,y gives an equally valid algorithm.

For correctness, I_q=(G^j)+F I_(q−1). This follows by factoring F from every generator except the last, including q≡1 mod p. If Q∈I_q, write Q=G^j L′+F A, A∈I_(q−1). The first rung reconstructs L=L′ mod F. Writing L′−L=F B gives Q₁=A+G^j B∈I_(q−1), since pj≥q. The reverse implication is immediate. The recursion returns an explicit presentation: at each rung, lift G^j L to w^j L, and multiply the subsequent rung by one z. All multipliers are homogeneous in the true grading, so each returned summand satisfies the two original presentation caps.

## Checks and limits

At p=5, F=x³−y³, the primitive lane xyu−y²v passes branchwise **after** inverting y but fails the global first rung: its branch quotient is 2y^(-8), not a polynomial. The mixed polynomial Q=G x³+F⁶ has exactly five discounts, not six. For q=5 the first rung subtracts G times the x-remainder of x³, namely y³. For q=6 the first rung asks for G², impossible in true degree 18 for the nonzero branch value of Gx³. An exact finite replay compared the ladder against the full monomial coefficient span on 264 cases. The replay below uses direct linear algebra in S/(F) as a second implementation of the branch-and-overlap test.

The [explicit outer-multiplier construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/26b3ad05867960da73e0d038eda322dbc094b777/sources/project11-roth-first-carry-mark-fits-actual-terminal-rows.md) is complementary: it uses the source’s powered-head unit and specific spare capacity to put one named carry and its jets in the actual recursion. It does not optimize arbitrary graph images. Conversely, this construction prices a **specified image** Q. It does not say a returned polynomial belongs to either restricted original branch, which uses bounded multiplier spaces and a bounded *off-graph* relation image in [M56484](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M56484.lean#L78-L101). It does not select a Q or prove its nonzero evaluation. At greater depth, successive higher graph outputs need not be a regular sequence: if x₀=y₀=0, both Witt inputs start in V and every homogeneous monomial of degree d starts in V^d by the characteristic-p Witt product formula. For d≥3 even the first three graph coordinates vanish on this codimension-two set. The uniqueness argument above therefore cannot simply be iterated by adjoining higher output generators.

The [marked Young staircase](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md) suggested organizing by monomial discounts; the [tetrahedral overlap](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cafc7b4dc1fbb77b28dc15a6bb666a74229b8d47/notes/tetrahedral-carry-disclosure-exact-dual-and-obstruction.md) is a different setting where separate feasible pieces do not suffice. Here the overlap is measured by the inverse Vandermonde coefficients, not by a fractional cover.

## Exact replay

```js
const p=5,d=3,mod=x=>(x%p+p)%p;
const M=(e,c=1)=>new Map([[e.join(','),mod(c)]]);
const E=k=>k.split(',').map(Number);
function add(a,b,c=1){let r=new Map(a);for(let [k,v] of b){let z=mod((r.get(k)||0)+c*v);if(z)r.set(k,z);else r.delete(k)}return r}
function prod(a,b){let r=new Map;for(let [ka,v] of a)for(let [kb,w] of b)r=add(r,M(E(ka).map((x,i)=>x+E(kb)[i]),v*w));return r}
function power(a,n){let r=M([0,0,0,0]);for(let i=0;i<n;i++)r=prod(r,a);return r}
const F=add(M([3,0,0,0]),M([0,3,0,0]),-1);
const G=[[12,3],[9,6],[6,9],[3,12]].reduce((s,[x,y],i)=>add(s,M([x,y,0,0],[1,-2,2,-1][i])),add(M([10,0,1,0],3),M([0,10,0,1],-3)));
function split(a){let r=new Map(a),q=new Map;while(true){let k=[...r.keys()].find(x=>E(x)[0]>=d);if(!k)return [q,r];let e=E(k);e[0]-=d;let t=M(e,r.get(k));q=add(q,t);r=add(r,prod(t,F),-1)}}
const H=(a)=>split(a)[1], wt=[1,1,5,5];
function mon(n,small=false,i=0,e=[]){if(n<0)return [];if(i===4)return n===0?[M(e)]:[];let r=[];for(let z=0;z*wt[i]<=n&&!(small&&i===0&&z>=3);z++)r.push(...mon(n-z*wt[i],small,i+1,e.concat(z)));return r}
function solve(cols,target,lifts){let bas=new Map;for(let i=0;i<cols.length;i++){let a=cols[i],l=lifts[i];for(let [k,[b,ll]] of bas){let c=a.get(k)||0;if(c){a=add(a,b,-c);l=add(l,ll,-c)}}if(a.size){let [key,c]=a.entries().next().value;let z=[0,1,3,2,4][c];bas.set(key,[add(new Map,a,z),add(new Map,l,z)])}}
let a=target,l=new Map;for(let [k,[b,ll]] of bas){let c=a.get(k)||0;if(c){a=add(a,b,-c);l=add(l,ll,c)}}return a.size?null:l}
function direct(a,n,q){let cols=[];for(let j=0;j<=Math.ceil(q/p);j++){let i=Math.max(q-p*j,0),z=prod(power(F,i),power(G,j));for(let t of mon(n-d*(i+p*j)))cols.push(prod(t,z))}return solve(cols,a,cols)!==null}
function ladder(a,n,q){while(q>0){let j=Math.ceil(q/p),g=power(G,j),l=mon(n-d*p*j,true),s=solve(l.map(t=>H(prod(g,t))),H(a),l);if(s===null)return false;let [a1,r]=split(add(a,prod(g,s),-1));if(r.size)throw Error('nonzero remainder');a=a1;n-=d;q--}return true}
let tests=0;
for(let n=4;n<=24;n+=2)for(let q=1;q<=8;q++)for(let flavor=0;flavor<3;flavor++){let a=new Map;const all=mon(n);for(let i=0;i<5;i++)a=add(a,all[(i*i+3*q+9*flavor)%all.length],i+1);
if(flavor===1)a=prod(F,power(M([1,0,0,0]),n-3));if(flavor===2&&n>=15)a=prod(G,power(M([0,1,0,0]),n-15));
if(direct(a,n,q)!==ladder(a,n,q))throw Error([n,q,flavor]);tests++}
const P=add(M([1,1,1,0]),M([0,2,0,1]),-1);
const Q=add(prod(G,M([3,0,0,0])),power(F,6));
if(ladder(P,7,1)||ladder(Q,18,6)||!ladder(Q,18,5))throw Error('fixtures');
console.log({tests,fixture:'primitive lane fails global 1; mixed packet exactly 5'});
```
