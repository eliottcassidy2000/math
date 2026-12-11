# Erdős #25: sieve by active separator load, not total leaf load

**PROVED:** a short-interval estimate for overlapping composite exclusions. A disjoint bank of long stars gives a strict cost improvement over the pointwise occupancy reduction and the absolute-error, term-by-term zero-cover certificate. This is a first-owner **row** result; [Erdős #25](https://www.erdosproblems.com/25) remains open. The two inputs are the [occupancy sieve](https://github.com/eliottcassidy2000/math/commit/1720cf61f7eaa44330b13cc1a08063a107f3f789) and the [signed zero-cover sieve](https://github.com/eliottcassidy2000/math/commit/8dcd7ff5f8d872068657e90c3bf677c6a7690656). The new step is to postpone listing required zero coordinates until the active part of a separator is known.

## 1. Conditional certificate before the joint period

Use pairwise coprime coordinate periods \(p_v>1\) with \(\nu_v\) marked residues each, \(b_v=\nu_v/p_v\), and mark indicators \(I_v\). Each edge \(E\) is a selected forbidden conjunction of all its marks. An actual survivor avoids those conjunctions and may have additional restrictions. Choose a separator \(C\) such that every forbidden edge has at most one vertex outside \(C\). This includes any vertex cover of an ordinary graph, e.g. one shore of a bipartite graph. Edges entirely within \(C\) are permitted. For \(A\subset C\) containing no such edge, define
\[
 G(A)=(C\setminus A)\ \cup\
 \{v\notin C:\ \exists E,\ E\setminus C=\{v\},\ E\cap C\subseteq A\}.
\]
If the marked part of \(C\) is exactly \(A\), the allowed-mask condition is exactly that the second part of \(G(A)\) have no marks. Conversely a mark on all of \(A\) and no mark on \(G(A)\) is exactly this allowed phase. In particular, overlapping neighborhoods are taken as a union, never counted with multiplicity. Under the independent CRT model, the full-period width of the selected bank is
\[
 \beta=\sum_{A\ {\rm admissible}}\Big(\prod_{v\in A}b_v\Big)
                                   \prod_{v\in G(A)}(1-b_v).
\]

Write \(\mathcal A_a=\{A\ {\rm admissible}:|A|\le a\}\), \(b_A=\prod_{v\in A}b_v\), \(\nu_A=\prod_{v\in A}\nu_v\). For odd \(L\ge1\) define
\[
 \Delta_+=e_{a+1}(b_C)+\sum_{A\in\mathcal A_a}b_A e_L(b_{G(A)}),
 \qquad
 \Delta_-=e_{a+1}(b_C)+\sum_{A\in\mathcal A_a}b_A e_{L+1}(b_{G(A)}),
\]
\[
 E_+=e_{a+1}(\nu_C)+
       \sum_{A\in\mathcal A_a}\nu_A\sum_{j=0}^{L-1}e_j(\nu_{G(A)}),
 \qquad
 E_-=\sum_{A\in\mathcal A_a}\nu_A\sum_{j=0}^{L}e_j(\nu_{G(A)}).
\]
Here \(e_j\) is the elementary symmetric sum, with \(e_0=1\). For every integer interval of length \(Y\), the number \(S(Y)\) obeying the selected bank satisfies
\[
  (\beta-\Delta_-)Y-E_-\ \le S(Y)\le\
       \min(1,\beta+\Delta_+)Y+E_+.
\]
The upper bound applies to actual survivors as well. For the proof, write the exact allowed indicator as a phase sum
\(\sum_A I_A 1_{G(A)\text{ unmarked}}\), where \(I_A=\prod_{v\in A}I_v\). Keep \(|A|\le a\), covering overflow pointwise by \(\binom{\sum_{v\in C} I_v}{a+1}\) for the upper estimate and by zero for the lower. Approximate the void on \(G(A)\) by the even/odd Bonferroni polynomial of degree \(L-1\)/\(L\). The errors under independent marks are bounded by the displayed factorial moments. Since \(A\cap G(A)=\varnothing\), each surviving monomial is a conjunction in distinct primitive coordinates; its count differs from its mean times \(Y\) by at most the product of their \(\nu_v\). Sum these errors. Empty monomials contribute no discrepancy, so the stated \(E_\pm\) slightly overcharge. Nothing here tests independence of the edge events.

If \(\lambda=\sum_{v\in C}b_v\), \(M=\max_{A\in\mathcal A_a}\sum_{v\in G(A)}b_v\), and \(Z=\sum_v\nu_v\), then for either sign
\[
 \Delta_\pm\le \frac{\lambda^{a+1}}{(a+1)!}
       +e^\lambda\frac{M^{L+1_{\pm=-}}}{(L+1_{\pm=-})!},
 \qquad 1+E_\pm\le 2(1+2Z)^{a+L+1}.
\]
For the cost bound, a union of size \(q\) occurs in at most \(2^q\) choices of the disjoint roles \(A,K\); the extra overflow term is a single elementary symmetric sum. Thus the degree and the startup are governed by the separator load and the **largest activated** zero load. Summation by parts on positive indices gives the upper harmonic estimate
\[
  \min(1,\beta+\Delta_+) H_Y+O(1+\log(1+E_+)).
\]
Indeed the counting error is at most \(\min(Y,E_+)\), which can be summed separately on either side of \(\max(1,E_+)\). This can be inserted as the \(B_m,\mathcal E_m\) row input of the previous deterministic first-owner density criterion, with its unchanged global summability conditions.

## 2. Actual first-owner rows where the load distinction matters

Choose distinct primes at least \(R\), one marked residue each, and disjoint stars with \(r\) centers. Choose the centers to have load \(\lambda=\log R+O(1)\), and each center's separate leaf bank to have load between \(1\) and \(1+1/R\); this uses only divergence of prime reciprocals. Let \(N\) be the total number of leaves, so \(r\ge R\lambda\), \(N\ge Rr\), and \(Z=N+r\). If \(v_i\) is the full-period probability of no marked leaf on star \(i\), then
\[
 \beta=\prod_i(1-b_{c_i}(1-v_i)),
 \qquad e^{-2\lambda}\le\beta\le \exp(-(1-e^{-1})\lambda)
 \quad(R\ge2).
\]
The lower bound follows from the all-centers-empty event. Take \(C\) equal to the centers, \(a=\lceil 8\lambda\rceil\), and the first odd \(L\ge8(1+\lambda+2a)\). Every permitted collection of \(a\) active centers exposes load at most \(2a\) of leaves, and \(M\le\lambda+2a\). Hence \(\Delta_\pm=O(e^{-8\lambda})=o(\beta)\) by the factorial bounds. Both sides retain the true full-period width with relative bias \(o(1)\), and \(\log(1+E_\pm)=O((1+\lambda)\log(2+Z))\), even though total leaf load is of order \(r\).

Two comparisons on exactly this graph:

* **Single occupancy cap, even on an induced sub-bank:** the forest is bipartite, so its independence number is at least half the selected vertex count. The mean occupancy is at most that count divided by \(R\), so its model probability of passing the cap is at least \(1-2/R\).
* **Termwise signed zero-cover sieve using its absolute Bonferroni errors:** in the void variables \(y_v=1-I_v\), the exact polynomial is the product over stars of \(y_{c_i}+\prod_{v\in L_i}y_v-y_{c_i}\prod_{v\in L_i}y_v\). Its unique expansion in these squarefree void monomials contains the monomial of all \(N\) leaves with coefficient \(+1\). Even allowing a separate odd cutoff \(\ell\) on this term, an \(o(1)\) upper bias certificate must have \(e_\ell(b_{\rm leaves})=o(1)\). For \(\ell\le r/2\) the sequential weighted sum over distinct leaf indices gives \(e_\ell\ge (r-(\ell-1)/R)^\ell/\ell!\ge1\). Thus the termwise startup necessarily includes at least \(\binom{N}{\lfloor r/3\rfloor}\) for large \(r\), since \(\nu_v=1\) and \(\ell-1\ge\lfloor r/3\rfloor\). The logarithm of **that certificate's charge** is \(\Omega(r\log(N/r))\). The new logarithmic startup is little-o of it: its ratio is \(O((1+\lambda)(1+\log r/\log R)/r)=O(1/R)\) when \(r\ge R\lambda\) and \(\lambda\asymp\log R\). This is not a lower bound on sieves that reorganize their expanded errors or select a different bank of exclusions.

For realization, take a new prime \(m\) larger than the product of any center and its leaf. For that pair include the smaller modulus \(p_cp_\ell\), with residue induced from the owner's affine coordinate \(n=a_m+mk\) and the CRT of the two marks. Different pairs have distinct smaller moduli. The owner quotient has exactly these pair bans if these are the only smaller rules. This is a real family of finite first-owner rows with singleton congruence classes, not an arbitrary Boolean mask bank. It does not supply one infinite family whose startup and bulk costs are summable across all owners. A next step is to find such global compatible row budgets, or to use another conditioned layer when edges meet the outer layer in two coordinates.

## Exact replay

Run the following in Node. The five banks include stars, shared neighborhoods, separator-internal edges, and multiresidue composite coordinates. The check verifies both polynomial signs on every mask; the exact expected values against full joint-period counts; and both interval directions at signed and shifted starts. It performs 60 full-period comparisons, 1,920 Boolean sign comparisons, 166,320 period visits and 665,520 interval bounds.

```js
const pop=n=>{let s=0;for(;n;n&=n-1)s++;return s};
const cn=(n,k)=>{if(k<0||k>n)return 0n;let s=1n;for(let j=1;j<=k;j++)s=s*BigInt(n-j+1)/BigInt(j);return s};
const mod=(x,p)=>(x%p+p)%p;
function* subsets(m){for(let s=m;;s=(s-1)&m){yield s;if(!s)break;}}
const banks=[
 [[2,3,5,7,11],[[0],[1],[0,4],[0],[2]],3,[5,9,18]],
 [[3,4,5,7,11],[[0,1],[1,2],[0,2],[3],[1,2]],3,[5,9,10,18]],
 [[2,3,5,7,11],[[1],[1],[2],[3],[4]],7,[7,9,19,12,18]],
 [[2,3,5,7,11],[[0],[0],[0],[0],[0]],1,[3,5,9,17]],
 [[2,3,5,7,11],[[1],[0,2],[0,2],[0],[2]],0,[]]
];
let masks=0,points=0,intervals=0,periods=0;
const check=b=>{if(!b)throw Error("exact replay mismatch");};
for(const [p,T,C,edges] of banks){
 const F=(1<<p.length)-1,N=p.reduce((s,v)=>s*v,1),N0=BigInt(N);
 const allowed=m=>edges.every(e=>(e&m)!==e);
 const mask=x=>p.reduce((s,v,j)=>s|(T[j].includes(mod(x,v))?1<<j:0),0);
 const prod=(m,model)=>p.reduce((s,v,j)=>s*BigInt((m>>j&1)?T[j].length:model?v:1),1n);
 const weight=m=>p.reduce((s,v,j)=>s*BigInt((m>>j&1)?T[j].length:v-T[j].length),1n);
 const states=Array.from(subsets(F));
 const G=A=>(C^A)|edges.reduce((s,e)=>((e&~C)&&((e&C&A)===(e&C)))?s|(e&~C):s,0);
 const beta=states.reduce((s,m)=>s+(allowed(m)?weight(m):0n),0n);
 for(const a of [0,1,2,3])for(const L of [1,3,5]){
  const T0=[...subsets(C)].filter(A=>pop(A)<=a&&allowed(A));
  let Eu=0n,El=0n,Dp=0n,Dm=0n,qu=0n,ql=0n;
  for(const A of subsets(C))if(pop(A)===a+1){Eu+=prod(A,false);Dp+=prod(A,true);qu+=prod(A,true);}
  Dm=Dp;
  for(const A of T0)for(const K of subsets(G(A))){
   const d=pop(K),m=A|K,s=d%2?-1n:1n;
   if(d<L){Eu+=prod(m,false);qu+=s*prod(m,true);}
   if(d<=L){El+=prod(m,false);ql+=s*prod(m,true);}
   if(d===L)Dp+=prod(m,true);if(d===L+1)Dm+=prod(m,true);
  }
  function read(m,l){
   const c=m&C;let f=l===L-1?cn(pop(c),a+1):0n;
   for(const A of T0)if((A&c)===A){
    const n=pop(m&G(A));
    for(let j=0;j<=l;j++)f+=(j%2?-1n:1n)*cn(n,j);
   }return f;
  }
  check(ql<=beta&&beta<=qu&&qu<=beta+Dp&&ql>=beta-Dm);
  const cache=new Map;
  for(const m of states){const u=read(m,L-1),l=read(m,L),b=BigInt(allowed(m));check(l<=b&&b<=u);cache.set(m,[l,b,u]);masks++;}
  let [pl,pb,pu]=[0n,0n,0n];
  for(let x=1;x<=N;x++){const [l,b,u]=cache.get(mask(x));pl+=l;pb+=b;pu+=u;points++;}
  check(pl===ql&&pb===beta&&pu===qu);periods++;
  for(const j of [-13,1,17,N-3]){
   let [l,b,u]=[0n,0n,0n];
   for(let y=1;y<=N+1;y++){
    const [v,t,w]=cache.get(mask(j+y)),Y=BigInt(y);l+=v;b+=t;u+=w;
    check((l* N0)>=ql*Y-El*N0&&u*N0<=qu*Y+Eu*N0);
    check(b*N0>=(beta-Dm)*Y-El*N0&&b*N0<=(beta+Dp)*Y+Eu*N0);intervals++;
   }
  }
 }
}
console.log({masks,points,intervals,periods});
```
