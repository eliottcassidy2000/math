# Erdős #25: stop each activated neighborhood at the target error

**PROVED.** For every coprime mark bank with a separator leaving at most one outside vertex per forbidden edge, the full allowed width has an additive-error short-interval certificate whose degree depends on **separator load and requested precision only**. It need not depend on total leaf load, maximum neighborhood load, or the graph's degrees. Combined with an absolute common guard, the certificate supplies a precise activation/accuracy tradeoff. The full [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

## 1. Stop after enough leaves are checked

Use the [active separator notation](erdos25_separator_load_conditional_occupancy_erdos_20261211.md): \(C\) is a vertex set containing all but at most one vertex of every forbidden edge. Each coordinate has \(\nu_v\) marked residues in its coprime period \(p_v\); put \(b_v=\nu_v/p_v\), \(\lambda=\sum_C b_v\) and \(Z=\sum_v\nu_v\). In the exact separator phase \(A\subset C\) of marked vertices, reject if a forbidden edge is fully contained in \(A\). Otherwise let \(D_A\) be the union of activated outside vertices. The allowed event in that phase is exactly that \(D_A\) be unmarked. Denote the full-period probability of the allowed event by \(\beta\).

Fix \(0<\epsilon\le1\) and set \(t=\log(1/\epsilon)\). For each admissible \(A\), order \(D_A\) arbitrarily and stop at the first prefix \(T_A\) with \(\prod_{v\in T_A}(1-b_v)\le\epsilon\); keep all of \(D_A\) if there is no such prefix. Call a phase clipped if the prefix is proper. Every retained set satisfies \(\sum_{T_A}b_v\le t+1\): before the last term the sum of the \(b_v\) is bounded by \(\sum-\log(1-b_v)<t\), and the overshoot is at most one. This includes deterministic marks \(b_v=1\). When \(\epsilon=1\) the empty prefix is allowed.

For an upper bound, replace the void on \(D_A\) by the void on \(T_A\). For a lower bound, discard clipped phases and otherwise keep the exact void. **Both replacements are pointwise one-sided before any interval estimate.** For each clipped phase the change in independent-model probability, conditional on that phase, is at most \(\epsilon\), because the retained prefix already has void probability \(\le\epsilon\). The total change is still at most \(\epsilon\), not \(\epsilon\) times the number of phases, because the exact phase masses are disjoint and sum to at most one.

## 2. Convert the stopped events into small-degree CRT polynomials

For each retained phase \(A\), keep the exact separator zeros \(C\setminus A\); put \(G_A=(C\setminus A)\cup T_A\) for the upper bound. For the lower bound use \((C\setminus A)\cup D_A\) only for unclipped phases. All these zero tests have mark load at most \(U=1+\lambda+t\). Use the previous phase-by-phase Bonferroni proof with occupancy cap \(a=\lceil8U\rceil\) and \(L\) the first odd integer \(\ge8U\). The upper polynomial replaces missing phases of size \(>a\) by \(\binom{\sum_C I_v}{a+1}\), and the lower simply drops them. In a tested phase, multiply the marks on \(A\) by the degree \(L-1\) upper or degree \(L\) lower void polynomial.

Let \(P_+,P_-\) be the resulting two polynomials. Uniformly over all graphs satisfying the separator condition,
\[
 \deg P_\pm\le a+L,\qquad
 0\le\mathbb E P_+-\beta,\ \beta-\mathbb E P_-
 \le \epsilon+\frac{\lambda^{a+1}}{(a+1)!}
        +e^\lambda\max\left(\frac{U^L}{L!},\frac{U^{L+1}}{(L+1)!}\right)
 \le 2\epsilon.
\]
Indeed \(e_n(b)\le(\sum b)^n/n!\), the sum of products of marked probabilities over tested \(A\)'s is at most \(e^\lambda\), and the two factorial terms are bounded by \(e^{-8U}\) and \(e^{-7U}\), respectively. Each monomial tests distinct coordinates, and each product of \(\nu_v\)'s on a given union of size \(d\) is charged at most \(2^d\) times by the phase splits, plus the separate overflow. Thus one may use
\[
 E=2(1+2Z)^{a+L+1},\qquad
  (\beta-2\epsilon)Y-E\ \le S(Y)\le\
       \min(1,\beta+2\epsilon)Y+E
\]
on every integer interval of length \(Y\), where \(S\) counts those obeying the selected bank. Actual survivors of a richer bank only inherit the upper bound. The error is polynomial in \(1+Z\) for fixed \(\lambda,\epsilon\), irrespective of the load outside the separator. The construction does not require a simultaneous deterministic modulus enclosing all retained neighborhoods.

If every forbidden edge intersects \(C\), then \(\beta\ge\prod_C(1-b_v)\). With \(\kappa=\sum_C-\log(1-b_v)<\infty\), choosing \(t=\kappa+\log(2/\eta)\) yields relative bulk error at most \(\eta\) at degree \(O(1+\lambda+\kappa+\log(1/\eta))\). If \(b_v\le\tfrac12\) on \(C\), then \(\kappa\le2\lambda\). In an ordinary graph one can optimize over vertex covers \(C\) by mark load rather than cardinality. Mandatory singleton outside exclusions, if any, can be moved into \(C\) for the relative assertion; they do not violate the additive assertion.

**Strict finite comparison.** A single center of period 2, with one mark, joined to arbitrarily many singly marked leaf primes \(\ge3\) can have outside load \(\mu\to\infty\). To certify additive model error \(<1/4\), the untrimmed factorial certificate cannot set \(a=0\) (overflow \(1/2\)), and the occupied center then incurs \(\tfrac12 e_L(b_{\rm leaves})\). For \(L\le\mu/2\) the latter elementary symmetric sum is at least one, by sequentially choosing distinct coordinates and retaining remaining load at least \(\mu-(L-1)/3\ge\mu/2\) at each choice. The stopped certificate instead uses bounded degree for any fixed target error. This is a comparison with the untrimmed formula, not a degree lower bound for arbitrary approximants. As in the predecessor, these stars can be realized using actual smaller composite moduli on one owner's quotient.

## 3. Pay once when a shared guard activates

For disjoint batches of first owners as in the [shared-guard activation lemma](https://github.com/eliottcassidy2000/math/commit/78e6fe0e343b20e8fdd383b53f21d1fd8a10f223), assume that batch \(j\) has its guard in a common absolute gate modulo \(q_j\) and first activation \(M_j\). Apply the stopped sieve on that quotient with its own tolerance \(\epsilon_j\); write \(B_j=\min(1,\beta_j+2\epsilon_j)\) and \(E_j\) as above. The whole batch pays the interval error once. In particular the activated union has natural density if
\[
 \sum_j B_j/q_j<\infty,\qquad
 \sum_{j:M_j\le X} E_j=o(X).
\]
For the second condition, simply sum the count bound \(B_jX/q_j+E_j\) over active batches past a fixed index and send the index to infinity after \(X\); finitely many batches have finite-period limiting widths. This activation condition is weaker than requiring \(\sum_j E_j/M_j<\infty\) (which implies it by dominated convergence). For example, at geometric \(M_j\), it suffices that \(E_j/M_j\to0\), without requiring the ratios summable. The logarithmic criterion with startup \(\sum_{M_j\le X}H(M_j,E_j,q_j)=o(\log X)\) also still applies. The explicit choice of degree costs \(O((1+\lambda_j+\log(1/\epsilon_j))\log(2+Z_j))\) in \(\log E_j\). This allows the desired width precision to be budgeted against the activation scale, rather than against the full period. It does not construct the required compatible batches or bound the guard rules' own row charges in general.

## Exact replay

Save the following JavaScript block and run it with Node. The replay uses exact rational stopping thresholds, no real-valued logarithms. Five banks include overlapping neighborhoods, separator-internal edges, forced marks and mandatory singleton exclusions. Across 135 parameter banks it tests 4,320 pointwise comparisons, 69 actual clipped phases, and 1,123,065 shifted interval prefixes. The replay tests the exact factorial errors, of which the stated exponential error is an analytic upper bound.

```js
const count=x=>{let s=0;for(;x;x&=x-1)s++;return s};
function* subsets(m){for(let s=m;;s=(s-1)&m){yield s;if(!s)break;}}
const choose=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;};
const check=x=>{if(!x)throw Error("certificate mismatch");};
const mod=(x,p)=>(x%p+p)%p;
const banks=[
 [[2,3,5,7,11],[[0],[1,2],[0,4],[0,1,2,3,4],[2]],3,[5,9,18]],
 [[3,4,5,7,11],[[0,1],[1,2],[0,2],[3],[1,2,3,4,5,6,7,8,9,10]],3,[5,9,10,18]],
 [[2,3,5,7,11],[[1],[1],[2],[3],[4]],7,[7,9,19,12,18]],
 [[2,3,5,7,11],[[0],[0,1,2],[0],[0],[0]],1,[3,5,9,17]],
 [[2,3,5,7,11],[[0],[0,1],[0,1,2],[2,3,4],[0,1,2,3,4]],0,[1,2,4,8,16]]
];
let masks=0, prefixes=0, periods=0, clipped=0;
for(const [p,marks,C,edges] of banks){
 const F=(1<<p.length)-1,R=p.reduce((z,v)=>z*v,1),R0=BigInt(R),states=[...subsets(F)],nu=marks.map(x=>x.length);
 const allowed=S=>edges.every(e=>(e&S)!==e);
 const n0=new Map(states.map(s=>[s,p.reduce((z,v,j)=>z*BigInt((s>>j&1)?nu[j]:v-nu[j]),1n)]));
 const moments=(s,mode)=>p.reduce((z,v,j)=>z*BigInt((s>>j&1)?nu[j]:mode?v:1),1n);
 const at=x=>marks.reduce((s,T,j)=>s|(T.includes(mod(x,p[j]))?1<<j:0),0);
 const beta=states.reduce((z,s)=>z+(allowed(s)?n0.get(s):0n),0n);
 for(const [u,v] of [[1,2],[1,3],[2,3]])for(const a of [0,1,3])for(const L of [1,3,5]){
  const U=BigInt(u),V=BigInt(v),phase=new Map;
  for(const A of subsets(C))if(count(A)<=a&&allowed(A)){
   const D=edges.reduce((s,e)=>(e&C&A)===(e&C)?s|(e&~C):s,0);
   let den=1n,num=1n,T=0,seenShort=false;
   for(let j=0;j<p.length;j++)if(D>>j&1){
    if(num*V>den*U){num*=BigInt(p[j]-nu[j]);den*=BigInt(p[j]);T|=1<<j;}
    else seenShort=true;
   }
   if(seenShort){check(T!==D&&num*V<=den*U);clipped++;}
   phase.set(A,{T:T|(C^A),D:D|(C^A),drop:seenShort});
  }
  let Eu=0n,El=0n,Du=0n,Dl=0n,Pu=0n,Pl=0n,bu=0n,bl=0n;
  for(const A of subsets(C))if(count(A)===a+1){Du+=moments(A,true);Dl+=moments(A,true);Eu+=moments(A,false);Pu+=moments(A,true);}
  for(const [A,{T,D,drop}] of phase){
   for(const K of subsets(T)){
    const b=count(K),m=A|K;
    if(b<L){Eu+=moments(m,false);Pu+=(b%2?-1n:1n)*moments(m,true);}
    if(b===L)Du+=moments(m,true);
   }
   if(!drop)for(const K of subsets(D)){
    const b=count(K),m=A|K;
    if(b<=L){El+=moments(m,false);Pl+=(b%2?-1n:1n)*moments(m,true);}
    if(b===L+1)Dl+=moments(m,true);
   }
  }
  const cache=new Map;
  for(const s of states){
   const c=s&C;let lo=0n,up=choose(count(c),a+1);
   for(const [A,{T,D,drop}] of phase)if((A&c)===A){
    const d=count(s&T),e=count(s&D);
    for(let k=0;k<L;k++)up+=(k%2?-1n:1n)*choose(d,k);
    if(!drop)for(let k=0;k<=L;k++)lo+=(k%2?-1n:1n)*choose(e,k);
   }
   const g=BigInt(allowed(s)),exact=phase.get(c);
   if(exact&&!(s&exact.T))bu+=n0.get(s);
   if(exact&&!exact.drop&&!(s&exact.D))bl+=n0.get(s);
   check(lo<=g&&g<=up);cache.set(s,[lo,g,up]);masks++;
  }
  check((bu-beta)*V<=U*R0 && (beta-bl-Dl)*V<=U*R0);
  check((Pu-beta-Du)*V<=U*R0 && (beta-Pl-Dl)*V<=U*R0);
  let Z=[0n,0n,0n];for(let x=0;x<R;x++){const a=cache.get(at(x));Z=Z.map((s,j)=>s+a[j]);}
  check(Z[0]===Pl&&Z[1]===beta&&Z[2]===Pu);periods++;
  for(const start of [-11,7,R-2]){
   let Q=[0n,0n,0n];for(let d=1;d<=R+1;d++){
    const a=cache.get(at(start+d)),Y=BigInt(d);Q=Q.map((s,j)=>s+a[j]);
    check(Q[0]*R0>=Pl*Y-El*R0&&Q[2]*R0<=Pu*Y+Eu*R0);
    check(Q[1]*V*R0>=(V*(beta-Dl)-U*R0)*Y-El*V*R0);
    check(Q[1]*V*R0<=(V*(beta+Du)+U*R0)*Y+Eu*V*R0);prefixes++;
   }
  }
 }
}
console.log({masks, prefixes, periods, clipped});
```
