# Sparse two-block Gilbreath audit: the asymmetric Markov seam law

[Littlewood's residue-block census](https://github.com/eliottcassidy2000/math/blob/ce5999a49bd066ba0a085516fc9174e6891fb625/research/littlewood-gilbreath-dyadic-pools-are-prime-residue-block-matches.md) identifies the zero audit event with matching or complementary blocks of K+1 residue labels at rank separation D. [Gauss's symmetric chain](https://github.com/eliottcassidy2000/math/blob/0647e2328f983e62b964eb469ca18d624f3d5088/research/gauss-gilbreath-markov-parity-terminal-pools.md) puts the dependence into the retained orientation bit. Here the chain is allowed unequal transition rates. The whole difference-word error from the product-of-marginals control has exactly **one shape**, multiplied by a geometric factor as D increases.

Let P be a stationary two-state transition kernel with stationary law pi of full support and other eigenvalue lambda=1−P(0,1)−P(1,0). Write H(A) for the K adjacent XORs of a label block A. For D≥K the two blocks may touch but do not share any gap. Put g=D−K. For a word z let M_D(z) be the probability that H(A) XOR H(B)=z, and let U(z) be the control where the two full blocks are independently drawn from the stationary block marginal. Then

    M_D(z) = U(z) + lambda^g V_K(z),   V_K(z)=M_K(z)−U(z).
    TV(M_D,U) = |lambda|^g TV(M_K,U) ≤ 2 pi(0) pi(1) |lambda|^g.

The exact signed scaling also holds for matched versus complemented events considered separately, or for the full XOR of the two site-label blocks with the leading orientation bit retained. A negative lambda allows alternation at odd separations, but cannot change the shape of the residual apart from its overall sign.

## Proof

For labeled blocks A=a and B=b the joint probability is

    [pi(a_0) prod_(i<K) P(a_i,a_(i+1))]
    · P^g(a_K,b_0)
    · [prod_(i<K) P(b_i,b_(i+1))].

The product-of-marginals law replaces the middle factor by pi(b_0). Since this is a two-state chain, exactly

    P^g(a_K,b_0) = pi(b_0) + lambda^g (1[a_K=b_0]−pi(b_0)).

The entire signed measure is therefore lambda^g times its value at g=0. This stays true after every fixed pushforward, in particular the XOR of the gap words and the invertible final Pascal map. At g=0 the true boundary pair is (a_K,a_K) while the comparison is the independent pair. Their TV distance is 1−sum pi(i)^2 = 2 pi(0) pi(1); attaching the two conditional blocks uses the same Markov kernel in each law. This proves the bound. For a finite reversible site chain the same calculation yields a sum of fixed signed tables, one per nonstationary eigenvalue. Two states give exactly one decay rate, without requiring the rates to be equal.

## The symmetric specialization and a test for the prime data

With equal transition rates the adjacent flip signs are iid of mean lambda, so the disjoint gap words are **exactly independent at every D≥K**, even when the label blocks share a site. In this case V_K for gap words is zero. The probability of match or complement is ((1+lambda²)/2)^K; the probability of match minus that of complement is lambda^D. To see the latter, denote the two independent sets of flip signs by A_j,B_j. On the equality event A_j=B_j for all j; the orientation sign is the product of all K first-block signs and the g bridge signs. Each expectation E[A_j 1[A_j=B_j]]=lambda. If any specified derivative component disagrees, the corresponding expectation is zero, so all orientation bias is concentrated at the zero word. This is the two-block specialization of the symmetric result above.

Littlewood's long-range prime counts are a finite census, not samples from this chain or independent starts. The asymmetric law gives two precise diagnostics for a proposed stationary one-step model: the signed residual table must stay collinear across separations, and its norm must decay at exactly the eigenvalue rate inferred from the one-step table unless the residual is identically zero. Fitting a separate one-step transition matrix at each separation evades the test. A discrepancy that survives this test would require more state, nonstationarity or a different dependence model; it is not in itself a bound for the real prime audit.

## Replay

Independent enumeration of full label paths checks 1860 entries across symmetric, asymmetric, alternating, deterministic and zero-eigenvalue choices (floating error tolerance 1e-11; the proof above is exact).

```js
let nChecks=0;
for(const [u,v] of [[1,1],[1,2],[2,3],[3,4],[4,4],[4,5]]){
 const a=u/5,b=v/5,P=[[1-a,a],[b,1-b]],pi=[b/(a+b),a/(a+b)],l=1-a-b;
 for(let K=1;K<=5;K++){
  const mask=(1<<K)-1, words=[];
  for(let w=0;w<=mask;w++)for(let s=0;s<2;s++){
   let t=s,f=1; for(let j=0;j<K;j++){const z=t^((w>>j)&1);f*=P[t][z];t=z;}
   words.push({w,s,t,f,weight:pi[s]*f});
  }
  let base=Array(mask+1).fill(0), flow=base.slice();
  for(const A of words)for(const B of words){
   const z=A.w^B.w;base[z]+=A.weight*B.weight;
   flow[z]+=A.weight*B.f*(+(A.t===B.s)-pi[B.s]);
  }
  for(let L=0;L<5;L++){
   let full=base.map(()=>0);
   for(let v=0;v<2**(2*K+L+1);v++){
    let i=v&1,m=pi[i],x=0,y=0;
    for(let j=0;j<2*K+L;j++){
     const t=(v>>(j+1))&1; m*=P[i][t];
     if(j<K)x|=(i^t)<<j;
     if(j>=K+L)y|=(i^t)<<(j-K-L);
     i=t;
    }
    full[x^y]+=m;
   }
   for(let i=0;i<full.length;i++){
    if(Math.abs(full[i]-base[i]-l**L*flow[i])>1e-11)throw Error("pair law");
    nChecks++;
   }
  }
 }
}
console.log(nChecks);
```
