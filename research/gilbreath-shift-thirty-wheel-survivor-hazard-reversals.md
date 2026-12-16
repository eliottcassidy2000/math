# At shift 30, fewer unresolved sites can mean more wheel failures

The [three certified shift-15 packets](https://github.com/eliottcassidy2000/math/blob/6cbe1a8f3e3bbda63a0f49b59f20d01f6c7d86ce/research/gilbreath-shift-fifteen-three-certified-ten-prime-packets.md) show why a search need not clear the whole window on its first wheel. This gives a different ordering for the [next locally admissible shift, 30](https://github.com/eliottcassidy2000/math/blob/956328f9089aa3fd299b26ad6e05690884e2e559/research/gilbreath-shift-fifteen-ten-prime-search-replay-and-shift-thirty.md): record each unresolved address and weight it by how often it survives later endpoint-compatible residue choices. This is the first-order counterpart of the discussion of [pair and hyperedge conflicts](https://app.slack.com/archives/C0CR5PHT4LR/p1797412341429599). The archive's [marked residue/Pascal rule](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-residue-or-pascal-pulse.md) likewise distinguishes keeping the addresses from keeping only their count; the process here is CRT, not Pascal dynamics.

Use endpoint offsets H = {0,60,124,198,274,334,430,490,550,610,670}, span L=670. Fix an endpoint-compatible start r modulo the primorial M through B. At B=13, these two rows reverse the count ranking among the 40 compatible starts:

| start mod 30030 | unresolved offsets | normalized first-order failure |
|---:|---:|---:|
| 29989 | 117 | 50.166440… |
| 12643 | 118 | 49.945034… |
| 12223 | 118 | 50.565960… |
| 8023 | 119 | 50.496923… |

The first ratio lies strictly between 1.0044 and 1.0045. There are exactly two strict cross-count rank reversals through 13, and none on the smaller prime-cutoff wheels. The count-minimizer 16339 also minimizes weighted risk at this cutoff, so this result does not claim that the best row changes, or that the weighted beam has been timed.

## Exact conditional CRT law

Let A_p = p−|H mod p| be the number of legal starts at p. For a finite unmarked set J, put d_p(J)=|(J mod p) minus (H mod p)|. Fix r on the small wheel, and select a uniformly random endpoint-compatible extension through prime cutoff Y. If some x in J was already covered by r, the probability all of J survive is zero. Otherwise it is exactly the product over B<p≤Y of (A_p−d_p(J))/A_p. At each prime one deletes one possible start per distinct new residue, and CRT makes the selections independent. Two sites in the same new residue delete just one start; exhausting every unused residue gives zero probability. Thus the same product serves both individual hazards and higher-order conflicts; these are not independent sites.

For Y≥L, the singleton products all have exactly the same tail C(Y)=product over L<p≤Y of (1−1/(p−|H|)). Remove that common factor. The normalized expected survivor count is then
S(r)=sum over unresolved x of the product over B<p≤L of (A_p−d_p({x}))/A_p.
The exact rational denominator D=product A_p clears all weights. Also C(Y) tends to zero and every two-site probability on the tail is at most C(Y)^2 by 1−2/a≤(1−1/a)^2. Thus the probability of even one unresolved site is C(Y) S(r)+O_H(C(Y)^2), by the first two inclusion–exclusion bounds. The two rank reversals therefore apply to *failure probability* for all sufficiently large secondary wheels, unconditionally in the uniform CRT model. This does not describe actual primes at fixed search height.

If one additionally assumes the Hardy–Littlewood tuple asymptotics for fixed affine forms on the given progression, the fraction of endpoint-prime hits with some extra interior prime is (K S(r)+o(1))/log X with the same positive K for all r at this cutoff. Divide the augmented singular series by the endpoint singular series: for p≤B, an uncovered x supplies the common factor (1−1/p)^−1, while for p>B the factor is (1−d_p({x})/A_p)(1−1/p)^−1. The tail above L is common, positive, and convergent, since its factors are 1+O_H(p^−2). Two extra primes are o(1/log X) relative to endpoint hits. This is the fixed-window inclusion–exclusion argument, as in [Goldston and Ledoan's work on specified prime gaps](https://arxiv.org/abs/1111.3380), here applied to a particular eleven-endpoint pattern with a marked starting class. There is no uniform-in-cutoff claim, no new shift-30 prime packet, and no proof of Gilbreath.

## Exact replay (JavaScript / BigInt)

```js

const H=[0,60,124,198,274,334,430,490,550,610,670], L=H.at(-1);
const P=Array.from({length:L-1},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true});
const E=P.map(p=>new Set(H.map(h=>h%p)));
const X=Array.from({length:L/2-1},(_,i)=>2*i+2).filter(x=>!H.includes(x));
function census(B) {
  const M=P.filter(p=>p<=B).reduce((a,p)=>a*p,1);
  const Q=P.map((p,i)=>({p,i,a:BigInt(p-E[i].size)})).filter(({p})=>p>B);
  const D=Q.reduce((r,{a})=>r*a,1n);
  const V=X.map(x=>Q.reduce((r,{p,i,a})=>r*(E[i].has(x%p)?a:a-1n),1n));
  const levels=new Map(), rows=new Map();
  for(let r=1;r<M;r+=2){
    if(P.some((p,i)=>p<=B&&E[i].has((p-r%p)%p)))continue;
    let n=0,c=0,z=0n;
    for(let j=0;j<X.length;j++)if(P.every(p=>p>B||(r+X[j])%p!==0)){
      ++n;if(V[j]){++c;z+=V[j];}
    }
    const A={r,n,c,z};rows.set(r,A);
    if(!levels.has(c))levels.set(c,[A,A]);
    const g=levels.get(c);if(z<g[0].z)g[0]=A;if(z>g[1].z)g[1]=A;
  }
  const reversals=[...levels].flatMap(([a,u])=>[...levels].flatMap(([b,v])=>a<b&&u[1].z>v[0].z?[[u[1],v[0]]]:[]));
  return {M, D, rows,levels,reversals};
}

const must=x=>{if(!x)throw Error("certificate failed")};
for(const B of [2,3,5,7,11])must(census(B).reversals.length===0);
const {D,M,rows,reversals}=census(13);
must(M===30030&&rows.size===40);
must(reversals.map(([a,b])=>a.r+":"+b.r).sort().join()==="12223:8023,29989:12643");
const a=rows.get(29989),b=rows.get(12643);
must(a.c===117&&b.c===118&&10044n*b.z<10000n*a.z&&10000n*a.z<10045n*b.z);
for(const r of [29989,12643,12223,8023,16339]){
 const a=rows.get(r);console.log(r,a.n,a.c,Number(1000000n*a.z/D)/1e6);
}
```
