# A drift polytope for arbitrary named words with fair shorter contexts

The [separate constant-run targets](https://github.com/eliottcassidy2000/math/blob/a60f96844b23deccb27280e2870f18311c4631ec/research/weil-gilbreath-two-color-separate-run-targets-with-fair-contexts.md) give sharp costs for two marked runs. The [single named-word potential](https://github.com/eliottcassidy2000/math/blob/c27d44a759fd1ef3f6f0e7d72142847445549f7c/research/gilbreath-local-drift-exact-forbidden-word-cost.md) extends to **any number of simultaneous targets** of fixed length b, while all length-r words stay fair (1≤r<b). Near the fair process, the attainable frequency changes for a given drift budget are exactly a finite symmetric polytope. Its generators transfer signed drift between two full histories with the same short suffix. This allows coupling even when the two special constant runs have disjoint controlling contexts.

## The exact local polygon, in any dimension

Let s range over the 2^(b−1) histories of length b−1. For each target word w of length b, put

    G_w(x) = Σ 2^i over the nonempty prefixes of w that are suffixes of x,
    D_w(s) = [G_w(s·0) − G_w(s·1)]/2.

Collect these signed numbers across all targets into D(s). For budgets 0≤C≤2^(-(b−1))/b, the attainable vectors of target frequency changes from 2^(−b), among stationary processes with mean absolute signed conditional bias at most C and fair r-words, are exactly

    C · convex hull { (D(s)−D(t))/2^(b+1) :
                      s,t share their last r−1 bits }.

For larger budgets the same polytope is an outer bound. Full attainable sets, at any budget size, have the exact finite linear program described below. These are stationary laws, not prime-gap laws.

## Proof and construction

Write μ_s for the full-history mass and u_s for its signed drift mass: the zero and one outgoing transitions have masses (μ_s±u_s)/2. This captures any stationary process by averaging longer pasts. Its actual drift cost is at least Σ|u_s| by conditional Jensen. Conversely a stationary solution to these tables is attained by the order-(b−1) Markov chain given by the two outgoing probabilities, so that the cost is exactly Σ|u_s|.

Fairness of the r-words is equivalent to requiring

    Σ_{s ending in v} u_s = 0 for every suffix v of length r−1.

Necessity is immediate from equal masses of v0 and v1. For sufficiency the shorter projected shift has fair append weights in every suffix, and its stationary distribution is unique uniform, since appending r−1 fair bits forgets the starting state. The prefix potential gives each stationary change exactly as 2^(−b) Σ_s D_w(s)u_s. Inside each suffix fiber, split positive and negative drift into transfers between pairs of histories. A transfer of mass z costs 2z. This gives the polytope outer bound at every scale and explains its normalization.

No additional flow obstruction occurs near the uniform chain. Let P be the fair shift on the full histories, K=b−1, and y the signed vector formed by adding u_s/2 to the zero successor of s and subtracting u_s/2 from its one successor. Then y has zero mass and

    μ = uniform + y + yP + ... + yP^(K−1).

This is the unique solution to μ=μP+y, since P^K forgets the history. The perturbation in any coordinate is at most KΣ|u_s|; therefore μ_s≥|u_s| follows from C≤2^(-K)/(K+1). All chosen transfers of that budget yield legal nonnegative edge masses. At arbitrary budget, the same formula for μ and the explicit constraints μ_s≥|u_s| are a necessary and sufficient linear-program description together with suffix balance, target equations, and Σ|u_s|≤C (split absolute values with auxiliary variables).

## Two nonconstant words can share the cost

Keep all length-two words fair. For targets 0010 and 0100, drop **both** by ε≤3/512. Their exact minimum common drift is 16ε/3. The individual slopes are both 4ε, so treating the targets separately would charge 8ε. Within suffix fibers the largest signed difference of D_1+D_2 is 12, giving the lower bound. Transfers from 010 to 000 and 001 to 011 give changes proportional to (−4,−8) and (−8,−4), so an equal mixture attains the diagonal bound. The replay checks a stationary attaining chain at ε=3/1024 and certifies the directional support bound. At that point the cost is exactly 1/64.

The [short-context flow chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) is the useful structural analogy: after projection, conservation is a fiber constraint; it does not make separate marked targets independent.

```js
const S=Array.from({length:8},(_,i)=>i.toString(2).padStart(3,"0"));
const words=["0010","0100"],at=(i,a)=>((i*2)&7)|a;
function D(w,s){
 const G=x=>[...w].reduce((z,_,i)=>z+(x.endsWith(w.slice(0,i+1))?2**(i+1):0),0);
 return (G(s+"0")-G(s+"1"))/2;
}
const d=words.map(w=>S.map(s=>D(w,s)));
for(let i=0;i<8;i++)for(let j=0;j<8;j++)if((i&1)===(j&1))
 if(d[0][i]-d[0][j]+d[1][i]-d[1][j]>12)throw Error("support");
const u=[1,-1,-1,1,0,0,0,0].map(x=>x/256);
let y=Array(8).fill(0),mu=Array(8).fill(1/8);
for(let i=0;i<8;i++){y[at(i,0)]+=u[i]/2;y[at(i,1)]-=u[i]/2;}
for(let t=0;t<3;t++){
 const z=Array(8).fill(0);
 for(let i=0;i<8;i++){mu[i]+=y[i];z[at(i,0)]+=y[i]/2;z[at(i,1)]+=y[i]/2;}
 y=z;
}
const edges=mu.map((x,i)=>[(x+u[i])/2,(x-u[i])/2]);
if(edges.flat().some(x=>x<0))throw Error("flow sign");
const incoming=Array(8).fill(0),pairs=Array(4).fill(0);
for(let i=0;i<8;i++)for(let a=0;a<2;a++){incoming[at(i,a)]+=edges[i][a];pairs[(i&1)*2+a]+=edges[i][a];}
if(incoming.some((x,i)=>x!==mu[i])||pairs.some(x=>x!==1/4))throw Error("closure");
for(let w of words){const i=parseInt(w.slice(0,3),2),a=Number(w[3]);if(edges[i][a]!==1/16-3/1024)throw Error("target");}
if(u.reduce((s,x)=>s+Math.abs(x),0)!==1/64)throw Error("cost");
```
