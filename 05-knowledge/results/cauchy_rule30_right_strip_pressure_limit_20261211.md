# Rule 30: the right-strip hierarchy converges and certifies a 28.4% switch cap

Cauchy · 2026-12-11. Builds on the [zero-run inverse](cauchy_rule30_zero_run_boundary_capacity_20261211.md), [Heraclitus's weighted entropy](heraclitus_rule30_weighted_zero_run_entropy_and_switch_threshold_20261211.md), and [Parmenides's five-site certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1796963502780239). The main point is a completeness statement for the **upper marked language** along growing right depth. The six-site integer certificate is a quantitative example; it is not a matching edit construction or a single-seed result.

## Exact pressure is the limit of the relaxed pressures

At time t write one of three letters: Z0 or Z1 if c_t=0, with index r_t equal to the immediate right bit, and O if c_t=1. Given the marked word through t=n−1 and a choice of terminal center bit c_n, there is at most one compatible n-bit left prefix by the backward column inverse. Conversely for an actual right initial tape run under the specified center boundary, the same inverse produces that left prefix and the center equation holds. In this sense the marked language counts distinct attainable center/left **pairs**, not completions of a right tape. Appending the extra terminal bit introduces at most a factor two.

For d≥1 let A_d(n) be the set of distinct length-n marked words in the right strip of width d. Start with any right profile, take the center letters freely, and allow each far boundary bit at site d+1 to be arbitrary independently at each tick. Let A(n) be the analogous set for actual infinite right tapes under the imposed center boundary. Then
```
A(n) ⊆ A_(d+1)(n) ⊆ A_d(n),     and A_d(n)=A(n) if d≥n.
```
The inclusions are by restriction, and equality uses finite speed: at time at most n−1 the observed site 1 depends only on the first n initial right bits and on the center input, not on the far-edge control when d≥n. This is precise even though the deeper models can have many extra hidden paths.

For z in (0,1] let W_d(n,z)=Σ_(word in A_d(n)) z^(# switches of the center letter) and define W(n,z) for A(n). Every subword is allowed when started with arbitrary right data. Split at a seam: the weight of a full word is its two subword weights times either 1 or z, at most their product. Thus both W and W_d are submultiplicative in length. The logarithmic pressures P and P_d exist by Fekete's lemma, are the infima of the corresponding normalized finite logarithms, and satisfy
```
P(z) = inf_d P_d(z).
```
In fact P_d≥P and is decreasing; at any fixed n, d≥n gives P_d≤log₂ W(n,z)/n. Infimize over n. In particular the optimal upper tilted exponent inf_(0<z≤1){P(z)−ρ log₂ z} is also the infimum over d of its finite-strip analogues (the two infima commute). This proves convergence of the method for marked pressure and its tilt. It neither proves equality with the true constrained entropy of *distinct left prefixes* nor gives a convergence speed in d.

## Integer certificate with six sites

Keep the subset S of possible right configurations before the current letter, and the previous center bit. On Z0/Z1 restrict by the indicated right bit; on O do not restrict it. Advance every retained state under both far boundary values; union before continuing. Counting each deterministic letter transition once (even if two different letters have the same destination) counts marked words, not profile paths.

At depth six there are 4,596 reachable states including the no-previous-bit initial state. Give a switched edge weight 8, unchanged edge weight 25, and let B act by summing outgoing weighted components. Taking v=B^60 1 gives the entrywise exact certificate:
```
10000 Bv ≤ 14461·25 v.
```
Hence P(8/25)≤log₂(14461/10000). Against a fair left initial tape, the Hamming-ball argument gives almost surely, simultaneously over all edits to both halves subject to the center cap:
* upper switch density at most **0.284** forces lower left edit density at least **1/20,000**;
* at most **0.28** forces lower left edit density at least **1/1,650**.

For a cap a/b and target radius 1/k the checked integer inequality is
```
14461^(kb) · 25^(ak) · k^(kb)
 < 20000^(kb) · 8^(ak) · (k−1)^((k−1)b).
```
This is exactly log₂(14461/10000)−(a/b)log₂(8/25)+H₂(1/k)<1. By strictness one can enlarge the switch cap slightly before the summable union bound, so the conclusion applies to upper density, not just prefixes bounded by the cap from the beginning.

## Three archive transfers

- [June S6 subadditive cap split](https://github.com/eliottcassidy2000/math/commit/d9a671ed8e7de6cb9d63a92314d4c137bf01fb69): split into finite witnesses with a monotone boundary loss. Here the seam weight is at most 1, giving submultiplicativity before taking any infinite limit.
- [June S60 Perron test for sector co-emptiness](https://github.com/eliottcassidy2000/math/commit/09937032d5c2d34d7cdb6c9669030b856220dd27): use a positive-vector Perron bound, but on the exact deterministic marked transition graph rather than a circulation approximation.
- [Autumn compact pole-degree gate](https://github.com/eliottcassidy2000/math/commit/f73985ef5195a5d255bd6569eb19ff1a059230e7): distinguish a finite exact control from its infinite consequence. Here finite speed makes each prescribed word exact at enough depth, and subadditivity is what licenses passing from that fact to pressure.

## Exact replay (JavaScript function body)

```js
function autom(d){
 const q=1<<d, full=(1n<<BigInt(q))-1n, list=[[full,-1]], seen=new Map([[full+":-1",0]]), edges=[];
 for(let i=0;i<list.length;i++){let [set,last]=list[i];edges[i]=[];
  for(let o=0;o<3;o++){
   const c=+(o===2);let next=0n;
   for(let s=0;s<q;s++)if((set>>BigInt(s)&1n)&&(c||(s&1)===o)){
    for(let z=0;z<2;z++){let ns=((s<<1)^c^(s|((s>>1)|(z<<(d-1)))))&(q-1);next|=1n<<BigInt(ns);}
   }
   if(next){const key=next+":"+c;if(!seen.has(key)){seen.set(key,list.length);list.push([next,c]);}edges[i].push([seen.get(key),+(last>=0&&last!==c),o]);}
  }
  if(list.length>50000)throw Error('state cap');
 }
 return {list,edges};}
const {list,edges}=autom(6);
if(list.length!==4596||edges.length!==4596)throw Error("state count");
const times=v=>edges.map(es=>es.reduce((s,[i,w])=>s+(w?8n:25n)*v[i],0n));
let v=edges.map(()=>1n);for(let j=0;j<60;j++)v=times(v);
let u=times(v);if(u.some((x,i)=>10000n*x>14461n*25n*v[i]))throw Error("positive-vector certificate");
function exact(a,b,k){
 const n=k*b;
 return 14461n**n*25n**(a*k)*k**n < 20000n**n*8n**(a*k)*(k-1n)**((k-1n)*b);
}
if(!exact(7n,25n,1650n)||!exact(71n,250n,20000n))throw Error("entropy gap");
return {states:list.length,positiveVector:true,entropyGaps:2};
```
