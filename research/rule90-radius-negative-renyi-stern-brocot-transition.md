# The Rule 90 radius law at negative Rényi orders

For the [Rule 90 shell radius law](https://github.com/eliottcassidy2000/math/blob/1ca2243fa23e938a17edb4fc6492ef34c075ba17/research/rule90-dyadic-shell-joint-time-radius-measure.md), weakly weighted cells are governed by the same two Stern shears as the [totient census of individual small masses](https://github.com/eliottcassidy2000/math/blob/7eb14df1e73ffa2e1a23749168054b91e9e0eea9/research/rule90-distance-exact-small-box-multiplicities.md). Their total has a transition at **Rényi order q=−2**. This is an explicit identification with the classical [Contucci–Knauf spin chain](https://web.ma.utexas.edu/mp_arc-bin/mpa?yn=95-287) and [Stern–Brocot pressure](https://arxiv.org/abs/math/0509603), not a claim to a new phase transition for those classical models.

Let ν be the limiting normalized radius law and let Z_n(q)=3^(nq)Σ_I ν(I)^q over the level-n binary cells. Then:

- For q<−2, Z_n(q) increases to **ζ(−q−1)/ζ(−q)**, with error O_q(n^(q+2)).
- At q=−2 the prefactor diverges, but at most linearly, so it has zero exponential growth.
- For −2<q<0, the prefactor has strictly positive exponential growth. In particular D_q=−q log₂(3)/(1−q) exactly throughout q≤−2; the dimension above this branch contains a positive additional pressure term.

## Exact finite partition identity

Start the unnormalized Stern state at (0,1). The all-zero address has mass numerator 1. Every other length-n address has a first 1, which moves the state to (1,1), then a freely chosen word of some length m<n. Consequently

    Z_n(q) = 1 + Σ_(m=0)^(n−1) Σ_(|w|=m) (a_w+b_w)^q,

where (a_w,b_w) is the positive Stern pair grown from (1,1). Every ordered coprime positive pair occurs exactly once in the complete tree: subtract the smaller coordinate from the larger to determine the last step and descend to (1,1). There are φ(s) pairs with a+b=s. Every such pair occurs at depth ≤s−2, so the error after truncation at n is bounded above by Σ_(s>n+1) s^(q+1). Summing the totient Dirichlet series gives the claimed ratio (the constant 1 is its s=1 term). At q=−2 the series diverges. The sum up to the largest possible s at depth n is O(n) since s≤2^(n+1) and φ(s)≤s.

## A direct proof of pressure above the transition

For the product M_w of the two unit carry shears, let N(w) be its largest column sum. It equals max(a_w,b_w) for the positive start. Matrix norm submultiplicativity makes W_n(q)=Σ_(|w|=n)N(w)^q supermultiplicative when q<0. Hence its logarithmic growth rate P(q) exists. Replacing N by a_w+b_w costs at most a factor 2^|q|. The finite partition identity shows the same exponential rate for Z_n: the last full level gives the lower bound, and summing levels gives the matching upper bound when P>0 (and yields zero rate when P=0).

The Farey interval paired with (a,b) has length 1/(ab); its two children partition it since 1/[a(a+b)]+1/[b(a+b)]=1/(ab). Stop each address at its R-th switch of bit. The resulting words are prefix-free and their Farey intervals have total length one. Indeed the only branches that never stop have finitely many switches, hence are countably many eventually constant addresses; the nested intervals on every such branch shrink to a point. Each stopping word ends in a switch so its coordinates have ratio at most two. Its norm is at least R+1, and therefore

    N(w)^q ≥ [(R+1)^(q+2)/2] · 1/(a_w b_w),     q>−2.

Take R so that the common prefactor exceeds one, then choose a finite subfamily with Σ N(w)^q=σ>1. Concatenations of m such words are distinct by the prefix rule and have total N^q weight at least σ^m. Their lengths range from m to mL, with L the longest chosen word. Some single length has weight at least σ^m/(mL), proving P(q)>0. Using base-two logs, D_q=[−q log₂3+P(q)]/(1−q).

This compares measures of small spatial bins in the additive Rule 90 control. It does not assess a cryptographic primitive or estimate the stationary Rule 30 center. The proof does not claim a sharp asymptotic at the critical value q=−2.

## Replay

105 exact checks compare the finite multiplicity with the totient wherever the full coprime diagonal has arrived. The separate stopping-tree calculation illustrates the prefix-free length sum approaching one.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
let pairs=[[0,1]],checks=0,first=new Map();
for(let n=0;n<=13;n++){
 const c=new Map();
 for(const [a,b] of pairs){
  const s=a+b;c.set(s,(c.get(s)??0)+1);
  if(gcd(a,b)!==1)throw Error([n,a,b]);
 }
 for(let s=1;s<=n+1;s++){
  let phi=0;for(let j=1;j<=s;j++)phi+=+(gcd(j,s)===1);
  if(c.get(s)!==phi)throw Error([n,s,c.get(s),phi]);checks++;
 }
 for(const [a,b] of pairs)if(a&&b){
  const key=[a,b].join();
  if(first.has(key)&&first.get(key)>n)throw Error(key);
  if(!first.has(key))first.set(key,n);
 }
 if(new Set(pairs.map(p=>p.join())).size!==pairs.length)throw Error("duplicate");
 pairs=pairs.flatMap(([a,b])=>[[a,a+b],[a+b,b]]);
}
function trim(a,b,d,last,turns){
 if(turns===3)return 1/(a*b);
 if(d===0)return 0;
 return trim(a,a+b,d-1,0,turns+(last===1))+trim(a+b,b,d-1,1,turns+(last===0));
}
const vals=[8,12,16,20].map(n=>trim(1,1,n,-1,0));
if(vals.some((x,i)=>x<=0||x>=1||(i&&x<vals[i-1])))throw Error(vals);
console.log(checks,vals);
```
