# Sharp anchor congestion when whole sites and individual switches can both be lost

A switch is a unit-coefficient positional polynomial preserving moments 0 through k−1, k≥2. A **site erasure** discards *every template touching that physical site*. It does not splice out the monomial and keep the rest. Also allow e individual template erasures and f site erasures. After any such faults require the surviving jumps at each integer radix b≥2 to have gcd (b−1)^k b^h with 0≤h≤H.

This is the grouped-loss counterpart to [the individual-erasure anchor tradeoff](https://github.com/eliottcassidy2000/math/blob/e0a6ccfbb3cbeca405b9619865d2f4e04ffb7d51/research/prouhet-anchor-precision-overlap-sharp-tradeoff.md). Put D=H+1. If D≤f it is impossible. Otherwise divide e+1 by D−f:
```
e+1 = a(D−f)+s,   0≤s<D−f.
N = aD                    if s=0,
N = aD + f + s            if s>0.
```
Exactly **N** early starts are necessary and sufficient. They can be balanced over the D sites with no later contacts. Thus if N=qD+r, the sharp peak occupancy is ceil(N/D) and the sharp number of pair/site contacts is D·binom(q,2)+rq. Equivalently the least worst loss exponent at peak occupancy at most c is **f+ceil((e+1)/c)−1**. Unlike individual faults, adding copies at an existing site cannot buy back the first f sites.

**Necessity.** At any prime dividing b, the valuation in a shifted template is exactly v_p(b) times its starting site. Delete the f most occupied early starting sites; delete e more surviving early templates. So the bottom D−f occupancies must sum to at least e+1. For a fixed total N, balancing maximizes that bottom sum: transferring a unit from a largest entry to a smallest entry when they differ by ≥2 cannot decrease the sum of the D−f smallest entries. For the balanced list it is q(D−f)+max(0,r−f), giving the formula. Peak and pair bounds follow by balancing and are nondecreasing in the total. With cap c, the bottom sum cannot exceed c(D−f); putting c starts in each bin shows the threshold for H is sharp once sufficiency is proved.

**Sufficiency.** Use balanced early starts for N full parity stencils, each the product of k binomials on distinct prime lengths. Use a disjoint prime family per stencil, and a final product stencil from a separate prime family parked entirely beyond these. Choose each stencil's first step longer than H and all previous tails, and each later step longer than the running sum. This leaves contacts only among equal starts. Any site attack that hits an early stencil removes either an entire anchor class or just one stencil, so its effect on the early count is no worse than deleting up to f full classes. Thus some early stencil survives. At least two templates survive: if the final one is present, it supplies the second. If it is lost as an individual template the attack has at most e−1 other individual erasures. If it is lost via a site the attack has at most f−1 early site erasures, and the f-th largest balanced occupancy is ≥1 whenever f>0. Either way at least two early stencils survive.

The divided unshifted jumps of any pair have gcd one in every radix by disjoint prime step families. In fact the [integer-polynomial Bézout decoder](https://github.com/eliottcassidy2000/math/blob/591ebeee8c7af331e4737723b0300a436ab4293d/research/prouhet-universal-erasure-bezout-before-radix-specialization.md) already gives the ideal ((1−z)^k z^h), taking the pair to include a survivor of minimum starting site h. The geometric and arithmetic guarantees therefore hold simultaneously. The result optimizes *anchor count, peak, and contacts*, not total mark count or span.

**Example.** Two site and two individual erasures with H=3 need seven early starts: 2,2,2,1, peak two, three meeting pairs. This is not the same as erasing four switches, which would need only five early starts. The replay builds a 62-mark, 270-slot example for moments through degree two and verifies every allowed attack on its actual supports. The minimum H at peak two is three. The [Gilbreath grouped flag census](https://github.com/eliottcassidy2000/abstract-structures/blob/0e2e14037b2427586d6e53a4fdeeecab53b318f1/abstract-concepts/gilbreath-cap42-mixed-flag-and-shift-faults.md) uses the same worst-group deletion operation, but success there is a Hamming distance rather than a prime valuation. Neither result controls prime-weighted cancellation in the triangle deficit.

```js
const e=2,f=2,H=3,starts=[0,0,1,1,2,2,3];
const ck=x=>{if(!x)throw Error("certificate");};
const primes=Array.from({length:500},(_,i)=>i).filter(p=>p>=5&&!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0));
const B=[],used=new Set(),occupied=new Set(starts);
function support(T,a){let M=new Map([[a,1]]);for(const t of T){const N=new Map(M);for(const [x,c] of M)N.set(x+t,(N.get(x+t)??0)-c);M=N;}return [...M].filter(([,c])=>c).map(([x,c])=>{ck(Math.abs(c)===1);return x;});}
for(const a of starts){
 let selected;
 for(let i=0;i<primes.length&&!selected;i++)for(let j=i+1;j<primes.length&&!selected;j++)for(let k=j+1;k<primes.length&&!selected;k++){
  const T=[primes[i],primes[j],primes[k]];
  if(T.some(x=>used.has(x))||T[2]===T[0]+T[1])continue;
  const S=support(T,a);if(S.length===8&&S.every(x=>x===a||!occupied.has(x)))selected=[T,S];
 }
 ck(selected);const [T,S]=selected;T.forEach(x=>used.add(x));S.forEach(x=>occupied.add(x));B.push([a,T,S]);
}
const a=Math.max(...occupied)+1;
B.push([a,[1,2,3],support([1,2,3],a)]);
const site=new Map;
B.forEach(([, ,S],i)=>S.forEach(x=>site.set(x,(site.get(x)??0)|(1<<i))));
let pairs=0,peak=0;
for(const v of site.values()){let c=0;for(let w=v;w;w&=w-1)c++;pairs+=c*(c-1)/2;peak=Math.max(peak,c);}
ck(peak===2&&pairs===3);
const V=[0,...site.values()],n=B.length,all=(1<<n)-1;
for(const v of V)for(const w of V)for(let i=0;i<=n;i++)for(let j=0;j<=n;j++){
 const live=all&~(v|w|(1<<i)|(1<<j));ck((live&(live-1))!==0);ck((live&127)!==0);
}

```

## The example has a sharp 58-mark refinement

At H=3, any solution with only seven templates has all seven early. The two heaviest start sites contain at least four; using those site losses and at most two more individual losses can leave exactly one template (or wipe them all out). A lone normalized polynomial cannot equal a unit in absolute value at every b≥2: its shift is determined at primes dividing b, and a constant unit would make the original unshifted stencil ±(1−z)^3, not a unit-coefficient stencil. Thus eight templates are necessary.

Also at least five templates must have nonzero P(−1). If at most four do, target up to two by hitting a site on each and then erase the remaining at most two individually. All surviving jumps at radix 2 would be divisible by 3. Each parity template costs at least eight marks, and every other nonzero degree-two template costs at least six by Newton identities. This gives 5·8+3·6=58.

The attaining layout puts six marks on one template at each doubled site (steps p,2p,3p). The other template at each doubled site and the single templates at 3 and 4 use eight marks, from distinct odd prime steps. Every large stencil's prime family is disjoint from each other stencil's step primes; only pairs of small stencils need not be compatible. The five large supports are disjoint, so at least one large stencil always survives; any second survivor pairs with it. A low surviving start can always be chosen in this pair. The explicit 218-slot layout below attains 58 marks, peak two and three contacts. The width is not asserted optimal.

```js
const e=2,f=2,H=3,starts=[0,0,1,1,2,2,3];
const ck=x=>{if(!x)throw Error("certificate");};
const primes=Array.from({length:500},(_,i)=>i).filter(p=>p>=5&&!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0));
const B=[],used=new Set(),occupied=new Set([...starts,4]);
function support(T,a){let M=new Map([[a,1]]);for(const t of T){const N=new Map(M);for(const [x,c] of M)N.set(x+t,(N.get(x+t)??0)-c);M=N;}return [...M].filter(([,c])=>c).map(([x,c])=>{ck(Math.abs(c)===1);return x;});}
for(const [idx,a] of [...starts,4].entries()){
 let T=null,S=null,L=null;
 if(idx<6&&idx%2===0){
  for(const p of primes){if(used.has(p))continue;const u=[p,2*p,3*p],v=support(u,a);
   if(v.every(x=>x===a||!occupied.has(x))){T=u;S=v;L=[p];break;}}
 }else{
  for(let j=0;j<primes.length&&!T;j++)for(let k=j+1;k<primes.length&&!T;k++)for(let l=k+1;l<primes.length&&!T;l++){
   const u=[primes[j],primes[k],primes[l]];if(u.some(p=>used.has(p))||u[2]===u[0]+u[1])continue;
   const v=support(u,a);if(v.every(x=>x===a||!occupied.has(x))){T=u;S=v;L=u;}
  }
 }
 ck(T);L.forEach(p=>used.add(p));S.forEach(x=>occupied.add(x));B.push([a,T,S]);
}
const site=new Map;
B.forEach(([, ,S],i)=>S.forEach(x=>site.set(x,(site.get(x)??0)|(1<<i))));
let pairs=0,peak=0;
for(const v of site.values()){let c=0;for(let w=v;w;w&=w-1)c++;pairs+=c*(c-1)/2;peak=Math.max(peak,c);}
ck(peak===2&&pairs===3);
const V=[0,...site.values()],n=B.length,all=(1<<n)-1;
for(const v of V)for(const w of V)for(let i=0;i<=n;i++)for(let j=0;j<=n;j++){
 const live=all&~(v|w|(1<<i)|(1<<j));ck((live&(live-1))!==0);ck((live&127)!==0);ck((live&234)!==0);
}
ck(B.reduce((a,[,,S])=>a+S.length,0)===58);

```
