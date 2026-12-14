# Opposite Pascal ribs: all coordinatewise optimal budgets, even when total parity is zero

Ramanujan's [weighted dyadic theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/052fd2420c4d583b44676e3ed1d8776c976463d5/cards/marked-ray-escape/gilbreath-dyadic-joint-rib-toll.md) treats odd total parity and linear prices. We use the shared-input transform to get the full discrete tradeoff and classify all attaining parity tapes, also at even total parity.

Let x be the nonzero left Pascal edge and y=Zx its right edge, where (Zx)[S]=Σ_{T⊇S}x[T] over F₂ on the k-bit subset cube. This is the normalized parity read of any positive half-gap packet of length 2^k with all gaps divisible by an odd m. Let d be the largest |S| with x[S]=1. Then y has the same maximum degree and the same degree-d support.

**Theorem.** Write A=wt(x), B=wt(y). Then floor(log₂ A)+floor(log₂ B)≥d. For fixed d the entire coordinatewise Pareto frontier consists of (2^j,2^(d−j)), 0≤j≤d. For each such pair the attaining x are exactly the indicators of intervals [I,K] in the subset lattice with |K|=d and |K\I|=j. The original top parity tape consequently consists of exactly those addresses T with T∩K=I, with all k−d other bits free. Named edge tapes at this pair number binom(k,d)binom(d,j). In particular AB≥2^d, with equality only at the named frontier tapes.

## Full-degree case

If x at the full set is one, split x=(u,v) into bit halves; v ends in one. Then y=(Z'(u+v),Z'v). If u ends in zero, both u+v and v end in one; select the one with smaller transformed weight, ≤B/2. Its input weight is ≤A. Induction proves the claimed sum of integer floors. If u ends in one, both u and v end in one; select the smaller input weight, ≤A/2. Its transform weight is ≤B, since Z'u=Z'(u+v)+Z'v. This proves the other branch. The base case is the single bit, A=B=1.

For equality at (A,B)=(2^j,2^(k−j)), the first branch forces both output halves to have B/2 bits: by induction either would otherwise need input weight larger than A. Then both inputs need weight ≥A, hence wt(v)=A and u=0. In the second branch both input halves have weight A/2. Both Z'u and Z'v then need weight ≥B, but Z'v is one output half, so the other half vanishes and u=v. The respective boundary cases B=1 and A=1 make the relevant branch impossible rather than requiring a fractional count. Peeling these two choices through each coordinate gives exactly an interval ending at the full set. Conversely an interval realizes the prescribed weights by direct summation.

## Degree reduction and equality

Take a named d-set K with x[K]=1. Define the projection p[S]=Σ_{C⊆[k]\K} x[S∪C] for S⊆K. Then p[K]=1 since no higher-degree coefficient survives, and Z_K p is precisely y restricted to subsets of K. Neither operation increases weight. Apply the full-degree theorem to the projected pair. At a frontier pair both projected weights must equal the original weights, since the projected product is at least 2^d. Hence y is supported on subsets of K; the upper transform is involutive and preserves this support, so x is supported there too. Full-degree classification finishes the proof. The formula for the input parity tape follows by applying the lower subset transform again.

## A certificate from three prime endpoints

With even total divided-gap parity, d≤k−1. If any coordinate half of the top word has odd parity then d=k−1, since the left Pascal mark at the corresponding (k−1)-set sums exactly that half. For the first physical half, this takes only the endpoints and the middle prime: the end primes agree mod 4 and the middle prime is opposite. The factor m dividing the half-gaps is odd, so dividing by it preserves parity. This certifies the entire frontier at d=k−1 even though the full-depth parity bit is zero. The frontier charges the **two named ribs**; a single wall route may use neither or only the cheaper one. Positive integer gap heights cost at least their parity contributions, but need not reach the parity optimum.

Below 2,000,000 there are 47 windows of eight consecutive half-gaps with their nine primes all in one class mod 6. Of those, 23 have even sum parity, and all 23 nevertheless have d=2. Example certified by endpoints and midpoint: (406969, 406981, 406993, 407023, 407047, 407059, 407083, 407119, 407137), with left/right weights (3,6). This is a finite audit, not a density claim.

Source roles: a [dyadic address basis](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-phase-basis-disjoint-norm-addresses.md) suggests marking a highest nonzero address, but here multiple top supports can survive; the [saturated spine-distance card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/gilbreath-saturated-sibling-distance.md) separates per-rib costs from the route that incurs them; the [two-sided fixed-wheel ramp](https://github.com/eliottcassidy2000/math/blob/02e6427e9613e06f554f14b54707377186fe1de3/research/weil_gilbreath_two_toll_sharp_on_every_finite_prime_wheel_20261214.md) explains why this dyadic result should not be extrapolated to all packet lengths.

## Exact replay

```js
function run(){
const wt=x=>{let a=0;for(;x;x&=x-1)a++;return a},lg=x=>31-Math.clz32(x);
function z(x,k){let y=0;for(let a=0;a<1<<k;a++){let t=0;for(let b=a;b<1<<k;b++)if((a&b)===a)t^=x>>b&1;y|=t<<a}return y}
let checked=0,extreme=0;for(let k=0;k<=4;k++)for(let x=1;x<1<<(1<<k);x++){
 let d=-1,top=0;for(let a=0;a<1<<k;a++)if(x>>a&1){const h=wt(a);if(h>d){d=h;top=a}}
 const A=wt(x),B=wt(z(x,k));if(lg(A)+lg(B)<d)throw Error("floor budget");
 const minimal=A*B===1<<d;let cube=false;
 for(let b=top;;b=(b-1)&top){let mask=0;for(let a=0;a<1<<k;a++)if((a&b)===b&&(a&~top)===0)mask|=1<<a;if(mask===x)cube=true;if(!b)break;}
 if(minimal!==cube)throw Error("classification");checked++;if(minimal)extreme++;
}
const limit=2_000_000,tab=new Uint8Array(limit+1),P=[];
for(let p=2;p<=limit;p++)if(!tab[p]){P.push(p);for(let q=p*p;q<=limit;q+=p)tab[q]=1;}
const counts={};let witness;
for(const N of [4,8,16]){let total=0,evenSeen=0,use=0,eq=0;
 for(let start=2;start+N<P.length;start++){const Q=P.slice(start,start+N+1);if(Q.some(p=>p%6!==Q[0]%6))continue;
  total++;let w=0;for(let j=0;j<N;j++)w|=(((Q[j+1]-Q[j])/6)&1)<<j;
  if(wt(w)%2)continue;evenSeen++;if(!w)continue;
  const k=lg(N),X=Array.from({length:N},(_,j)=>(w>>j)&1);for(let i=0;i<k;i++)for(let j=0;j<N;j++)if(j&(1<<i))X[j]^=X[j^(1<<i)];
  const x=X.reduce((v,b,j)=>v|(b<<j),0),A=wt(x),B=wt(z(x,k));let d=-1;for(let a=0;a<N;a++)if(x>>a&1)d=Math.max(d,wt(a));
  if(d===k-1){use++;if(N===8&&(Q[0]-Q[4])%4&&!witness)witness={Q,d,A,B,mid:Q[4]};if(A*B===1<<d){eq++;if(N===16&&!witness)witness={Q,d,A,B,left:X.join(""),right:Array.from({length:N},(_,j)=>(z(x,k)>>j)&1).join("")}}}
 }
 counts[N]={total,evenSeen,use,eq};
}
return{checked,extreme,counts,witness};
}
console.log(run());
```
