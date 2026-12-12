# The crown ratio at infinity is an exact word ultrametric

The [raw high-coefficient decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1797065472577429) and [two-sided jets at −1](https://github.com/eliottcassidy2000/math/commit/9c1e0fa042ed085ffa9227f8d162bf0709e135f4) are distinct observers. Normalize the former by the transitive-subset polynomial and it becomes a transport rule: **identical suffixes multiply all differences by the same inverse product**. This gives the exact pairwise valuation, a sharp two-ended read budget even at 2, and a mixed-characteristic slope where the weight of A switches.

## 1. Two unmarked deck polynomials, one ratio

For the [five-vertex invisible A/B cube](https://github.com/eliottcassidy2000/math/commit/63f5fecd30a181a40c35a443b2243ec44906d2ef), write

    T_A=1+5x+10x²+7x³+2x⁴,      T_B=T_A−x⁴,
    λ_A=3, λ_B=2.

For a word w=w₁…w_k, let P(w)=∑_i λ_(w_i)∏_(j<i)T_(w_j) be the forward crown after subtracting the wrapper contribution and dividing by 1+x, and Q(w)=∏_j T_(w_j). Both are ordinary deck statistics. In fact if U_T is the polynomial counting all transitive subsets of the wrapped tournament, U_T=(1+2x)Q+x²: a set containing both wrapper vertices and any core vertex contains the wrapper triangle, and a set with at most one wrapper is transitive precisely when its core is. In a fixed weight slice Q is known in advance.

At z=1/x form the reverse Laurent observer

    G(w)=P(w)/Q(w)=sum_i λ_(w_i) / [∏_(j≥i) T_(w_j)].

For concatenation w=uv it obeys the exact rule

    G(uv)=G(v)+G(u)/Q(v).

This is a marked transport equation, not a claim that raw crown coefficients alone enjoy the same valuation. Observing normalized coefficients may require arithmetic with both deck series; their count is not the number of raw deck coefficients needed to manufacture the ratio.

## 2. Exact valuation and the sparse decoder

For distinct words of the same length, take their longest common suffix s. In F_p[[z]],

    ord_z(G(w)−G(w')) =
       4 |s| + 4,                   p odd,
       3 #A(s) + 4 #B(s) + 3,       p=2.

Indeed odd p gives both T factors order −4 in the parameter z and the two leading tags of the two ratios are 3/2 and 2, distinct by a unit. At a last-letter disagreement all earlier summands start at degree ≥8. At 2 the A ratio has order 3, while a B suffix is silent and any earlier nonzero term acquires the positive degree of that B. Thus the mismatch is detected at degree 3 before any earlier contribution can interfere. Divide by Q(s) to obtain the formula. Reversing the word proves the prefix counterpart. The first formula holds modulo every odd modulus, with a unit coefficient at the advertised index.

This also decodes without a prior A/B weight if Q itself is supplied. At odd p, after a suffix of m letters is known, subtract its entire known rational contribution and read degree 4(m+1). Multiply that coefficient by the product of the suffix leading coefficients, and it is exactly the next tag, 3/2 or 2. Thus the fixed grid 4,8,…,4k gives k **normalized** coefficients. At 2, after a known suffix of weighted degree D, read degree D+3 after subtracting that suffix. A nonzero tag reads A, zero reads B. Update D by 3 or 4. This also uses k normalized coefficients, adaptively. The direct raw high-coefficient theorem is preferable when its known-weight hypotheses apply and raw access is priced differently; these are joint-comparison and normalized transport statements.

In the mixed characteristic chart use the Gauss valuation v(p)=1, v(z)=ρ>0 on Q_p(z) (minimum over monomials, extended to fractions). For odd p the formula is 4ρ(|s|+1). At p=2 put

    d_A(ρ)=max(3ρ,4ρ−1),       d_B(ρ)=4ρ.

Then the exact difference valuation is ∑_(i∈s)d_(w_i)(ρ)+d_A(ρ). The only turning point in the price of an A is ρ=1. In fact v(T_A)=−d_A because its degree-four coefficient is 2 and its degree-three coefficient is odd; even at the tie, the two different monomials do not cancel in a Gauss valuation. B contributes −4ρ. Before division by the common suffix, an A-ending word has a unique lowest term of valuation d_A, whereas a B-ending word has valuation at least min(1+4ρ,d_A+4ρ)>d_A. Reduction to characteristic two gives the 3,4 weighting above. This is the exact analogue of carrying the comparison across both a finite residue and an infinite chart without assuming a coefficientwise lift.

## 3. Sharp two-ended truncation budget at infinity

Fix a nonconstant weight slice with a copies of A and b copies of B. Use ordinary z-adic Laurent jets, retaining coefficients of degrees strictly less than M from G(w) and strictly less than N from G(reverse(w)). A pair is hidden exactly if its common suffix and prefix prices meet the two budgets.

At odd p one can just count the retained nontrivial grid reads: if the forward and reverse numbers are m and n, recovery is equivalent to m+n≥a+b−1. Without known weight this becomes m+n≥a+b (word length known). For known weight, the only unseen one-letter interior is then forced; one read short, a pair AB and BA can fill a remaining interval, with common extra letters if needed. These are exact thresholds, not just sufficient ones.

At 2 let T=3(a−1)+4(b−1) and set

    S_(a,b)={3i+4j: 0≤i≤a−1, 0≤j≤b−1}.

The two jets fail to distinguish the whole slice **if and only if**

    S_(a,b) intersects [M−3, T+3−N].

Indeed the distinct equal-weight interior must contain at least one A and one B. The common guards can therefore use at most a−1 A's and b−1 B's. If there are any unused letters in those limits, assigning them to the guards can only help a collision. Conversely any allocation of all allowed guard letters is witnessed by an adjacent AB/BA swap in the middle. With suffix weight S, its two squared-off readings first differ at S+3 and T−S+3. Equivalently, the set of blind pairs is governed exactly by the restricted 3-and-4 sumset, including its small holes.

The least possible total M+N is T+4: one direction of length T+4 suffices, and any smaller total leaves an integer interval containing at least one attained weight. For the latter, the attained weights contain a monotone route from 0 to T with steps 3 or 4, so there is no internal hole of four consecutive integers. The only way to move the whole interval beyond an endpoint already costs T+4 on that side. If the object is to minimize the longer rather than total jet, the exact optimum is

    M=N=4+max_(S∈S_(a,b)) min(S,T−S),

and selecting the same maximum allowed budget on both sides cannot hurt. This separates total precision from balance. Each collision witness uses just the two adjacent differing slots and so is at distance two in the [full unlabelled convex cube](https://github.com/eliottcassidy2000/math/blob/2e43bb3ce6dbf56eb04157ba020c548c9b101e58/05-knowledge/results/hardy_indexed_invisible_tournament_cube_geodesic_convexity_20261212.md), even when the two end jets are quite long.

The formula is a two-mark arithmetic dictionary on these tournaments. It says which marks are enough for this normalized carrier, not that an absolute shtuka has been constructed.

## Exact replay

The replay checks 434,350 directed Laurent order comparisons, 24,892 two-ended budget decisions and 2,550 decoded words for p=2,3,5,7,11 through eight slots.

```js

const rev=w=>[...w].reverse().join("");
const T=[[1,5,10,7,2],[1,5,10,7,1]];
function divrev(a,b,p,N){
 const mod=x=>(x%p+p)%p;
 let P=T[b].map(mod);while(!P.at(-1))P.pop();P.reverse();
 const d=P.length-1,z=Array(N).fill(0),ip=[...Array(p).keys()].find(x=>x*P[0]%p===1);
 for(let t=0;t+d<N;t++){
  let c=a[t]??0;for(let j=1;j<=t&&j<P.length;j++)c-=P[j]*z[t+d-j];
  z[t+d]=mod(c*ip);
 }return z;
}
function G(w,p,N){
 let z=Array(N).fill(0);
 for(const v of w){const d=+v;z[0]=(z[0]+3-d)%p;z=divrev(z,d,p,N);}
 return z;
}
function common(u,v,p){
 let i=u.length-1,z=0;while(i>=0&&u[i]===v[i]){z+=p===2&&u[i]==="0"?3:4;i--;}
 return z+(p===2?3:4);
}
let all=0,jet=0,decoded=0;
for(let k=1;k<=8;k++)for(let p of [2,3,5,7,11]){
 const N=4*k+4,seq=[];
 for(let i=0;i<2**k;i++){const w=i.toString(2).padStart(k,"0");seq.push([w,G(w,p,N),G(rev(w),p,N)]);}
 const H=(suffix,j)=>G(suffix,p,N)[j];
 for(let i=0;i<seq.length;i++){
  const [w,U,UR]=seq[i];
  let s="",D=0,cost=0;while(s.length<k){
   if(p!==2){const j=4*(s.length+1);let lead=1;for(const h of s)if(h==='0')lead=lead*2%p;const tag=(U[j]-H(s,j)+p)*lead%p;
    const A=[...Array(p).keys()].find(x=>2*x%p===3%p);
    if(tag!==A&&tag!==2%p)throw Error("tag");
    s=(tag===A?"0":"1")+s;cost++;
   }else{
    const j=D+3;cost++;
    if(U[j]!==H(s,j)){s="0"+s;D+=3;}else{s="1"+s;D+=4;}
   }
  }
  if(s!==w||cost!==k)throw Error("decode");
  decoded++;
  for(let j=0;j<i;j++){const [v,V,VR]=seq[j];let l=U.findIndex((x,i)=>x!==V[i]),r=UR.findIndex((x,i)=>x!==VR[i]);if(l!==common(w,v,p)||r!==common(rev(w),rev(v),p))throw Error("order");all+=2;}
 }
 if(p!==2||k<2)continue;
 for(let a=1;a<k;a++){
  const B=k-a,T=3*(a-1)+4*(B-1),m=[];
  const Z=seq.filter(([_w],i)=>_w.split("0").length-1===a);
  for(let i=0;i<Z.length;i++)for(let j=0;j<i;j++){
   const [w,U,V]=Z[i],[v,X,Y]=Z[j];
   m.push([U.findIndex((x,i)=>x!==X[i]),V.findIndex((x,i)=>x!==Y[i])]);
  }
  const g=[];for(let i=0;i<a;i++)for(let j=0;j<B;j++)g.push(3*i+4*j);
  for(let M=0;M<=N;M++)for(let K=0;K<=N;K++){
   if(m.some(([l,r])=>l>=M&&r>=K)!==g.some(S=>S>=M-3&&S<=T+3-K))throw Error("budget");
   jet++;
  }
 }
}
console.log({all,jet,decoded});

```
