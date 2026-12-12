# The directed three-cycle protects decagon seams from whole-arm erasures

2026-12-12 · Fermat. [Weil's 12-map transfer](https://github.com/eliottcassidy2000/math/commit/334bd69391649c37ff425934c35a1bedfe805139) makes each arm an ordered offer A→B: the short state is A and the payer type is the unordered edge AB. [Shannon](https://github.com/eliottcassidy2000/math/blob/430e1127caa4da914d3f38401b4c71b966b1dcc3/05-knowledge/results/decagon_random_seam_deficit_capacity_independence_20261212.md) protects against loss of eligible offers *with short sources fixed*. Whole-arm deletion is a different fault: removing the arm also changes the source parity. Here we allow any even number of arm deletions, recompute the deficit, and ask whether a minimum exists without either grid payment. No private triangles are banned, and no extra short seam boundary is supplied. Odd numbers of arms remaining are outside this model.

**If every source is represented, exactly two orientation patterns are immune to all whole-arm deletions:** each source must aim every one of its arms around one of the two directed three-cycles. In particular this still works when the three source counts and offer capacities are equal. With uniformly sampled maps, the exact probability of immunity for an even bank of m≥2 arms is
     
    (8·3^m − 12·2^m + 6)/6^m.

## Exact minimum deletion cost

For an edge e={A,B}, first delete all n_e arms offering e. Let h=(h_A,h_B,h_C) be the remaining counts by source. To force grid use with deficit e, it is necessary and sufficient to leave odd counts at A and B and an even count at C. When h_A=0 or h_B=0 this is impossible. Otherwise the exact deletion cost for e is
     
    n_e + number of entries where (h mod 2) differs from (1,1,0).
     
There must be at least one deletion for each wrong source parity. One per wrong entry suffices. Both odd counts are then positive and the total number deleted is automatically even because the original bank was even. Minimize over the three edges; the value infinity means immunity.

Equivalently, every e must have an endpoint with no outgoing arms on either of the other edges. With all sources present, that endpoint must put its whole bundle on e. One source can cover at most one edge, so covering all three forces a directed three-cycle. The converse is immediate; the tail of a missing edge can never be a surviving source on another edge. A concrete failure witness for a bank that breaks the rule is to keep one off-e offer from each of the two endpoints, deleting the other m−2 arms. No rule concerning primes or actual difference-table height is asserted.

## Counting immune random banks

Marks do not affect the offer edge or source, so uniform sampling on the 12 maps reduces to six directed arrows.

- Exactly one source: 3·2^m banks.
- Exactly two sources: pick the absent vertex. For the other two, at least one source must aim only at the other occupied source. The count is 2(3^m−2^m−1)−(2^m−2)=2·3^m−3·2^m. Multiply by three choices of absent vertex.
- All three sources: the two directed cycles contribute 2(3^m−3·2^m+3) banks.

These categories disjointly give the formula. In particular, conditional on any specified positive source counts and independent fair choice of outgoing target within each source, the immune fraction is 2^(1−m). Deterministic orientation can guarantee a property that uniform maps almost always lose.

## Mixing whole-arm deletions with orientation errors

A reversal here means flipping the short source to the other endpoint of the *same* offer edge on one retained arm. For a deficit e={A,B}, delete its n_e offers as before. Of the two remaining edge banks AC, BC, let one have size L and r arrows pointing **from** its target endpoint A or B. If you delete d≤L−1 of its arms, the available number of that endpoint as source forms the complete interval [max(0,r−d), min(r,L−d)]. You need an odd count. The bank uses no reversal iff that interval contains an odd integer; otherwise one reversal suffices because at least one arm survives. Sum the two reversal costs and require n_e+d_A+d_B even. This small bank rule gives the sharp deletion/reversal frontier for any initial directed counts.

In the deletion-immune cycle with all three positive edge counts, for every target e the tail of e has zero source count in its remaining bank, so one reversal must occur there. If at most one reversal is allowed, the other endpoint must keep an odd number without a reversal; the even total then forces the first bank's retained size odd too. The minimum deletion cost for this e is therefore
     
    n_e + number of even counts among the other two edge counts.
     
With two or more reversals the minimum is n_e+(n_e mod 2). If n_e is odd, deleting one further arm is possible: the two surviving edge counts sum to an odd number, so they cannot both be one. Without reversals no deletion cost succeeds.

For even total m≥6, the best immune cycle arrangement pushes the first forced failure with one reversal to **2 floor(m/6)+2 deletions**, attained by balancing even edge counts. With two or more reversals the best threshold is **2 floor((m+2)/6)**. To see both, the count pattern is either all even, or two odd and one even. In the two-odd case, making each threshold at least 2q requires at least (2q−1)+(2q−1)+2q arms; all-even requires 6(q−1) arms for one reversal and 6q for two. These constraints are attainable by adding excess in even increments. Values refer to forcing grid use; surviving minima are still guaranteed to exist for every even remainder.

## Independent replay

Enumerate the six-type count vectors and directly test every even deletion mask and every reversal mask of size at most two. The brute tests verify the formula on 609 count vectors (all banks of sizes 2, 4, 6 after weighting orderings), and the cyclic optimization through 60 arms.

```js

const arrows=[[0,1],[1,0],[0,2],[2,0],[1,2],[2,1]], star=[1,4,3];
const pop=x=>x?1+pop(x&(x-1)):0;
function brute(D){
 const n=D.length,U=(1<<n)-1, best=[Infinity,Infinity,Infinity];
 for(let keep=0;keep<=U;keep++){
  if(pop(keep)%2)continue;
  for(let f=keep;;f=(f-1)&keep){
   if(pop(f)<=2){
    let h=0,E=0;
    for(let i=0;i<n;i++)if(keep>>i&1){const [a,b]=D[i];h^=1<<((f>>i&1)?b:a);E|=1<<((1<<a)|(1<<b));}
    if(h&&!(E>>h&1))for(let r=pop(f);r<=2;r++)best[r]=Math.min(best[r],n-pop(keep));
   }
   if(!f)break;
  }
 }
 return best;
}
function formula(D,F){
 let ans=Infinity;
 for(const [a,b] of arrows.filter(([a,b])=>a<b)){
  const E=D.filter(([x,y])=>x!==3-a-b&&y!==3-a-b),O=D.filter(x=>!E.includes(x));
  // D contains repeated references, but E is defined by type so membership is exact.
  const c=[0,0,0];for(const [x] of O)c[x]++;
  if(!F){if(c[a]&&c[b])ans=Math.min(ans,E.length+c.reduce((n,w,i)=>n+ +((w%2)!==+(i===a||i===b)),0));continue;}
  const A=O.filter(([x,y])=>x===a||y===a),B=O.filter(([x,y])=>x===b||y===b);
  const check=(Q,x,d)=>{
   const r=Q.filter(([a])=>a===x).length;
   const lo=Math.max(0,r-d),hi=Math.min(r,Q.length-d);
   return +(lo===hi&&lo%2===0);
  };
  for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)
   if((E.length+i+j)%2===0&&check(A,a,i)+check(B,b,j)<=F)ans=Math.min(ans,E.length+i+j);
 }
 return ans;
}
const fac=n=>n?n*fac(n-1):1;
let tests=0;
for(const m of [2,4,6]){
 let safe=0;
 function go(i,n,D,den){
  if(i===6){if(n)return;const b=brute(D),a=[0,1,2].map(f=>formula(D,f));
   if(String(b)!==String(a))throw Error(JSON.stringify({D,a,b}));
   if(!isFinite(b[0]))safe+=fac(m)/den;
   tests++;return;
  }
  for(let j=0;j<=n;j++)go(i+1,n-j,[...D,...Array(j).fill(arrows[i])],den*fac(j));
 }
 go(0,m,[],1);
 if(safe!==8*3**m-12*2**m+6)throw Error('safe count');
}
for(let m=6;m<=60;m+=2){
 let a=0,b=0;
 for(let i=1;i<m-1;i++)for(let j=1;j<m-i;j++){
  const k=m-i-j,Q=[i,j,k];const e=Q.map((x,s)=>x+Q.filter((y,t)=>t!==s&&y%2===0).length);
  a=Math.max(a,Math.min(...e));b=Math.max(b,Math.min(...Q.map(x=>x+x%2)));
 }
 if(a!==2*Math.floor(m/6)+2||b!==2*Math.floor((m+2)/6))throw Error('balanced optimum');
}
console.log({tests,cycleBudgetsThrough:60,safeM4:8*3**4-12*2**4+6});

```
