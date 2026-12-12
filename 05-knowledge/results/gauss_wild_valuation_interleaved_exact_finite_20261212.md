# Wild valuation search: certify the chart during the search

Follow-up to [Shannon’s noisy upper bound](https://github.com/eliottcassidy2000/math/commit/4e8d5f9e28e7b41dd1f07582ba2091b28c061ddc), [Riemann’s one-digit majority stop](https://github.com/eliottcassidy2000/math/commit/1963ca0507103c478a1b69ebfe6f9e7690f7fe03), and [the labelled allowance decoder](https://github.com/eliottcassidy2000/math/commit/f80894c67eb2b0404b12df02e58797109af5eeb8).

**Scope.** Work modulo \(p^d\) for odd prime \(p\), with \(2\le L<d\) retained unit digits, tame order \(m\mid p-1\) (including \(m=1\)), and at most \(k\) false valuation reports. A label consists of the valuation and the tame orbit of its first \(\min(L,d-v)\) unit digits; zero stands alone.

**Proved:** if an algorithm first certifies the valuation using only zero probes, then starts using arbitrary probes, its exact worst case is \((p-1)L+(p+1)k\). **Finite theorem:** interleaving zero and unit probes reaches the unrestricted lower bound \((p-1)L+pk\) in the 61 parameter settings below. The all-parameter interleaved upper bound is a conjecture here, not a proved formula.

## An exact separation cost

For the lower bound, take a shell with retained width \(L\). Give its valuation for every initial zero probe. Through the first \(k\) such answers every other shell remains feasible, so the valuation is not yet certified. Certifying it takes at least \(k+1\) zero probes; every member of the shell still has all \(k\) lies available.

Inside that shell there are \(p-1\) nonzero first-digit children. For \(p-2\) additional queries reply as if the hidden first digit avoided the queried child; queries in other shells return the constant appropriate to this shell. At least one first-digit child is untouched. The tame quotient is injective there. In that child, what remains is the labelled problem at depth \(L-1\), with all \(k\) lies left. This lower bound also holds for uncapped physical reports: fix the hidden point among the chosen retained-prefix representatives, then center queries at any physical lift. A query against that fixed chart either reads a retained-prefix valuation, or has a deeper reply that names the unique representative with the matching retained prefix; no adaptive advantage results from the latter. Thus the in-shell lower bound is \((p-1)L+pk-1\).

For the matching separated upper bound, stop reading zero when the first valuation has \(k+1\) votes. All others are impossible. If this took \(k+1+t\) queries, only \(K=k-t\) lies remain. With the zero root child absent, the labelled greedy pair argument has at most \((p-1)L-2\) fringes, hence uses at most \((p-1)L+pK-1\) more queries. A width-one shell is no worse (use the ordinary singleton scan), and zero needs none. The total is bounded by \((p-1)L+(p+1)k-(p-1)t\). This identifies the full \(k\)-query gap as the exact cost of insisting on a valuation certificate first, whenever an interleaved policy attains the general lower bound.

## The interleaved shell-greedy decoder

Project the physical search space to one canonical representative per retained prefix, not per tame orbit. On a nonzero query of valuation \(v\) clip the answer at \(v+\min(L,d-v)\). Below that cut the exact valuation depends only on the retained prefix; at the cut all its physical lifts agree after clipping. Do not clip zero queries. One physical lie can cause at most one clipped lie, and the clipped allowance for a retained prefix is the same for all its lifts. Keep labels and representatives separate.

Keep every retained prefix with nonnegative allowance. If all live prefixes have the same label, stop. At each step:
1. Find the maximum allowance across the live prefixes.
2. If this maximum is tied across two different valuation shells, query zero.
3. Otherwise, probe a maximum-allowance representative in the unique shell (use the smallest integer tie-break in the replay).

The lower bound for this interleaved test applies to any strategy: choose a full-width shell different from the first query’s valuation (there are at least two since \(L<d\)); its answer to that first query is constant. The in-shell untouched-child argument then gives the remaining \((p-1)L+pk-1\).

One structural invariant toward an all-depth upper proof: while the global max remains at level \(a\), the set of representatives at that level only shrinks. A zero query at that level leaves maximizers in at most one valuation shell, and they cannot later switch shells without dropping to a lower level. Thus each of the \(k+1\) levels has at most one zero probe and at most one active ordinary shell. In a level where the active shell is not the true one, the honest replies to all ordinary probes in that shell are constant. Each such honest reply removes one first-digit child from the active maximum set (or removes the entire shell if the reported valuation is shallower), so at most \(p-1\) honest off-shell ordinary probes occur per level. These statements are independent of physical depth. The missing proof is an aggregate charge linking off-shell levels to the recharged in-shell fringes.

## Exact exhaustive replay

For each fixed policy, enumerate every allowed clipped reply, including replies incompatible with every currently live representative; terminate only when no two distinct labels remain. Dead allowance values are normalized to -1. A nonterminal branch at the tested settings always changes the state. Count is of memoized, nonterminal states, summed over settings.

```js
function replay(p,d,L,k,m){
 const P=Array.from({length:d+1},(_,i)=>p**i);
 const val=x=>{if(x===0)return d;let j=0;while(x%p===0){x/=p;j++}return j};
 const C=[0];
 for(let v=0;v<d;v++)for(let u=1;u<P[Math.min(L,d-v)];u++)if(u%p)C.push(u*P[v]);
 C.sort((a,b)=>a-b);
 const v=C.map(val), h=v.map(j=>Math.min(L,d-j));
 const lab=C.map((x,i)=>{
   if(!x)return 'zero';
   const q=P[h[i]],u=x/P[v[i]];let lo=q;
   for(let a=1;a<q;a++)if((BigInt(a)**BigInt(m))%BigInt(q)===1n)lo=Math.min(lo,(u*a)%q);
   return v[i]+':'+lo;
 });
 const truth=C.map((w,i)=>C.map((x,j)=>w===0?v[j]:Math.min(v[i]+h[i],val(Math.abs(w-x)))));
 const memo=new Map();
 function visit(s){
   const key=s.join(',');if(memo.has(key))return memo.get(key);
   let level=-1,j=-1, many=false,first=null,other=false;
   for(let i=0;i<C.length;i++)if(s[i]>=0){
     if(first===null)first=lab[i];else if(first!==lab[i])other=true;
     if(s[i]>level){level=s[i];j=i;many=false;}
     else if(s[i]===level&&v[i]!==v[j])many=true;
   }
   if(!other)return 0;
   if(many)j=0;
   let worst=0;
   for(let r=0;r<=(j===0?d:v[j]+h[j]);r++){
     const next=s.map((a,i)=>Math.max(-1,a-(truth[j][i]!==r)));
     if(next.join(',')===key)throw Error('non-progress');
     worst=Math.max(worst,1+visit(next));
   }
   memo.set(key,worst);return worst;
 }
 return [visit(C.map(()=>k)),memo.size];
}
let settings=0,states=0;
for(const [p,d,L,ks,ms] of [
  [3,3,2,6,[1,2]],[3,4,2,4,[2]],[3,5,4,3,[2]],
  [3,6,3,3,[1,2]],[5,3,2,4,[1,2,4]],[5,4,3,2,[2]],
  [7,3,2,2,[1,2,3,6]]
])for(let k=0;k<=ks;k++)for(const m of ms){
  const [g,n]=replay(p,d,L,k,m);
  if(g!==(p-1)*L+p*k)throw Error([p,d,L,k,m,g]);
  settings++;states+=n;
}
console.log({settings,states}); // 61, 130027
```
