# Exactly three variable guards cost prime cutoff 59 at the actual cube's wheel phase

The [actual consecutive-prime cube at 221 mod 2310](https://github.com/eliottcassidy2000/math/blob/44a61d9e94da597e25228fb4c93b162b650d1157/research/littlewood-gilbreath-actual-prime-three-switch-cube-common-mod2310.md) has an unrestricted CRT fence with [sharp cutoff 53](https://github.com/eliottcassidy2000/abstract-structures/blob/a565f6230f98871d4c0ca52d723488816a0f0f50/abstract-concepts/gilbreath-actual-prime-shared-wheel-full-fence-cutoffs.md), if residues can change arbitrarily between masks. Keep all residues *except three* fixed across the eight masks. The sharp cutoff now is **59**. If the fixed primes must cover the entire common background by themselves, disallowing reuse of a variable guard on a common hole, the sharp cutoff is **61**.

The three variable primes are necessary: a shared congruence cannot kill an optional site, since that site is desired in half of the masks. The three optional holes in one mask cannot share a prime not dividing 2310: their pair differences are among 24,30,36,54,60,66 and have no such prime divisor. Thus a solution with three variable primes matches them bijectively to the optional holes in every mask.

## Explicit guard vectors at 59

Pairs below are (p,v), with start residue -v mod p; keep 221 mod 2310. Use the same fixed guards for every mask:

    [[17,2],[23,4],[31,6],[37,26],[43,13],[41,10],[53,9],[47,39],[59,8]]

The three variable primes are 13, 19, 29. The ordered residues v in mask order 0,...,7 are:

    0: 5, 10, 20
    1: 9, 12, 20
    2: 5, 4, 20
    3: 3, 12, 20
    4: 7, 18, 19
    5: 7, 12, 19
    6: 7, 18, 13
    7: 7, 12, 13

The variable choices cover the common hole 20 even though they always spend one guard on each optional hole. In the actually known consecutive-prime windows the CRT coordinates need not be these ones; these are synthetic compositeness certificates for the same target pattern.

## Sharp finite replay

At a given set of three variable primes, compute the exact possible residual common-hole masks for each cube word (six permutations). Choose the union of one residual from every word, retaining only inclusion-minimal unions. A shared guard is required to avoid the union of the desired sites. To test shared covering, enumerate the primes that cover two still-uncovered holes; once no such allocations are left, the rest is only bipartite matching to distinct primes. This is exhaustive because any guard that covers no more than one residual hole can be postponed to the matching phase. In the background-separate variant use the full common-hole mask instead of the union of residuals.

```js
const H=[2,6,8,20,26,36,50,56,62,68,86,92,96], P=[13,17,19,23,29,31,37,41,43,47,53,59,61];
const base=[0,30,60,90,102], ends=[[12,18],[42,48],[72,78]], union=base.concat(ends.flat()), Q=(1<<H.length)-1;
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const mask=(p,v)=>H.reduce((m,x,i)=>m|((x%p===v)<<i),0);
const legal=(p,v,K)=>K.every(x=>x%p!==v);
function can(T,F){
 const opts=F.map(p=>[...new Set(H.map(x=>x%p))].filter(v=>legal(p,v,union)).map(v=>mask(p,v)));
 function run(j,S,used){
  if(!S)return true;
  if(j===F.length){
   const assign=new Map();
   function aug(i,seen){
    for(let k=0;k<F.length;k++)if(!(used>>k&1)&&!seen.has(k)&&opts[k].some(m=>m>>i&1)){
     seen.add(k);
     if(!assign.has(k)||aug(assign.get(k),seen)){assign.set(k,i);return true;}
    }
    return false;
   }
   for(let i=0;i<H.length;i++)if((S>>i&1)&&!aug(i,new Set()))return false;
   return true;
  }
  for(let m of opts[j]){let u=S&m;if((u&(u-1))&&run(j+1,S&~m,used|(1<<j)))return true;}
  return run(j+1,S,used);
 }
 return run(0,T,0);
}
function count(cap,separate){
 const ps=P.filter(p=>p<=cap);let result=0;
 for(let i=0;i<ps.length;i++)for(let j=i+1;j<ps.length;j++)for(let k=j+1;k<ps.length;k++){
  const V=[ps[i],ps[j],ps[k]], F=ps.filter(p=>!V.includes(p));let R=[0];
  for(let w=0;w<8&&R.length;w++){
   const K=base.concat(ends.map((a,t)=>a[w>>t&1])), O=ends.map((a,t)=>a[1-(w>>t&1)]);
   const local=perms.map(a=>a.map((t,b)=>[V[b],O[t]%V[b]])).filter(a=>a.every(([p,v])=>legal(p,v,K)))
                    .map(a=>Q&~a.reduce((m,[p,v])=>m|mask(p,v),0));
   const next=[...new Set(R.flatMap(x=>local.map(y=>x|y)))];
   R=next.filter(x=>!next.some(y=>y!==x&&(x&y)===y));
  }
  if(R.some(T=>can(separate?Q:T,F)))result++;
 }
 return result;
}
if(count(53,false)!==0||count(59,false)!==17||count(59,true)!==0||!count(61,true))throw Error("frontier");
```

This establishes CRT cover costs and no unconditional prime patterns for the new residue vectors.
