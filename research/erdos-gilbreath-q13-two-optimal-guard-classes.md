# Exactly two q=13 guard classes at the optimal prime cap

[Lagrange proved that the extremal 16-mark template needs cap 89 and every prime through that cap](https://github.com/eliottcassidy2000/math/blob/36b5961dc14b57bd5e91604136ff086187d749c7/research/lagrange-gilbreath-q13-guard-exact-largest-prime-89.md). At this cap there are **exactly two** possible CRT classes, not just one bank or one example. They share these 22 guard choices (prime: forbidden offset residue):

    2:1 3:2 5:2 7:6 11:10 13:9 17:2 19:10 23:16 29:7 31:26
    37:4 41:24 43:30 47:15 53:31 59:7 61:46 73:2 79:40 83:31 89:18

Only offsets 166 and 234 remain to be covered. Primes 67 and 71 can each cover either, but not both. The two perfect matchings give
```
67:32 and 71:21   x ≡ 17032954325921387893192824325317433
67:33 and 71:24   x ≡ 16948012427195746866684298124093323
```
with common modulus 23768741896345550770650537601358310. The second assignment therefore gives the smaller nonnegative representative among all optimal-cap guard classes. This is a literal two-by-two matching switch, like the [named pairs in the tournament reconstruction bank](https://github.com/eliottcassidy2000/math/blob/5a7e11dbee452dad38c4b18c3cfecb81ea8d92b9/research/erdos-bsd-mixed-bank-direct-cyclic-square.md), not two separate unconstrained hole repairs. The guard forces unmarked numbers composite; it does not make the 16 marks prime.

## Exhaustion and replay

Fix the unique choices at 2,3,5,7. Use Lagrange's result that all remaining primes through 89 are necessary. Enumerate the primes in fixed order, branching over each protected residue at that prime. The state is exactly the next prime and the remaining holes. Sum, rather than deduplicate, children that produce the same remaining set: the chosen residue is part of the CRT class. Discard a child with zero marginal coverage, since then that prime would be globally redundant in any completion. Also require it to cover any holes not touchable by a later prime. Finally, prune if the sum of maximum marginal capacities is less than the number of remaining holes. None of these prunes drops a valid cover. The replay counts exactly two completions in 37,494 visited states (including repeated and terminal states), and checks the two displayed classes independently.

```js
function proof(preDrop=0,cap=89,drop=0){

const marks=[0,28,58,60,64,96,130,136,144,180,214,220,228,264,298,304];
const Pr=[...Array(114).keys()].filter(p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(t=>p%t));
const small=[2,3,5,7].filter(p=>p!==preDrop),holes=[...Array(305).keys()].filter(x=>!marks.includes(x)&&small.every(p=>marks.some(y=>y%p===x%p)));
const C=Pr.slice(4).map(p=>{const a=[];for(let r=0;r<p;r++)if(!marks.some(x=>x%p===r)){const H=holes.flatMap((x,i)=>x%p===r?[i]:[]);if(H.length)a.push({p,r,H,mask:H.reduce((m,j)=>m|1n<<BigInt(j),0n)});}return a});
const bc=(m)=>{let c=0;for(;m;m&=m-1n)c++;return c};


const ALL=(1n<<BigInt(holes.length))-1n;

 const lists=C.filter(z=>z[0].p<=89);
 const memo=new Map(), path=[], winners=[];
 let visited=0;
 function count(i,U){
  visited++;if(!U)return i===lists.length?1n:0n;if(i===lists.length)return 0n;
  const k=(U<<5n)+BigInt(i);
  if(memo.has(k))return memo.get(k);
  let need=bc(U), budget=0;const unions=[];
  let cover=0n; 
  for(let j=i;j<lists.length;j++){let mx=0,u=0n;for(const z of lists[j]){u|=z.mask;mx=Math.max(mx,bc(z.mask&U));}if(!mx)return 0n;budget+=mx;unions.push(u);cover|=u;}
  if((cover&U)!==U||budget<need)return 0n;
  const future=unions.slice(1).reduce((a,b)=>a|b,0n), forced=U&~future;
  const mx=Math.max(...lists[i].map(z=>bc(z.mask&U)));let zc=0n;
  for(const z of lists[i]){
   const H=z.mask&U;
   if(!H || (H&forced)!==forced || budget-mx+bc(H)<need)continue;
   path.push([z.p,z.r]);let n=count(i+1,U&~H);path.pop();
   zc+=n;
  }
  if(memo.size<5000000)memo.set(k,zc);return zc;
 }
 const n=count(0,ALL);return {n:String(n),visited};
}

const result=proof();if(result.n!=="2"||result.visited!==37494)throw Error(JSON.stringify(result));
const A=new Set([0,28,58,60,64,96,130,136,144,180,214,220,228,264,298,304]);
const core=[[2,1],[3,2],[5,2],[7,6],[11,10],[13,9],[17,2],[19,10],[23,16],[29,7],[31,26],[37,4],[41,24],[43,30],[47,15],[53,31],[59,7],[61,46],[73,2],[79,40],[83,31],[89,18]];
const holes=Array.from({length:305},(_,j)=>j).filter(j=>!A.has(j)&&!core.some(([p,r])=>j%p===r));
if(holes.join()!=="166,234")throw Error("matching support");
for(const [g,h,x] of [[32,21,17032954325921387893192824325317433n],[33,24,16948012427195746866684298124093323n]]){
 const pairs=[...core,[67,g],[71,h]];
 if(pairs.reduce((m,[p])=>m*BigInt(p),1n)!==23768741896345550770650537601358310n)throw Error("modulus");
 if(pairs.some(([p,r])=>(x+BigInt(r))%BigInt(p)!==0n))throw Error("CRT");
 for(let j=0;j<=304;j++)if(pairs.some(([p,r])=>j%p===r)===A.has(j))throw Error(j);
}
```

**Global period.** [Cauchy's uncapped lower bound](https://github.com/eliottcassidy2000/math/blob/c6a593bc5f062ab8fa8903540d6f8aaa3a4cf9f6/research/cauchy-gilbreath-q13-global-guard-count-and-period.md) proves that no bank uses fewer than 24 primes even with no cap. Therefore their product is at least the product of the first 24 primes, with equality only for precisely that prime set. The two classes above are consequently all minimum-modulus guard classes globally. [Hardy's independent enumeration](https://github.com/eliottcassidy2000/math/blob/361929b81b2ce1cc568cc8779866de57c8cd0ac5/research/hardy-gilbreath-q13-exact-two-mincap-guard-classes.md) gives the same switch.
