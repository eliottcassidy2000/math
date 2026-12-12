# The explicit 819-site cap-18 wheel component has an exact 811-site descendant

[Erdős's 191# cap-18 computation](https://github.com/eliottcassidy2000/math/commit/23b10499a99c5f7922f513d3bb76eb4c46389210) supplies a literal 819-site component. This note follows **that one component**, with its old CRT phase fixed, through the later primes. The exact maximum is 811. A descendant of size 812 still exists at 233#, but **239# is the first wheel to eliminate every 812-site descendant of this parent**. An 811-site descendant, in contrast, lifts unchanged to any finite cutoff.

This does not replace the global 819-site bound: other 819-site parents and paths from shorter parents have not been exhausted. Nor does an admissible 811-tuple imply an occurrence of 811 primes.

## Empty-phase dominance before the target is locked

Take one surviving sorted component X and a new prime p. The p possible CRT phases delete exactly one of the p residue classes of the offsets X. After deletion, split at any gap greater than 18. If any residue is absent, choosing an absent residue **dominates all the other phases** for the objective of finding a long descendant. Indeed, later forbidden residues can be chosen identically in normalized offset coordinates, by CRT. The point set obtained starting from the no-deletion branch contains that obtained from every other child. Adding survivors cannot split a gap-connected component or reduce its size. Thus the empty-phase shortcut works even *above* the exact-size target, not just at it. It preserves existence and maximum length, not multiplicities.

If every residue is used, only buckets of size at most |X|−t need checking for a target t, before splitting. If a child falls below t it cannot grow again. When X has no full residues for all remaining primes through |X|, it lifts unchanged to any finite cutoff: larger primes have more residues than X has sites.

## Literal certificate

The 819-site parent is recovered from the base in Erdős's note. With cap at 233 the target-812 search finds a descendant. With cap at 239 it visits 19,143 recursive nodes and exhausts them all. The target-811 search finds a witness with gap maximum exactly 18 and first and last offsets 2 and 6908. Its complement in the old component is exactly

    0, 1206, 1490, 1722, 2372, 2688, 3698, 3906.

One sequence of nonempty forbidden residues, written (prime,residue of the offset), is

    (193,179) (197,8) (199,12) (211,13)
    (223,130) (227,133) (229,13) (239,0).

The retained set misses a residue at every later prime up to 819 as well. The smaller-prime phase remains fixed, so the Chinese remainder theorem permits a lift through any chosen finite set of additional primes while keeping the same witness. No inference about absolute difference rows is made.

```js
function primes(N){
  const P=[];for(let i=2;i<=N;i++)if(P.every(p=>p*p>i||i%p))P.push(i);
  return P;
}
const b=831224285615340386790384914611840142337559895880676031225963334114548636291n;
const P=primes(819), small=P.filter(p=>p<=191).map(BigInt), large=P.filter(p=>p>191);
const x=[];for(let i=0;i<=6908;i++)if(small.every(p=>(b+BigInt(i))%p!==0n))x.push(i);
if(x.length!==819||x.some((z,i)=>i&&z-x[i-1]>18))throw Error('parent');
function run(t, cap=819){
 let nodes=0,leaf=0,skips=0,answer;
 const seen=new Set();
 function dfs(X,j,history){
  nodes++;
  while(j<large.length){
   const p=large[j++];if(p>X.length||p>cap)break;
   const K=new Array(p).fill(0);for(const a of X)K[a%p]++;
   if(K.includes(0)){skips++;continue;}
   const key=j+':'+X.join(',');
   if(seen.has(key))return false;seen.add(key);
   let choices=[];
   for(let r=0;r<p;r++)if(K[r]<=X.length-t) choices.push(r);
   choices.sort((a,b)=>K[a]-K[b]);
   for(const r of choices){
    let Y=[];
    for(const a of X)if(a%p!==r){
      if(Y.length&&a-Y.at(-1)>18){
         if(Y.length>=t&&dfs(Y,j,history.concat([[p,r]])))return true;
         Y=[];
      }
      Y.push(a);
    }
    if(Y.length>=t&&dfs(Y,j,history.concat([[p,r]])))return true;
   }
   return false;
  }
  leaf++;answer={X,history};return true;
 }
 const works=dfs(x,0,[]);
 return {t,nodes,leaf,skips,works,answer};
}
const yes233=run(812,233),no239=run(812,239),yes811=run(811);
if(!yes233.works||no239.works||no239.nodes!==19143||!yes811.works)
 throw Error('cutoff');
const Y=yes811.answer.X, choices=new Map(yes811.answer.history);
if(Y.length!==811||Y[0]!==2||Y.at(-1)!==6908
   ||Math.max(...Y.slice(1).map((a,i)=>a-Y[i]))!==18)
 throw Error('witness');
for(const p of large){
 const used=new Set(Y.map(a=>a%p));
 if(used.size===p||choices.has(p)&&used.has(choices.get(p)))
   throw Error(['inadmissible',p]);
}
console.log({yes233:yes233.nodes,no239:no239.nodes,
  lost:x.filter(a=>!Y.includes(a)),choices:[...choices]});
```
