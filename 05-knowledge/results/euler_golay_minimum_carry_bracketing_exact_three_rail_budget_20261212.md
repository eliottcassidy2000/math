# Minimum carry, not just minimum length, in the Golay pair-factor language

Continue [the centered pair word metric](https://github.com/eliottcassidy2000/math/commit/b03bacd2c5b1da7ef80f59cbda973719d4c70ee7) and [the centroid cocycle](https://github.com/eliottcassidy2000/math/commit/11744507d7024ef8ab8db401c9858fc00a09264f). A leaf is one of the eleven decoded centered pairs. At each binary join of syndromes x,y, charge one if c(xy)−c(x)−c(y) is nonzero mod23, otherwise zero. Minimize total charge over arbitrary nonempty pair-factor words and arbitrary binary bracketings; among minimum-charge expressions, minimize leaf count. This objective lets a nonzero carry occur and later be canceled, unlike staying on centroid zero at every join.

The exact minimum-charge histogram over the 2,047 nonzero syndromes is
```
charge       0    1     2    3
syndromes   11  660  1354   22
```
All 77 centered triples have minimum charge exactly two; the centered singleton 1 also has charge two when a nonempty expression is required. The empty expression, if allowed, regards 1 as trivial with no charge. The 22 hardest syndromes are two Frobenius orbits of length 11, represented in exponent base g=3 by 243 and 253, with decoded centers 17 and 1 respectively. The multiplicative identity gives a sharp incompatibility between the two optimization orders: at **shortest** nonempty word length 11 it needs three carries; to use only **two** carries it needs 14 leaves. Shortest time and fewest carries therefore cannot be minimized independently.

## Exact finite dynamic certificate

Use the field arithmetic and S (logs of the 89 center-zero representatives, in base g=3) from [the full-width replay](https://github.com/eliottcassidy2000/math/commit/44c943d697937ec68cc8a9f3627c168d9731475e). The notation there is alpha, log, mul, pw. Then run:
```js
const n=2047,R=Array(89);
for(const j of S) R[j%89]=j;
const step=log.get(2)/89;
const inv=Array.from({length:23},(_,i)=>i).find(i=>i*step%23===1);
const c=Array.from({length:n},(_,j)=>((j-R[j%89])/89*inv%23+23)%23);
const pair=Array.from({length:11},(_,i)=>2**i%23)
                .map(j=>log.get(alpha[j]^alpha[23-j]));
const less=(a,b)=>a[0]<b[0]||a[0]===b[0]&&a[1]<b[1];
function solve(carryFirst){
 const d=Array.from({length:n},()=>[Infinity,Infinity]);
 const done=Array(n).fill(false),ordered=[];
 for(const i of pair)d[i]=carryFirst?[0,1]:[1,0];
 for(let j=0;j<n;j++){
  let x=-1;
  for(let i=0;i<n;i++)if(!done[i]&&(x<0||less(d[i],d[x])))x=i;
  if(!Number.isFinite(d[x][0]))throw Error('unreachable');
  done[x]=true;ordered.push(x);
  for(const y of ordered){
   const z=(x+y)%n;
   if(done[z])continue;
   const q=Number((c[z]-c[x]-c[y])%23!==0);
   const cand=[d[x][0]+d[y][0]+(carryFirst?q:0),
               d[x][1]+d[y][1]+(carryFirst?0:q)];
   if(less(cand,d[z]))d[z]=cand;
  }
 }
 return d;
}
const carry=solve(true),length=solve(false),hist=[0,0,0,0],cent=[0,0,0,0];
for(let x=0;x<n;x++){hist[carry[x][0]]++;if(c[x]===0)cent[carry[x][0]]++;}
if(hist.join()!= '11,660,1354,22'||cent.join()!='11,0,78,0'||
   carry[0].join()!='2,14'||length[0].join()!='11,3')throw Error([hist,cent,carry[0],length[0]]);
const hard=new Set([243,253].flatMap(x=>Array.from({length:11},(_,i)=>x*2**i%n)));
if(hard.size!==22||[...hard].some(x=>carry[x][0]!==3))throw Error('three-carry rails');
```

Correctness is a label-setting argument, not a finite depth cutoff. At any optimal binary tree each child can itself be replaced with an optimal expression for its own address, because the charge at the parent depends only on the two child addresses. Each child has a strictly earlier lexicographic label than its parent: charges are additive and nonnegative and leaf counts strictly increase at a nonempty join. Consequently when finalizing the cheapest still unfinalized state, any cheaper optimal derivation would already have had both children finalized and would have entered the queue. All self-joins are included. The same argument works with leaf count first. Frobenius preserves the carry predicate, so the eleven hard addresses in each orbit have the same budget.

This is a discrete instance of an interface budget whose minimum is not attained by the shortest unfolding. It does not give an arithmetic-height estimate for absolute shtuka.
