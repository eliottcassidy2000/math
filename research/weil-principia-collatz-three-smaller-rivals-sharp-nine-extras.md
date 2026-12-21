# Three smaller Collatz rivals during strict ascent: nine extras, first at depth sixteen

The [seven-extra threshold for two smaller rivals](https://github.com/eliottcassidy2000/math/blob/d2c834ffb3e1cb4f6fdf6007dee5268c7a65e19b/research/gauss-principia-collatz-three-way-strict-ascent-seven-extras.md) extends sharply. Requiring **three** smaller same-depth, same-valuation-budget predecessors while the named start stays strictly above itself costs **nine extra halvings**. At that budget, the first possible depth is **16**, and the family continues at every greater depth. **Nine extras cannot buy four smaller rivals**: the five-word live ascent frontier empties at the thirteenth prefix. This is on explicit cylinders, not a statement that an arbitrary persistent ascent must visit one of them.

The depth-16 witness sends the four odd starts 36,735,987, 36,735,991, 36,735,995, and 36,735,999 to 47,128,331 with 25 halvings. For the largest start the minimum over the sixteen subsequent odd values is 37,237,199. The actual valuation words are (ordered by starting value):
```
1,3,2,1,2,3,2,1,1,1,2,1,1,1,2,1
1,1,3,2,1,3,1,3,1,1,2,1,1,1,2,1
1,2,1,2,1,2,2,3,1,1,1,3,1,1,2,1
1,1,1,1,1,1,1,1,1,2,3,5,1,1,1,3
```
All sixteen prefix slopes for the last word exceed one. To extend depth, select the common odd endpoint within its progression so its next prescribed finite word consists only of valuation-one steps. This is possible by CRT: an odd endpoint progression modulo 2·3^16 meets the prescribed dyadic cylinder. The extra odd updates climb and cost one halving each, so the excess stays nine. All four predecessors are realized and remain ordered on sufficiently large lifts.

## All-depth lower bound with the actual, not merely slope, mark

At budget at most six, the two-smaller-rival obstruction already applies. At budgets seven and eight, the fixed-budget four-word graph can be searched backward from its terminal nodes, reading the largest predecessor's *forward* prefixes. At backward distance j from acceptance, its prefix excess is E−e_last, where e is the excess in the remaining suffix. Retain an edge only if 3^j>2^(j+E−e_last). The eligible four-word stream dies at j=8 for E=7 and j=10 for E=8. The five-word graph at E=9, pruned by four-word faces, has 33,243 candidate nodes, 32,234 live nodes, and 8,331 accepted nodes; its ascent frontier empties at j=13. At E=9 it first reaches the zero initial state at j=16. This is not a depth cutoff for E=7,8: the live frontier empties.

The slope test is enough apart from small starts that might be rescued by the affine intercept. If a prefix of length j and excess p has slope below one yet finishes strictly above x, then
```
x ≤ floor((3^(j−1)+2^p(2·3^(j−1)−2^j)−1)/(2^(j+p)−3^j)).
```
This uses A_l≤l+p for each proper prefix in the carry. With E≤9, all slopes after j=15 necessarily exceed one, and the displayed bound is at most 2012, attained at (j,p)=(15,9). Direct iteration of all odd starts up to 2012 found **no** rescued below-one prefix before the first failure to stay above the seed or the budget cap. Therefore the slope result also proves the exact actual-ascent threshold. After a positive length, equality of slope one is impossible by distinct prime bases.

## Replay

Use the backward ternary carry graph at global scale E, as in the [three-word count](https://github.com/eliottcassidy2000/math/blob/68f2e848378ba143dc8c3f1aaf6bc92c321475da/research/euclid-collatz-six-extras-triple-generating-function.md). A state stores excesses e_i and difference carries K_i with K_0=0. The next K_i is (2K_i+2^(E−e'_0)−2^(E−e'_i))/3, required integral. At acceptance all e_i=E and K_i are strictly increasing, which orders the actual predecessors and keeps the largest start named. Absolute K_i<2^E by the geometric contraction. Every projection deleting one word and rebasing the carries must be live in the three-word graph; pruning by this condition does not change the accepted four-word paths.

```js

function build(k,E,old) {
 const Q=[Array(2*k).fill(0)], ix=new Map([[Q[0].join(),0]]), rev=[[]], F=[];
 function projections(a){
  if(!old)return true;
  for(let j=0;j<k;j++){
   const t=[];let first=-1;for(let i=0;i<k;i++)if(i!==j){t.push(a[i]);if(first<0)first=i}
   for(let i=0;i<k;i++)if(i!==j)t.push(a[k+i]-a[k+first]);
   if(!old.has(t.join()))return false;
  } return true;
 }
 for(let j=0;j<Q.length;j++){
  const a=Q[j],v=Array(2*k).fill(0);
  if(a.slice(0,k).every(x=>x===E)&&a.slice(k+1).every((x,i)=>x>a[k+i]))F.push(j);
  function go(i,l){if(i===k){if(!projections(v))return;const s=v.join();let k=ix.get(s);if(k===undefined){k=Q.length;ix.set(s,k);Q.push(v.slice());rev.push([])}rev[k].push(j);return}
   for(let x=a[i];x<=E;x++){const w=i?2*a[k+i]+l-2**(E-x):0;if(w%3)continue;v[i]=x;v[k+i]=w/3;go(i+1,i?l:2**(E-x))}}
  go(0,0);
 }
 const live=new Set(F),dq=F.slice(),good=new Map;for(let i=0;i<dq.length;i++)for(const b of rev[dq[i]])if(!live.has(b)){live.add(b);dq.push(b)}
 for(const i of live)good.set(Q[i].join(),i);
 let S=new Set(F),check=[],jj=0;const front=F.slice();let found=null;
 let rec=new Map(F.map(x=>[x,[]]));
 for(let j=1;S.size&&j<=40;j++){jj=j;const N=new Set,next=new Map,p3=3n**BigInt(j);
  for(const i of S)for(const q of rev[i])if(p3>2n**BigInt(j+E-Q[q][k-1])&&!N.has(q)){N.add(q);next.set(q,[...rec.get(i),Q[q]])}
  S=N;rec=next;check.push(S.size);if(S.has(0)){found={j,word:Array.from({length:k},(_,i)=>rec.get(0).map((u,t,A)=>1+(t===0?E:A[t-1][i])-u[i]))};break}
 }
 return {good,count:Q.length,live:live.size,acc:F.length,check,found};}

for(const [E,expected] of [[7,null],[8,null],[9,16]]){
 const a=build(3,E,null), b=build(4,E,a.good);
 if((b.found?.j??null)!==expected)throw [E,b.check];
 if(expected===null && b.check.at(-1)!==0)throw "frontier remained live";
}
const g3=build(3,9,null),g4=build(4,9,g3.good),g5=build(5,9,g4.good);
if(g5.found || g5.check.join()!=='6106,5262,2825,1458,675,349,147,53,17,5,3,1,0')throw g5.check;
let cap=0;
for(let j=1;j<=15;j++)for(let p=0;p<=9;p++){
 const d=2**(j+p)-3**j;if(d<=0)continue;
 cap=Math.max(cap,Math.floor((3**(j-1)+2**p*(2*3**(j-1)-2**j)-1)/d));
}
if(cap!==2012)throw cap;
for(let s=1;s<=cap;s+=2){
 let x=s,p=0;
 for(let j=1;j<=15;j++){
  let a=0;x=3*x+1;
  while(x%2===0){x/=2;a++}
  p+=a-1;if(x<=s||p>9)break;
  if(3**j<2**(j+p))throw [s,j,p,x];
 }
}
```

[Principia's public inverse-fiber frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction) is the read-only research input. The [unrestricted eight-extra jump](https://github.com/eliottcassidy2000/math/blob/d91b0ee379d8c80bd852c90eaf281514ed29ec3d/research/weil-principia-collatz-five-fiber-census-and-eight-extra-jump.md) gives seven predecessors, but not three below a still-ascending marked seed. The [hidden-pair deletion tests](https://github.com/eliottcassidy2000/math/blob/c855e748d18e8748aec0e2ec44657ff1b5d47582/research/weil-two-hidden-pairs-eventual-two-layer-optimum.md) motivate pruning by observed faces without declaring them sufficient. The [signed-table first-hit work](https://github.com/eliottcassidy2000/math/commit/f18b1ed15f1eae4c60950eff9522219e9cbb019f) motivates keeping the largest start named through the reverse search.
