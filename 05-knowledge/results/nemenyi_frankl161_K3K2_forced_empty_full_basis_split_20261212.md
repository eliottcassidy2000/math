# Frankl 161: the K3+K2 lift is forced into an empty/full split

**Conditional restriction.** In the remaining \(n=15\), five-active-point \(K_3+K_2\) chart, with exactly one constant tight mark \(y\) and one varying tight mark \(z\), the previous three trace splits reduce to **one**. All \(y\)-bases have empty inactive trace; the only two inactive traces for \(z\)-bases are empty and full. There is a single possible \(y\)-basis family, up to the names of the triangle and edge points. The compatible projected count still has survivors; this does not close the chart or improve the overall Frankl bound.

## Recover one shell charge from the extra banks

Use the setup and notation of [the tagged constant-coordinate lift](https://github.com/eliottcassidy2000/math/commit/3e370db856af93c507cc5a577e65201085f3f155). There are \(|I|=15-5-5=5\) inactive exterior points. The old split count left \((g_y,g_z)\in\{(1,2),(1,3),(2,2)\}\): \((2,3)\) already exceeds the budget. Wherever a full trace occurs in the double layer, merge all nonfull banks as before. If the total number of groups is at most \(|I|\), some nonfull trace omits **at least two** inactive points. Otherwise at most \(|I|-1\) one-point omissions could not cover \(I\), contradicting empty intersection. In that bank the mandatory full-active \(uv\) row is not in the shell. Therefore the merged nonfull bank must pay for its full-active \(uv\) mask, as well as all other masks. The exact double-layer bound is seven, not six.

The two excluded pairs above have at most \(g_yg_z=3,4\) double-layer traces. With bound seven, each costs at least 81 rows: respectively \(46+15+13+7\) and \(46+17+11+7\). If no double trace were full, the prior bound ten would be even larger. Thus only \((1,2)\) survives. The lone \(y\) trace is empty by separation; the double-layer trace set is therefore the trace set of the \(z\)-bases. It includes the full trace, and the other one must be empty. Layers \(01,11\) together have budget \(80-46-15=19\).

## The exact constant-mark basis family

Encode the triangle vertices by bits \(1,2,4\) and the disjoint edge by bits \(8,16\). The y-bases omit \(x,z,u,v\) and the inactive points. Each one has at least three active points besides \(y\) by the no-triple assumption. Their active masks must be an antichain with empty intersection. The layer \(10\) cannot use 18 rows: \(46+18+11+7>80\). Thus its active mask join output has exactly five masks, each giving three witness tags. There is no shell overlap here because \(I\) is empty in that trace.

Enumerating the masks gives precisely the four y-bases with active parts
\[
       30,\ 29,\ 27,\ 7.
\]
In words: all three triangle points, or both edge points and two triangle points. The only answer emerges by choosing a basis which omits the first uncovered point; the replay also checks that no further antichain member can be added with the same five-mask output. All y-bases belong to the common absorber core, so that core contains all five active points. Every original y-bearing row must contain at least one of the four displayed masks in its active coordinates. This is an exact support condition, not an averaged rank restriction.

## Compatible projected check and scope

The replay explicitly uses the same \(z\)-bases in the \(01\) layer and, joined with the forced y-bases, in \(11\). It enforces physical incomparability of all listed z-bases, including across the empty/full split. An empty-inactive z-basis needs at least three bits among the active points and witnesses; a full-inactive z-basis has sufficient size without that constraint. Each z-basis uses at most one witness. Empty/full bank occupations and a union of all omissions are required. The search may retain a subfamily certifying these occupations and omissions, which suffices for a lower bound; additional actual bases can only add rows. The minimum of the joint two-layer occupation after shell charges is still 18. The search returns 108 distinct completed subfamily certificates at cost at most 19, not 108 actual lift families. Missing constraints include original \(x\)-free rows, active incidence in those rows, and the locations of the two absorber edge bases.

## Exact replay

```js
function run(edges){
 const T=31,U=127,Ls=new Set([0]),bc=x=>{let n=0;for(;x;x&=x-1)n++;return n},pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n},bit=x=>1n<<BigInt(x);
 for(const e of edges)for(const s of [...Ls])Ls.add(e|s);Ls.delete(0);const L=[...Ls];
 const lt=(a,b)=>(a&b)===a;
 const shape=b=>L.reduce((c,s)=>c|bit(s|b|32)|bit(s|b|64)|bit(s|b|96),0n);
 const shell=[63,95,127,126,125,123,119,111].reduce((c,x)=>c|bit(x),0n);
 let Ys=new Map();
 function enumY(cover,out,ys){
  if(pc(out)>5)return;
  if(cover===T){Ys.set(ys.reduce((s,y)=>s|bit(y),0n),ys);return}
  const pick=(T^cover)&-(T^cover);
  for(let a=0;a<=T;a++)if(!(a&pick)&&bc(a)>=3&&!ys.some(y=>lt(a,y)||lt(y,a)))
    enumY(cover|(T^a),L.reduce((c,x)=>c|bit(x|a),out),[...ys,a]);
 }
 enumY(0,0n,[]);
 let count=0,min=20,sol=[];
 for(const ys of Ys.values()){
  const A=[[],[]];
  for(let z=0;z<=U;z++){
   if((z&96)===96)continue;
   const raw=shape(z), both=ys.reduce((c,y)=>c|shape(z|y),0n);
   if(bc(z)>=3)A[0].push([z,raw,both]);
   A[1].push([z,raw&~bit(127),both&~shell]);
  }
  const visited=new Set();
  function go(m,zs,a,b,c,d){
   const cost=pc(a)+pc(b)+pc(c)+pc(d);
   if(cost>=20)return;
   const g=(zs.some(z=>z[0]===0)?1:0)|(zs.some(z=>z[0]===1)?2:0);
   const id=zs.map(([i,z])=>128*i+z).sort((a,b)=>a-b).join();
   if(visited.has(id))return;visited.add(id);count++;
   if(m===U&&g===3){min=Math.min(min,cost);sol.push({ys,zs,cost});return}
   const q=(U^m)&-(U^m);
   for(let i=0;i<2;i++)for(const [z,r,s] of A[i]){
    if((!q||z&q)&&(g&(1<<i)))continue;
    if(zs.some(([j,t])=>i===j?(lt(z,t)||lt(t,z)):i===0?lt(z,t):lt(t,z)))continue;
    go(m|(U^z),[...zs,[i,z]],i?a:a|r,i?b|r:b,i?c:c|s,i?d|s:d);
   }
  }
  go(0,[],0n,0n,0n,0n);
 }
 return {ys:Ys.size,count,min,sol};
}
const R=run([3,5,6,24]);
if(R.ys!==1||R.min!==18||R.sol.length!==108)throw Error(JSON.stringify(R));
const Y=R.sol[0].ys,L=[3,5,6,7,24,27,29,30,31];
const N=new Set(Y.flatMap(y=>L.map(x=>x|y)));
const ext=Array.from({length:32},(_,i)=>i).filter(a=>
  a.toString(2).replace(/0/g,"").length>=3&&
  !Y.some(y=>(a&y)===a||(a&y)===y)&&L.every(e=>N.has(a|e)));
if(Y.join()!=="30,29,27,7"||ext.length)throw Error("y shape");
console.log(R.ys,R.min,R.sol.length,Y);

```
