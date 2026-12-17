# Closing the second deletion seam for three-local distance at least ten

The [composite-shore and one-deletion construction](https://github.com/eliottcassidy2000/math/blob/6a3bca087f0fd678e4e1bcb8a61011f80b0cd12e/research/gilbreath-three-local-cyclic-composite-and-one-flag-deletion.md) has a sharp two-deletion version. For m=3q−2 and 9≤k≤q, the exact systematic three-local distance-(k+1) budget is m+ceil(mk/3). Together the three residue classes give the sharp formula whenever 9≤k≤ceil(m/3).

Delete A_0,A_1. The k exposed endpoints on an opposite shore from each single flag are distinct, but the two lists can overlap. Write k=3r+s. If s=0 reserve none. If s=1 reserve and keep the crossed pair from one original removed triple per flag. If s=2, reserve two triples per flag, selecting the second flag's two so that the four reserved endpoints on each shore are distinct. At most four choices from the second flag conflict with the first two, so there are two safe choices. Keep the crossed pair from one reserved triple (of the first flag) and place the other three reserved endpoints on each shore in one triple. The crossed pairs came from removed checks and cannot repeat in the original bank.

On each shore there remain 3r entries per flag. Partition the first flag's entries into triples, ensuring its at most two entries on the reserved shore triple sit in different groups. For the second flag, forbidden pairs now lie within first-flag triples or within the reserved triple. After restricting to the second flag's unreserved entries, these cliques are disjoint: any second-flag reserve is absent, while a first-flag reserve does not occur in the first partition. Arrange the surviving entries by these disjoint blocks plus any unblocked singletons. Deal them cyclically into r triples. Every block has size at most three, r≥3, and the total is 3r. Thus each new triple has three distinct entries and contains no forbidden pair.

The rebuilt check counts 4r, 4r+2, 4r+3 equal ceil(4k/3). Every remaining flag has degree k, no pair repeats, and the unchanged pair-overlap proof gives distance k+1. The singleton bound forces this budget. At 25 named flags the distance-ten budget is 100; at 28 flags the distance-eleven budget is 122. This is about the finite readout, not the prime endpoint.

This second seam introduces a genuine overlap problem: the two lists may carry copies of the same flag, so packing two independently optimal shores does not certify the joint bank. The disjoint forbidden blocks are the exact information needed after the first partition. For related distinctions see the [strided cubic transfer](https://github.com/eliottcassidy2000/math/blob/3a25cbbc2a696a04b67c67f4e2fd8eae85a392d1/research/lonely-runner-strided-fixed-bank-exact-transfer.md), [crop boundary record](https://github.com/eliottcassidy2000/math/blob/7a45640774689749b894a44b1e3086e41035354f/research/gilbreath-prime2-exact-cropped-tensor-by-boundary-jet.md), and [mixed-grade torsion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6a7f6b1effeb359fe8a372c4062cdf411ba80484/research/project03-generic-mixed-grade-quotient-complete-torsion.md).

Exact replay (703 instances):

```js
function construct(q,k,remove){
 const rows=[];
 if(k===q){for(let i=0;i<q;i++)for(let j=0;j<q;j++)rows.push([i,q+j,2*q+(i+j)%q]);}
 else for(let t=0;t<k;t++){let s=q%2?2*t%q:2*t%(q-1);for(let i=0;i<q;i++)rows.push([i,q+(i+t)%q,2*q+(i+s)%q]);}
 if(!remove)return rows;
 const cut=rows.filter(x=>x[0]===0), rest=rows.filter(x=>x[0]!==0);
 if(k%3===1){const [,b,c]=cut.pop();rest.push([b,c]);}
 for(let side=1;side<=2;side++)for(let i=0;i<cut.length;i+=3)rest.push(cut.slice(i,i+3).map(x=>x[side]));
 return rest;
}

function group(a){let R=[];for(let i=0;i<a.length;i+=3)R.push(a.slice(i,i+3));return R}
function two(q,k){
 const bank=construct(q,k,0), T=[0,1].map(i=>bank.filter(x=>x[0]===i)), R=bank.filter(x=>x[0]>1);
 let reserve=[[],[]],cross=[],fixed=[];
 if(k%3===1){reserve=T.map(a=>[a[0]]);cross=reserve.flat();}
 if(k%3===2){
  reserve[0]=T[0].slice(0,2);
  reserve[1]=T[1].filter(([,b,c])=>!reserve[0].some(([,u,v])=>u===b||v===c)).slice(0,2);
  cross=[reserve[0][0]];
  for(let s=1;s<=2;s++)fixed.push(reserve.flat().filter(x=>x!==cross[0]).map(x=>x[s]));
 }
 for(const x of cross)R.push(x.slice(1));R.push(...fixed);
 for(let side=1;side<=2;side++){
  let a=T[0].filter(x=>!reserve[0].includes(x)).map(x=>x[side]);
  let b=T[1].filter(x=>!reserve[1].includes(x)).map(x=>x[side]);
  const f=k%3===2?fixed[side-1]:[];
  const special=a.filter(x=>f.includes(x));
  a=a.filter(x=>!special.includes(x));
  if(special.length===1)a.unshift(special[0]);if(special.length===2){a.splice(0,0,special[0]);a.splice(3,0,special[1]);}
  const A=group(a);R.push(...A);
  const B=Array.from({length:b.length/3},()=>[]);
  const pools=A.concat([f.filter(x=>!a.includes(x))]).map(g=>g.filter(x=>b.includes(x)));
  const covered=new Set(pools.flat());for(const x of b)if(!covered.has(x))pools.push([x]);
  let i=0;for(const p of pools)for(const x of p)B[i++%B.length].push(x);
  R.push(...B);
 }
 return R;
}
function verifyTwo(){
 let count=0;
 for(let q=9;q<=45;q++)for(let k=9;k<=q;k++){
  const R=two(q,k),m=3*q-2,D=new Int32Array(3*q),E=new Set;
  if(R.length!==Math.ceil(m*k/3))throw [q,k,"budget"];
  for(const a of R){if(new Set(a).size!==a.length||a.length>3)throw [q,k,a,"row"];for(const i of a)D[i]++;
   for(let i=0;i<a.length;i++)for(let j=0;j<i;j++){let id=Math.min(a[i],a[j])*3*q+Math.max(a[i],a[j]);if(E.has(id))throw [q,k,"pair"];E.add(id);}}
  if(Array.from(D).some((v,i)=>v!==(i<2?0:k)))throw [q,k,"degree"];
  count++;
 }
 return count;
}
console.log(verifyTwo());
```
