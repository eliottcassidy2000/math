# The ten-cube optimal deletion family has 279 isometry classes

Start with the [unique optimal 80-center, 64-mark board](https://github.com/eliottcassidy2000/math/blob/2193413710014f91d2538ab2ea3ea871a89ebfc8/research/weil-split-witt-ten-cube-optimal-contact-orbit.md). Delete at most one endpoint per contact. When k endpoints are deleted, the result has 80−k centers and 64+k marks. The number of isometry classes among these nested constructions is
```
k       0  1  2   3   4   5   6   7   8
orbits  1  1  8  18  51  66  76  40  18
```
Every descendant has a **unique** saturated parent, so the classification is by ambient cube isometries, not only by isometries required in advance to fix the parent. This does not assert that all frontier boards descend from this parent.

## Unique restoration

Erase all eight contact endpoints on one shore. The remaining 32 isolated words admit exactly eight other positions at distance at least four on that parity, and they are precisely the erased eight. This finite test runs over 512 positions on each shore. With fewer deletions the same certificate applies because the extra retained words can only remove candidates. Each shore therefore completes uniquely to size 40, and an isometry between descendants must preserve their parent as a set.

The stabilizer of the parent acts on the 16 contact ends. Enumerate deletion sets with zero or one end chosen per contact, and take orbits under that action. The following replay reconstructs the order-64 stabilizer (including parity swaps) and checks all 6,561 deletion sets. To enumerate an isometry x↦P x xor t, its translation is the image of zero and lies on the parent. Its permutation must preserve the pair-incidence table of the weight-four words, after translating the target shore by t. Use that condition only to prune; verify the entire parent at each surviving leaf.

```js
const A=[0,63,85,90,99,142,147,184,201,228,267,278,293,332,377,413,418,455,464,510,519,537,554,621,624,673,694,706,732,763,819,828,833,863,870,900,922,943,1000,1013];
const B=[41,518,800,781,302,133,684,651,392,419,28,565,50,273,794,656,191,436,953,919,100,584,79,322,875,234,743,493,961,974,638,595,376,852,375,241,733,214,475,1010];
const pc=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
const all=Array.from({length:1024},(_,x)=>x);
const E=A.flatMap(a=>B.filter(b=>pc(a^b)===1).map(b=>[a,b]));
if(E.length!==8||new Set(E.flat()).size!==16)throw Error('contacts');
for(const [i,S] of [A,B].entries()){
 const D=E.map(e=>e[i]),K=S.filter(x=>!D.includes(x));
 const L=all.filter(x=>pc(x)%2===i&&K.every(y=>pc(x^y)>=4));
 if(L.length!==8||L.some(x=>!D.includes(x)))throw Error('completion');
}
const permute=(x,p)=>p.reduce((y,j,i)=>y|((x>>i&1)<<j),0);
const pair=S=>{const T=S.filter(x=>pc(x)===4);
 return Array.from({length:10},(_,i)=>Array.from({length:10},(_,j)=>T.reduce((z,x)=>z+(x>>i&x>>j&1),0)));
};
const M=pair(A), sig=M.map(r=>r.slice().sort((a,b)=>a-b).join(','));
const base=new Set([...A,...B]),F=E.flat(),maps=[];
for(const t of base){
 const N=pair((pc(t)%2?B:A).map(x=>x^t));
 const ns=N.map(r=>r.slice().sort((a,b)=>a-b).join(','));
 function visit(p,mask){
  const k=p.length;
  if(k===10){
   if([...base].every(x=>base.has(permute(x,p)^t)))maps.push(F.map(x=>F.indexOf(permute(x,p)^t)));
   return;
  }
  for(let j=0;j<10;j++)if(!(mask>>j&1)&&sig[k]===ns[j]&&p.every((x,i)=>M[k][i]===N[j][x]))visit([...p,j],mask|(1<<j));
 }
 visit([],0);
}
if(maps.length!==64||maps.some(r=>r.includes(-1)))throw Error('stabilizer');
const seen=new Set(),counts=Array(9).fill(0);
function loop(i,m,k){
 if(i===8){
  if(!seen.has(m)){counts[k]++;for(const r of maps)seen.add(r.reduce((s,j,b)=>s|((m>>b&1)<<j),0));}
  return;
 }
 loop(i+1,m,k);loop(i+1,m|(1<<(2*i)),k+1);loop(i+1,m|(1<<(2*i+1)),k+1);
}
loop(0,0,0);
if(seen.size!==6561||counts.join(',')!=='1,1,8,18,51,66,76,40,18')throw Error('orbits');
```

Thus the all-marked endpoint alone supplies 18 distinct (10,72,3) code classes with a uniquely recoverable optimal mixed parent. It is one subfamily of the classical optimum, not its whole census. This is a finite comparison result, not arithmetic gluing.
