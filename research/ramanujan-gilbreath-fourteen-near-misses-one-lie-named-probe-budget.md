# One wrong report: nine adaptive probes or twelve fixed, even to name the extra site

Use the [fourteen-row shift-30 near-miss catalogue](https://github.com/eliottcassidy2000/math/blob/0143348ccce6bef67d123ee1e5815270605b506e/research/gilbreath-shift-thirty-fourteen-near-miss-rejection-frontier.md), plus the null all-zero row. Query distinct physical offsets. Allow **one arbitrary wrong bit**, including a false positive. The goal is either to certify the null row or to name a **queried** positive offset that is common to every compatible row. For this catalogue, the exact deterministic worst-case budgets are **nine with feedback and twelve fixed**. These are the same as the respective decision budgets, although the extra common-positive check is necessary.

For a fixed bank, an alternative must disagree with zero in at least three slots; otherwise one report can be within one error of both. So the exact at-least-three-hit bank bound is a lower bound. The replay adapts the [exact multicover search](https://github.com/eliottcassidy2000/math/blob/67be2d6d05aa9d77a908f5ee952ff6e9785ad509/research/gilbreath-shift-thirty-thirteen-near-miss-three-four-hit-banks.md) from thirteen rows to fourteen and gives 12. The bank (648,64,190,600,40,120,28,498,108,184,180,340) also certifies a named hit.

For feedback, follow the all-zero path to one query before the budget. Every nonzero row must have at least two true hits among these queries: otherwise it can still give some final bit, and zero can imitate either final bit. The [sharp double-cover budget](https://github.com/eliottcassidy2000/math/blob/0143348ccce6bef67d123ee1e5815270605b506e/research/gilbreath-shift-thirty-fourteen-near-miss-rejection-frontier.md) is eight, so at least nine probes are required. The achieving tree opens along (378,586,28,40,600,64,648,108) on zeros. If the first positive arrives at the eighth question, probe offset 234: all surviving nonzero candidates give a hit there, while the null model has already spent its lie. The complete tree below has 46 feasible leaves. At every rejection leaf the replay finds a queried offset positive in every compatible row, rather than merely deciding that the null row is false.

This counts the recorded masks, of which two retain probable-prime reports; it is neither a new prime verification nor a guarantee about a previously unseen start. Compare the [two-colour inference problem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9364442d4735b63ab0d0facf67f93a88f500f4e2/sources/eisenstein-two-colour-fixed-inference-erasure-frontier.md): identifying the existence of a hit and certifying a particular address are separate specifications.

```js
const A=[[4,264],[10,322],[12,8],[16,4096],[18,64],[24,512],[28,8288],[30,330],[36,544],[40,5153],[52,1024],[54,1024],[58,1408],[64,2178],[70,40],[78,3],[82,66],[84,4096],[88,1088],[94,4],[100,1056],[102,72],[108,8704],[112,1],[114,50],[120,5250],[136,512],[138,1164],[144,195],[150,4100],[154,16],[156,8448],[162,1025],[168,8193],[180,779],[184,1238],[190,2060],[192,1032],[204,564],[208,4],[210,8224],[214,8192],[220,7],[226,36],[228,1040],[232,1],[234,8704],[238,1026],[246,260],[250,18],[252,130],[256,560],[264,528],[268,96],[276,516],[280,4114],[288,4768],[294,18],[298,24],[304,4129],[312,1153],[316,256],[322,2048],[324,1698],[336,4116],[340,566],[346,20],[352,1],[354,513],[358,16],[360,1],[364,112],[366,20],[372,2],[376,272],[378,1052],[382,2048],[388,561],[390,140],[394,8],[396,256],[400,392],[402,128],[406,48],[408,129],[414,78],[418,73],[420,401],[424,3],[432,64],[442,64],[444,202],[448,768],[456,4],[466,4384],[472,2048],[478,8192],[480,5],[484,2052],[486,8224],[498,8464],[502,1025],[504,12],[508,1024],[514,659],[516,260],[520,76],[522,11],[528,512],[532,1024],[534,1056],[540,1280],[544,4618],[556,8208],[562,1096],[564,4136],[568,14],[570,2308],[576,4],[582,2],[586,784],[588,2048],[592,130],[598,1024],[600,4238],[604,1408],[606,512],[616,4],[618,256],[624,2177],[628,256],[630,512],[634,8200],[640,8704],[642,66],[646,512],[648,2369],[652,1026],[654,1024],[658,648],[660,8196],[666,16]];
const pop=x=>x?1+pop(x&(x-1)):0,notify=()=>{};
const solve=function solve(k){
 // Removing a dominated probe is legitimate only if there are at least k different dominators
 // with no mutual deletion; this filter uses retained witnesses in decreasing size order.
 let B=[];for(let [o,m] of A.slice().sort((a,b)=>pop(b[1])-pop(a[1])))if(B.filter(([,n])=>(m&n)===m).length<k)B.push([o,m]);
 let M=B.map(x=>x[1]), O=B.map(x=>x[0]), by=Array.from({length:14},(_,j)=>M.map((m,i)=>m>>j&1?i:-1).filter(i=>i>=0));
 for(let D=4;D<17;D++){let nodes=0;const used=new Uint8Array(M.length), rem=Array(14).fill(k), route=[];
  function go(d,need){nodes++;if(!need)return route.slice();if(!d)return null;let target=-1,Bk=null,z=0;
   for(let j=0;j<14;j++)if(rem[j]){z|=1<<j;let L=by[j].filter(i=>!used[i]);if(L.length<rem[j])return null;if(!Bk||L.length<Bk.length){Bk=L;target=j;}}
   let hi=Array(d).fill(0);for(let i=0;i<M.length;i++)if(!used[i]){let v=pop(M[i]&z);for(let j=0;j<d;j++)if(v>hi[j]){[v,hi[j]]=[hi[j],v];}}if(need>hi.reduce((s,j)=>s+j,0))return null;
   Bk.sort((a,b)=>pop(M[b]&z)-pop(M[a]&z));const fixed=[];
   for(let i of Bk){used[i]=1;fixed.push(i);route.push(O[i]);let hit=M[i]&z;for(let j=0;j<14;j++)if(hit>>j&1)rem[j]--;let r=go(d-1,need-pop(hit));for(let j=0;j<14;j++)if(hit>>j&1)rem[j]++;route.pop();if(r)return r;}
   for(let i of fixed)used[i]=0;return null;
  }
  let r=go(D,14*k);if(r){notify(JSON.stringify({k,D,r,nodes,stock:B.length}));return {k,D,r,nodes,stock:B.length};}
 }
};

if(solve(2).D!==8||solve(3).D!==12)throw Error("multicover");
const M=new Map(A), T=[378,[586,[28,[40,[600,[64,[648,[108,-1,[234,-1,-2]],[10,[624,-1,-2],-2]],[120,[190,[322,-1,-2],-2],-2]],[64,[120,[138,-1,-2],-2],-2]],[120,[304,[624,-1,-2],-2],[144,-2,[514,-2,-2]]]],[144,[40,[210,[648,[108,-1,-2],-2],-2],[210,-2,-2]],[184,[40,-2,-2],-2]]],[514,[28,[180,[466,[64,-1,-2],-2],-2],[10,-2,-2]],[180,-2,-2]]],[184,[40,[180,[190,[498,-1,-2],-2],-2],[304,-2,-2]],[138,-2,[390,-2,-2]]]];
const B=[648,64,190,600,40,120,28,498,108,184,180,340];
const fixed=B.reduceRight((tail,o)=>[o,tail,tail],-3);
function check(tree,bound,expectedLeaves){
 const leaves=new Map();
 for(let row=0;row<=14;row++)for(let fault=0;fault<=bound;fault++){
  let Q=tree,S=[],bits="";
  while(Array.isArray(Q)){
   const [o,a,b]=Q;if(S.includes(o))throw Error("repeat");S.push(o);
   const bit=(M.get(o)>>row&1)^Number(S.length===fault);
   bits+=bit;Q=bit?b:a;
  }
  if(S.length>bound)throw Error("over budget");
  if(!leaves.has(bits))leaves.set(bits,[Q,S,new Set()]);
  leaves.get(bits)[2].add(row);
 }
 for(const [opcode,S,rows] of leaves.values()){
  const accept=opcode===-3?rows.has(14):opcode===-1;
  if(accept){if(rows.size!==1||!rows.has(14))throw Error("mixed acceptance");}
  else if(!S.some(o=>[...rows].every(i=>M.get(o)>>i&1)))throw Error("no named witness");
 }
 if(expectedLeaves&&leaves.size!==expectedLeaves)throw Error("leaf count");
}
check(T,9,46);check(fixed,12);
```
