# The five-round span-498 gateway menu and read limits can be met together

[Weil's deadline result](https://github.com/eliottcassidy2000/math/blob/f7efa374110c17c98a6726b4d1f93e87b3b079b6/research/weil_gilbreath_span_498_minimum_gateway_menu_and_reads.md) gives a six-gateway minimum and, separately, clean read minima three with the hole or four without. Here the observation policy and its menu are chosen **together**, with the same fixed seed, one triple crossing, a five-round deadline, and clean single/pair steps otherwise. An erasure drops one named reported residue, the hole (when supplied) is correct, and a coordinate is read at most once.

| Hole supplied | Residue erasures | Minimum fixed reads, with any menu | Jointly with a six-gateway menu |
|---|---:|---:|---|
| yes | 0 | 3 | unique bank {101,107,127}, compatible with exactly six of the 19 optimal menus |
| no | 0 | 4 | both four-read banks work; 22 compatible menu–bank pairs |
| yes | 1 | 5 | unique bank {97,101,107,127,137}, works with all 19 optimal menus |
| no | 1 | impossible | impossible even with all 90 gateways and all varying residue reads |

Adaptivity does not lower any worst-case read count under the distinct-read rule. It does expand which minimal menus work: with clean reads, **all 19** minimal menus admit a three-read adaptive policy with the hole, and all 19 admit a four-read adaptive policy without it. With an erasure and the hole, five remains necessary adaptively.

A particularly small obstruction without the hole is the following pair. In coordinate order (89,97,101,107,127,137), the reports are (65,58,5,40,43,38) and (65,58,5,44,43,38), with half-hole labels 151 and 40. All other residues match. There are six permitted gateways for the first destination and one for the second, with disjoint lists. If 107 is erased, no residual read distinguishes the two, even when chosen adaptively. A policy that never asks 107 already cannot distinguish them. Thus the hole is necessary to survive one erased read even if all otherwise useful residues are accessible.

## Exact reductions used in the replay

For each destination d let C(d) be its set of eligible gateways by the deadline. For a read fiber F, the applicable options are ∩_(d∈F) C(d), not their union. With one erasure, include all fibers after deleting each one of the selected residues. A menu works exactly when it hits every option set. Remove supersets of smaller options, then branch on adding any member of an unmet option set. This exhausts every possible hitting menu; ignoring already-seen chosen subsets is sound because their covered sets are determined by those subsets. Greedily picking disjoint unmet option sets is only a lower bound, used to prune but never to certify an upper bound.

For adaptive reads use a recursion on (candidate destinations, unread coordinates, remaining depth, remaining erasures). A leaf is legal precisely when the menu meets the intersection of the candidates' options. Otherwise a query is legal when **every** possible returned value, and the erased branch if still permitted, succeeds with one fewer round. A constant query can be omitted since its nonerased branch supplies no information and the adversary may decline to erase it. This choice model differs from repeated observation: rereading an erased coordinate is not allowed here.

Compare the [Catalan forward-cost profiles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-minimum-loss-subset-profiles.md) and the [exact site bank for atomicity](https://github.com/eliottcassidy2000/math/blob/3fb869b2fac7addbf5b5801a6fab900dc10dabec/research/gilbreath-span-498-fixed-site-bridge-certificate-budget.md). One bank chooses a route; the other certifies a bridge. Neither determines a consecutive-prime run.

## Replay

Build the state rows from the [pinned triple closure](https://github.com/eliottcassidy2000/math/blob/9da898f637e9c48c726105b7de2331c3130c596f/research/gilbreath-span-498-full-triple-closure.md); then use [Weil's replay](https://github.com/eliottcassidy2000/math/blob/f7efa374110c17c98a6726b4d1f93e87b3b079b6/research/weil_gilbreath_span_498_minimum_gateway_menu_and_reads.md#replay) through the definition of A, omitting the second declaration of F if it is already used by the closure code. Only old and new pair neighbors and the 154 old-to-new triples are needed; [the three changed coordinates in every such bridge are fixed](https://github.com/eliottcassidy2000/math/blob/3fb869b2fac7addbf5b5801a6fab900dc10dabec/research/gilbreath-span-498-fixed-site-bridge-certificate-budget.md), so one may test just those triples, verifying 1,592 states and 90 bridge targets. Pass the following data object to the code below:
```js
const data={dest:q.slice(n),h:[...h.slice(n)],P,A:A.map(String)};
```
```js
(function(data){
const {dest,h,P,A:AA}=data;const A=AA.map(BigInt), K=dest.length;
const bi=i=>1n<<BigInt(i), low=x=>x&-x;
const G=A.reduce((s,_,i)=>s|bi(i),0n);
const lookup=new Map(A.map((_,i)=>[bi(i),i]));
const C=dest.map((_,i)=>A.reduce((s,a,j)=>s|(a&bi(i)?bi(j):0n),0n));
const cols=P.flatMap((p,i)=>dest.some(s=>s[i]!==dest[0][i])?[[p,i]]:[]);
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
function reduce(D){const z=[...new Set(D)].sort((x,y)=>pc(x)-pc(y)), out=[];
for(const x of z)if(!out.some(y=>(x&y)===y))out.push(x);
return out;}
function menus(D,upper=90,enumerate=true){
 D=reduce(D);if(D[0]===0n)return [99,[]];
 let best=upper,masks=[],visited=new Set();
 function f(S,c){if(c>best||visited.has(S))return;visited.add(S);
 const needs=D.filter(m=>!(m&S));
 if(!needs.length){if(c<best){best=c;masks=[]}masks.push(S);return;}
 let union=0n,lb=0;for(const n of needs)if(!(union&n)){union|=n;lb++;}
 if(c+lb>best||(!enumerate&&c+lb===best&&masks.length))return;
 for(let x=needs[0];x;x^=low(x))f(S|low(x),c+1);
 }
 f(0n,0);return [masks.length?best:99,masks];
}
function needs(J,marked,e){
 const all=[];for(let j=0;j<(e?J.length:1);j++){
  const D=new Map();let good=true;
  for(let i=0;i<K;i++){const key=(marked?h[i]+":":"")+J.map(([,c],k)=>!e||j!==k?dest[i][c]:"").join("");
   const t=(D.get(key)??G)&C[i]; if(t===0n){good=false;break;}D.set(key,t);}
  if(!good)return null;all.push(...D.values());
 }
 return reduce(all);
}
const [base, opts]=menus(C,7);
console.log({cols, base, opt:opts.length});
for(const marked of [true,false])for(const e of [0,1]){
 const o=[];for(let k=1;k<=cols.length;k++){
  let found=0,six=0,min=99,cnt=0,wit=null;
  function scan(J,i){
   if(J.length===k){const D=needs(J,marked,e);if(!D)return;found++;
    const ok=opts.filter(s=>D.every(m=>s&m));if(ok.length){six++;if(min>6){min=6;cnt=0;wit=null;}cnt+=ok.length;wit??=J.map(x=>x[0]);}
    else if(min>6){const [v,M]=menus(D,Math.min(min,20));if(v<min){min=v;cnt=0;wit=J.map(x=>x[0]);}if(v===min)cnt+=M.length;}
    return;
   }
   for(let j=i;j<=cols.length-(k-J.length);j++)scan([...J,cols[j]],j+1);
  }scan([],0);
  if(found)o.push({k,found,six,min,cnt,wit});
  if(six)break;
 }
 console.log({marked,e,results:o});
}
function adaptive(marked,menu){
 const bb=dest.map((_,i)=>bi(i)), all=bb.reduce((a,b)=>a|b,0n), cache=new Map(), gcache=new Map();
 function parts(j,B){const map=new Map();for(let i=0;i<K;i++)if(B&bb[i]){const c=dest[i].charCodeAt(cols[j][1]);map.set(c,(map.get(c)??0n)|bb[i]);}return [...map.values()];}
 function common(B){if(gcache.has(B))return gcache.get(B);let x=menu;for(let i=0;i<K&&x;i++)if(B&bb[i])x&=C[i];gcache.set(B,x);return x;}
 function can(B,d){if(common(B))return true;if(d===0)return false;const k=B+","+d;if(cache.has(k))return cache.get(k);
 for(let j=0;j<cols.length;j++){const c=parts(j,B);if(c.length>1&&c.every(b=>can(b,d-1))){cache.set(k,true);return true;}}
 cache.set(k,false);return false;}
 const init=marked?[...new Set(h)].map(x=>bb.reduce((s,b,i)=>s|(h[i]===x?b:0n),0n)):[all];
 for(let d=0;d<=cols.length;d++)if(init.every(B=>can(B,d)))return d;return 99;
}
console.log("adaptive",[[true,G],[false,G]].map(([m,g])=>[m,adaptive(m,g)]));
for(const m of [true,false]){const q=opts.map(g=>adaptive(m,g));console.log("adaptive menu6",m,Math.min(...q),q.filter(x=>x===Math.min(...q)).length);}
function solver(marked,menu){
 const b=dest.map((_,i)=>bi(i)), cache=new Map(), cc=new Map();
 const start=marked?[...new Set(h)].map(x=>b.reduce((s,t,i)=>s|(h[i]===x?t:0n),0n)):[b.reduce((s,t)=>s|t,0n)];
 function good(B){if(!cc.has(B)){let a=menu;for(let i=0;i<K&&a;i++)if(B&b[i])a&=C[i];cc.set(B,!!a);}return cc.get(B);}
 function ok(B,V,d,e){
  if(good(B))return true;if(!d)return false;const k=[B,V,d,e].join(":");if(cache.has(k))return cache.get(k);
  for(let j=0;j<cols.length;j++)if(V>>j&1){
   const c=new Map();for(let i=0;i<K;i++)if(B&b[i]){const a=dest[i].charCodeAt(cols[j][1]);c.set(a,(c.get(a)??0n)|b[i]);}
   const W=V^(1<<j);
   if(c.size>1&&(!e||ok(B,W,d-1,e-1))&&[...c.values()].every(a=>ok(a,W,d-1,e))){cache.set(k,true);return true;}
  }
  cache.set(k,false);return false;
 }
 for(let d=0;d<=cols.length;d++)if(start.every(B=>ok(B,(1<<cols.length)-1,d,1)))return d;return 99;
}
console.log("erasure adaptive",solver(true,G),solver(false,G));
console.log("six menu",opts.map(t=>solver(true,t)));
// Find the smallest explicit raw-erasure witness at full capacity.
for(let j=0;j<cols.length;j++){
 const bins=new Map();
 for(let i=0;i<K;i++){
  const s=cols.map(([,k],t)=>t===j?"":dest[i][k]).join("");
  if(!bins.has(s))bins.set(s,[]);bins.get(s).push(i);
 }
 for(const I of bins.values())if(I.reduce((s,i)=>s&C[i],G)===0n){
  let B=I.slice();for(const i of I){const L=B.filter(t=>t!==i);if(L.reduce((s,t)=>s&C[t],G)===0n)B=L;}
  console.log("unmarked obstructing reports",{missing:cols[j][0],bundle:B.map(i=>[i,h[i],cols.map(([,k])=>dest[i].charCodeAt(k)),pc(C[i])])});
 }
}


})(data);
```
