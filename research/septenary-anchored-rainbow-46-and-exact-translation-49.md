# Seven-symbol anchored menus: a 46-coordinate cover, but translation symmetry costs 49

The [seven-symbol lower bound](https://github.com/eliottcassidy2000/math/blob/3f1d59abbcf2bfdd9f20d77c0cd3add835789b9a/research/riemann-septenary-rainbow-anchored-lower-bound-unbalanced.md) is 38 even for unbalanced coordinates. The earlier [49-coordinate matching construction](https://github.com/eliottcassidy2000/math/blob/36a7319aaf0a4e500c4073c4984a414bc9d6e424/research/weil-septenary-anchored-rainbow-38-to-49.md) uses seven permutations and all their translates. The listed **46-permutation** family improves the anchored upper bound to 46, with balanced matchings and a common cut. It is verified against all 1,716 transports, including the empty set.

For a family invariant under one cyclic order-seven group of **target** translations, **49 is exact**. Thus reducing the earlier construction requires breaking that symmetry; deleting a whole translation orbit never works. This is an anchored menu statement, not a prime-phase realization.

## Exact lower bound within translation symmetry

A matching crossing the anchor cut corresponds to a permutation of the two shores. For source subset A and target subset B of the same size, we require some matching to send A to B. It suffices to use sizes zero through three by complementation. Target translations have free orbits on permutations, and each orbit has a unique representative sending 0 to 0. Precomposing by the inverse of any family member preserves all transports and allows us to assume the family contains the identity.

Among the five translation orbits on triples, choose the cyclic Fano plane: the seven translates of {0,1,3}. Each base permutation has as its inverse image one of the 30 labeled Fano planes. The selected inverse-image planes must jointly cover all 35 source triples, since every source triple has to reach the designated target orbit. On the identity-anchored list, five distinct planes cover at most **31** triples. So if six bases could work their planes would have to be distinct. There are exactly **42** choices of six planes including the identity's plane that cover all 35 triples.

For each of those 42 cases, fix the identity and choose one of the 24 normalized base permutations assigned to each of the other five planes. The replay keeps the remaining demands (source subset, target translation orbit) as a bitset. It picks an uncovered demand with fewest possible suppliers in the remaining groups, and branches over every supplier, fixing one group's base. If the union of the remaining groups cannot cover the remaining demands, that branch is impossible. Any cover must supply the selected demand through one of the branches, so the recursion is exhaustive. It rejects all 42 groups after **391,914** recursive calls. Fewer bases cannot work either, by padding to six if needed. The prior seven-base construction gives the matching upper bound in the symmetric model.

## Standalone verifier

The first part exhausts the restricted symmetry class. The last part simply checks the 46-permutation certificate; it does not rely on the search that found it.

```js
function fanoData(){
 const A=Array.from({length:128},(_,i)=>i).filter(x=>x.toString(2).split("1").length===4);
 const F=new Set;let z=11;for(let i=0;i<7;i++){F.add(z);z=((z<<1)&127)|(z>>6);}
 const G=new Map,P=[];
 function gen(w,m){
  if(w.length===7){P.push(w);return;}
  for(let i=1;i<7;i++)if(!(m&(1<<i)))gen([...w,i],m|(1<<i));
 }
 gen([0],1);
 for(let j=0;j<P.length;j++){
   let m=0n;
   for(let i=0;i<A.length;i++){
     let z=0;for(let s=0;s<7;s++)if(A[i]&(1<<s))z|=1<<P[j][s];
     if(F.has(z))m|=1n<<BigInt(i);
   }
   const list=G.get(m)??[];list.push(j);G.set(m,list);
 }
 const b=[...G],all=(1n<<35n)-1n,sol=[];
 let most5=0;
 function go(i,n,v,S,w){
  if(!n){if(w===5)most5=Math.max(most5,v.toString(2).split("1").length-1);
         if(w===6&&v===all)sol.push(S);return;}
  for(let j=i;j+n<=b.length;j++)go(j+1,n-1,v|b[j][0],[...S,j],w);
 }
 go(1,4,b[0][0],[0],5);go(1,5,b[0][0],[0],6);
 if(G.size!==30||b.some(([,a])=>a.length!==24)||most5!==31||sol.length!==42)throw Error("Fano planes");
 return {P,groups:b.map(x=>x[1]),sol};
}
const o=fanoData();
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n};
const A=Array.from({length:127},(_,i)=>i+1).filter(x=>pop(x)<=3), O=new Int8Array(128);
for(let x=1;x<128;x++){let lo=x,s=x;for(let t=0;t<7;t++){lo=Math.min(lo,s);s=((s<<1)&127)|(s>>6);}O[x]=lo;}
const image=(s,p)=>{let z=0;for(let j=0;j<7;j++)if(s&(1<<j))z|=1<<p[j];return z;};
const M=o.P.map(p=>A.reduce((z,s,i)=>z|(1n<<BigInt(i*128+O[image(s,p)])),0n));
const full=M.reduce((z,m)=>z|m,0n), base=full&~M[0];
const F=[];for(let b=base;b;b&=b-1n)F.push(b&-b);
const H=o.groups.map(g=>g.map(j=>M[j]));
const G=H.map(B=>B.reduce((z,x)=>z|x,0n));
const L=H.map((B,g)=>F.map(f=>B.flatMap((m,i)=>m&f?[i]:[])));
let count=0, cases=[];
function solve(S){
 const w=[];let nodes=0;
 function rec(need,R){
  ++nodes;if(!need)return true;if(!R.length)return false;
  if(need&~R.reduce((z,g)=>z|G[g],0n))return false;
  let mi=-1,mc=Infinity;
  for(let i=0;i<F.length;i++)if(need&F[i]){
    const c=R.reduce((n,g)=>n+L[g][i].length,0);
    if(!c)return false;
    if(c<mc){mc=c;mi=i;if(c===1)break;}
  }
  for(const g of R)for(const i of L[g][mi]){w.push(o.groups[g][i]);
   if(rec(need&~H[g][i],R.filter(x=>x!==g)))return true;
   w.pop();
  }
  return false;
 }
 const yes=rec(base,S.slice(1));return {nodes,yes,w:yes?[0,...w]:null};
}
for(const S of o.sol){let v=solve(S);count+=v.nodes;cases.push(v);if(v.yes)break;}
if(count!==391914||cases.length!==42||cases.some(v=>v.yes))throw Error('six translation families');
const COV=`5043621 2150643 3612405 2054136 2306145 6245031 0213564 1324605 2435016 3546120 4650231 5061342 6102453 0351426 1462530 2503641 3614052 4025163 5136204 6240315 3564102 1043562 2410365 1460253 4301256 3640512 6523401 0136542 1346052 6124530 5614320 1045623 0154623 2165034 0635421 2534610 4632501 2351064 4602315 5413206 4023516 0265143 4521360 3261054 3561204 3462105`.trim().split(/\s+/).map(s=>[...s].map(Number));
if(COV.length!==46||new Set(COV.map(x=>x.join(""))).size!==46||
   COV.some(x=>x.length!==7||new Set(x).size!==7))throw Error("permutations");
for(let a=0;a<128;a++)if(pop(a)<=3){
 const seen=new Set(COV.map(p=>image(a,p)));
 if(seen.size!==[1,7,21,35][pop(a)])throw Error("uncovered");
}
```
