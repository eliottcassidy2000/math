# Two-coordinate cube descent with mixed singleton and double fibers

**PROVED, for a prescribed contact matching.** The [singleton mixed-mark criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b699d064e244637b47fcd3d97b54403f00b5fa1f/sources/split-witt-two-coordinate-mixed-mark-singleton-exact-criterion.md) allows two suffix bits and specified contacts. With double fibers, there is still an exact reduction to binary choices followed by a signed-cycle test. Neither the all-marked four-color test nor the one-coordinate isolation rule can be used unchanged.

Take distinct projected words P in Q_n and a subset D required to have two lifted centers; all other fibers are singletons. A legal final set has no distance-two pairs and its distance-one pairs form a matching. A double fiber must be an adjacent pair in the suffix square (opposite pairs have distance two); a three-center fiber is impossible. Prescribe the horizontal contact pairs M as a matching among projected distance-one pairs of singleton fibers. The only other contacts are the vertical ones at D.

## Local tests

1. A double fiber cannot have **any** projected distance-one neighbor: distances from a given suffix to the two ends of an adjacent suffix edge have opposite parity, so one of them is exactly one. This would give lifted distance two.
2. At projected distance two, suffix sets must be disjoint. Two double fibers at that distance must be complementary parallel edges of the suffix square. A singleton at distance two from a double must lie on its complementary edge.
3. A singleton–singleton pair at projected distance one has equal suffixes for a contact and opposite suffixes otherwise. At projected distance two its suffixes must differ. Base distances at least three are automatically safe.

These statements enumerate every possible pair constraint. Once they hold, the only degree constraint is that M is a matching, because each double is isolated from horizontal contacts.

## Binary branch choices, then one signed graph

On each connected component of the singleton distance-one graph choose one bit t, the common parity of the suffix. At a singleton x write the suffix as (s_x, s_x XOR t_x). The s variables remain unknown.

On each connected component of the distance-two graph induced by D choose one direction bit r: for every double in that component its edge has fixed suffix coordinate r (0 or 1), with value q_x still unknown. Equal orientations in a component are forced by disjointness of its adjacent edges in that graph.

Now every remaining condition is a named XOR equation in s and q:
- a singleton distance-one edge gives s_x XOR s_y = 0 for a contact and 1 otherwise;
- a singleton distance-two edge with the same t on both ends gives s_x XOR s_y = 1; differing t makes it automatic;
- a double distance-two edge gives q_x XOR q_y = 1;
- a double x and singleton y at projected distance two give q_x XOR s_y = 1 XOR (r_x AND t_y), since the singleton must have the opposite value in the double's fixed coordinate.

For each branch of (t,r), the lift exists iff every cycle in this last signed graph has zero XOR. A spanning forest integrates these equations, giving exactly 2^c lifts on a successful branch, where c includes isolated vertices. Sum over branches: every legal named lift has a unique (t,r) and then a unique assignment of its actual s,q labels. The number of centers is |P|+|D|, and the number of isolated centers is |P|−|D|−2|M|.

## Sharp small witnesses

A pair of double fibers at projected distance two **can** lift: assign complementary parallel suffix edges. That is impossible with one appended bit. But place doubles at 000 and 011 and a singleton at 101. All three projected distances are two. The two doubles must partition the suffix square, so the singleton has no legal suffix, even though the double-only graph is one edge and hence bipartite. With no singleton fibers the criterion simplifies: there must be no projected distance-one edges, and the distance-two graph must be bipartite; every feasible component has exactly four choices.

This keeps the distinction from the [named routing cycle obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/377fdf4650db1f6c85b15e9a6a7c2a0a33e68bed/abstract-concepts/split-witt-doubling-named-contact-routing-cycle-space.md): here the XOR graph depends on the chosen parity and double-edge directions; there the route graph is already specified. This is an exact finite lift test, not a polynomial-time claim for searching all branches, and not arithmetic gluing.

## Replay

All 119 choices of occupied fibers and legal candidate horizontal matchings in the projected square were checked against enumeration of the suffix sets; 35 admit a lift. The mixed triangle above is also checked.

```js
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const labels=[[0],[1],[2],[3]],edges=[[0,1],[2,3],[0,2],[1,3]];
const pairs=P=>P.flatMap((x,i)=>P.slice(i+1).map(y=>[x,y,wt(x^y)]));
const key=(x,y)=>x+","+y;
function brute(P,D,M){
 const list=pairs(P), F={};let count=0;
 function rec(i){
  if(i===P.length){count++;return;}
  const x=P[i];
  for(let L of D.has(x)?edges:labels){
   let good=true;
   for(const [u,v,d] of list)if(v===x&&F[u]){
    let contacts=0;
    for(let a of F[u])for(let b of L){let h=d+wt(a^b);if(h===2)good=false;if(h===1)contacts++;}
    if(contacts!==Number(M.has(key(u,v))))good=false;
   }
   if(good){F[x]=L;rec(i+1);delete F[x];}
  }
 }
 rec(0);return count;
}
function algebra(P,D,M){
 const E=pairs(P), A=P.filter(x=>!D.has(x)), B=P.filter(x=>D.has(x));
 const H=E.filter(e=>e[2]===1), K=E.filter(e=>e[2]===2);
 if(H.some(([x,y])=>D.has(x)||D.has(y)))return 0;
 let degree={};for(let edge of M){let [x,y]=edge.split(",").map(Number);if(!H.some(([u,v])=>x===u&&y===v))return 0;degree[x]=(degree[x]??0)+1;degree[y]=(degree[y]??0)+1;}
 if(Object.values(degree).some(n=>n>1))return 0;
 const comps=(V,E)=>{let root={},n=0;for(let x of V)if(root[x]===undefined){root[x]=n;let Q=[x];while(Q.length){let u=Q.pop();for(let [a,b] of E){let v=a===u?b:b===u?a:null;if(v!==null&&root[v]===undefined){root[v]=n;Q.push(v);}}}n++;}return {root,n}};
 let S=comps(A,H),T=comps(B,K.filter(([x,y])=>D.has(x)&&D.has(y)));
 let total=0, N=S.n+T.n;
 for(let f=0;f<2**N;f++){
  const t=x=>f>>S.root[x]&1, r=x=>f>>(S.n+T.root[x])&1;
  let C=H.map(([x,y])=>[x,y,1^Number(M.has(key(x,y)))]);
  for(let [x,y] of K){
   if(D.has(x)&&D.has(y))C.push([x,y,1]);
   else if(D.has(x)||D.has(y)){if(!D.has(x))[x,y]=[y,x];C.push([x,y,1^(r(x)&t(y))]);}
   else if(t(x)===t(y))C.push([x,y,1]);
  }
  let Z={}, cc=0, ok=true;
  for(let x of P)if(Z[x]===undefined){cc++;Z[x]=0;let Q=[x];
   while(Q.length){let u=Q.pop();for(let [a,b,c] of C){let v=a===u?b:b===u?a:null;if(v===null)continue;
    let bit=c^Z[u];if(Z[v]===undefined){Z[v]=bit;Q.push(v);}else if(Z[v]!==bit)ok=false;
   }}
  }
  if(ok)total+=2**cc;
 }
 return total;
}
let cases=0, passes=0;
for(let mask=0;mask<81;mask++){
 let P=[0,1,2,3].filter(x=>Math.floor(mask/3**x)%3),D=new Set(P.filter(x=>Math.floor(mask/3**x)%3===2));
 let H=pairs(P).filter(e=>e[2]===1 && !D.has(e[0]) && !D.has(e[1]));
 for(let m=0;m<2**H.length;m++){
  let L=H.filter((_,i)=>m>>i&1),V=L.flatMap(([x,y])=>[x,y]);if(new Set(V).size!==V.length)continue;
  let M=new Set(L.map(([x,y])=>key(x,y))),a=algebra(P,D,M),b=brute(P,D,M);
  if(a!==b)throw Error([mask,m,a,b]);cases++;passes+=+(a>0);
 }
}
if(algebra([0,3,5],new Set([0,3]),new Set())||brute([0,3,5],new Set([0,3]),new Set()))throw Error("mixed triangle");
console.log({cases,passes});
```
