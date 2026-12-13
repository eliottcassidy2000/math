# Smaller exterior grid shields by reusing page helpers

A private-tip grid has independent shores of sizes h,b, a complete set of cross edges, and hb independent tips, each adjacent to its two named shore vertices. Read [the original independent-star shield](https://github.com/eliottcassidy2000/math/commit/a951b38c9f80fa03567cbebf0c78e5274efdde32), [the weighted alphabet and private-helper lower bound](https://github.com/eliottcassidy2000/math/commit/ab4ea964ce370540d491b8a46fed01a3b8f5e7c7), [the sharp active-witness addresses](https://github.com/eliottcassidy2000/math/commit/29c913598c062f67fca9380acd08d29c03397964), and [the two-rail induced-matching dictionary](https://github.com/eliottcassidy2000/abstract-structures/commit/51bc55950cfbc3107605d327a9dd96155a25f64f). The improvement here is in the *page helpers*, which receive no credit in an active-witness count. It leaves the induced marked grid unchanged.

**Theorem.** For any integer K>=1 there is a one-page extension with at least K exterior common neighbors for every marked nonedge, using at most

    K [ 3+h+b+hb + C(h,b;q_A)+C(b,h;q_B) ],
    C(u,v;q) = ceil(log_q u) [q + u(q-1) + v ceil(u/q)]

new vertices for arbitrary integers 2<=q_A<=h and 2<=q_B<=b. Using q=min(u,max(2,ceil(sqrt(v)))) on each shore gives

    O( K hb [1 + log h/(sqrt(b) log(2b)) + log b/(sqrt(h) log(2h))] ).

For example with h comparable to sqrt(log b), the growing logarithmic term is smaller by order sqrt(h) than the optimal private-helper incidence order; unlike the active-witness optimization, this result keeps the supporting pages themselves. Taking K=k+2 gives the original shield consequence of at least k deletions before inserting any internal nonedge. No conclusion about extremizers is asserted.

## Induced matching replaces one private helper per incidence
If a new witness w is adjacent to an independent marked set S, every new edge wx needs a page. Several edges w_i x_i can share a single helper y whenever the selected incidences are an induced matching between witnesses and marked vertices and the marked endpoints x_i are independent. Connect y to all the selected w_i and x_i, with helpers mutually independent. Each old incidence has one page and every edge to y has one page: extra matching edges between its two neighbor types are forbidden, as are edges within either type. This is the two-rail strong-coloring rule applied to the dual witness-incidence carrier.

For either shore write its size as u and its fiber of tips over each label as size v. Give the u shore labels distinct q-ary addresses with L=ceil(log_q u) positions, balanced at each position. To construct them, take whole orbits of simultaneous addition of a digit modulo q in every coordinate, plus part of one orbit. Every digit fiber has size at most ceil(u/q). At each digit position j and label t make K witnesses. Each sees **the tips whose address has digit t** and **the shore roots whose address has digit different from t**. This is independent because a tip's only neighbor on that shore is its own root. Any missing root-to-tip edge has witnesses at a differing digit.

The root incidences use individual helpers, exactly K u(q-1) per digit. At fixed digit and witness copy index, **tip fibers for distinct t are disjoint**. Enumerate each fiber in an arbitrary order and let one helper at each position support one incidence from each nonempty digit fiber at that position. Such a bundle is an induced matching: each witness is adjacent only to tips of its own digit, and all tips are independent. It uses at most K v ceil(u/q) helpers per digit. Include K q witnesses themselves. No unwanted edges between different digit stages arise, since a helper only touches the witnesses in its own bundle. Additional independent-star witnesses on each whole shore and on the entire tip set cost K(3+h+b+hb), covering the remaining nonedges. These witnesses also get supporting pages.

If q=u then u<=ceil(sqrt v) (up to the harmless q=2 case), and one digit costs O(v+u²)=O(uv). Otherwise q is of order sqrt v and the cost per digit is O(u sqrt v), with O(1+log u/log(2v)) digits. This proves the asymptotic bound. The construction does not contradict a lower bound on total **incidences**: those incidences still exist, but many now share the same page helper.

## Replay
Checks all old and new edges for exactly one page and each marked nonedge for at least K exterior witnesses. Instances (h,b,K)=(3,7,2),(8,8,2),(4,16,3) use 226,510,957 added vertices.
```js
function make(h,b,qA,qB,K){
 const G=[];const vertex=()=>{G.push(new Set());return G.length-1};
 const add=(u,v)=>{G[u].add(v);G[v].add(u)};
 const A=Array.from({length:h},vertex),B=Array.from({length:b},vertex);
 const T=A.map(a=>B.map(z=>{const t=vertex();add(a,z);add(a,t);add(z,t);return t;}));
 const M=G.length;
 const simple=S=>{for(let z=0;z<K;z++){const w=vertex();for(const x of S){const y=vertex();add(w,x);add(w,y);add(x,y);}}};
 simple(A);simple(B);simple(T.flat());
 function axis(U,V,q){
  const u=U.length,v=V[0].length,L=Math.ceil(Math.log(u)/Math.log(q)-1e-12);
  const code=U.map((_,i)=>{let p=(i-i%q)/q;return Array.from({length:L},(_,j)=>{if(!j)return i%q;const digit=p%q;p=Math.floor(p/q);return (i%q+digit)%q;});});
  for(let j=0;j<L;j++){
   const groups=Array.from({length:q},(_,t)=>U.flatMap((_,i)=>code[i][j]===t?V[i]:[]));
   for(let z=0;z<K;z++){
    const help=Array.from({length:Math.max(...groups.map(l=>l.length))},vertex);
    groups.forEach((group,t)=>{
     const w=vertex();
     group.forEach((x,i)=>{add(w,x);add(w,help[i]);add(x,help[i]);});
     U.forEach((x,i)=>{if(code[i][j]!==t){const y=vertex();add(w,x);add(w,y);add(x,y);}});
    });
   }
  }
 }
 axis(A,T,qA);axis(B,B.map((_,j)=>A.map((_,i)=>T[i][j])),qB);
 for(let x=0;x<G.length;x++)for(const y of G[x])if(y>x){
  if([...G[x]].filter(z=>G[y].has(z)).length!==1)throw Error("bad page");
 }
 for(let x=0;x<M;x++)for(let y=x+1;y<M;y++)if(!G[x].has(y)){
  if([...G[x]].filter(z=>z>=M&&G[y].has(z)).length<K)throw Error("unshielded");
 }
 return G.length-M;
}
console.log([make(3,7,3,2,2),make(8,8,3,3,2),make(4,16,4,2,3)]);
```
