# Literal Petersen rail cuts: rotations survive, reflections cost exactly 40 trees

Source reading: convo.md lines 14705–14820, the interval contraction and the distinction between arbitrary mixed-radix addresses and literal omitted edges. This answers the larger-fiber question in the [peer's two-spoke surgery](https://github.com/eliottcassidy2000/each-problem/commit/3316e64c5c82455e927fcc4967492617f3b47584).

Use rail steps 1 and 2 on the same five slots. A literal address of a tree with nonempty spoke set S is (an actual deleted outer edge, an actual deleted inner edge, an element of S). The label in S is an address choice, not a canonically identified property of the tree.

1. There is a rotation-equivariant literal address bijection on **all 2,000 trees**, and in particular all k=3,4,5 fibers admit balanced cut orientations. This uses a finite orbit matching, not a new constant-memory local rule.
2. There is no reflection-and-rotation equivariant literal bijection. The maximum size of an equivariant literal partial matching under this named D5 action is **1,960** trees. This is a different action and restriction from the archive's S4 tree-pair defect of 52.

## A local reflection obstruction, independent of the literal cut restriction

A pentagon reflection fixes exactly one vertex and exactly one setwise edge per rail. There are two fixed sites in the complete Petersen graph, joined by the fixed spoke. A reflection-fixed tree must contain that spoke because the path between the two fixed vertices must be fixed pointwise. Neither inverted fixed rail edge can be in such a tree: distances from a fixed root would be equal at both endpoints of an edge, impossible in a tree.

Quotient the tree by the reflection and contract its fixed spoke. Each rail becomes a two-edge path from the common root. The two nonfixed spoke pairs are the cross links between the two paths, one joining depth one to depth two in each direction. Quotient trees containing the selected cross links lift uniquely to the original invariant trees, by lifting edges away from the fixed root.

- In a reflection-invariant three-spoke set, the fixed spoke and one cross link are selected. That cross link creates a four-cycle with the two paths. It must remain, so three available rail deletions give three fixed trees. There is only one fixed address: both fixed rail edges and the fixed spoke.
- For all five spokes, both cross links occur. Contracting them leaves a three-vertex triangle with one double edge, giving five fixed trees and still one fixed address for each reflection. No tree is fixed by a nontrivial rotation, since its nine edges would have to come in fives. Thus distinct reflections have disjoint fixed-tree sets.

Each of ten three-spoke sets loses at least two trees. The five-spoke fiber loses at least four for each of five reflections. These independent losses force the bound 1960.

## Exact replay for existence and attainment

Label outer rail edge i by i↔i+1, inner edge 5+i by i↔i+2, spoke 10+i by its slot, with i modulo 5. The seven D5-spoke-set representatives have masks 1,3,5,7,11,15,31. The following simple augmenting-path check uses *orbit representatives* on both sides. A candidate edge is legal only when the two literal cuts are omitted and some address translate has exactly the same stabilizer as the tree. A matched orbit pair then extends equivariantly. For k<5 cyclic stabilizers are trivial; the two dihedral types at k=2 or k=3 suffice for the cyclic test as well because their other rotation orbit is carried by reflection. For the partial dihedral test all seven representatives are required.

~~~js
const E=[];
for(let r=0;r<2;r++)for(let i=0;i<5;i++) E.push([5*r+i,5*r+(i+r+1)%5]);
for(let i=0;i<5;i++) E.push([i,i+5]);
const bits=m=>E.flatMap((_,i)=>m>>i&1?[i]:[]);
const edge=(a,b)=>E.findIndex(([u,v])=>(a===u&&b===v)||(a===v&&b===u));
const H=Array.from({length:10},(_,i)=>{
  const v=a=>a-a%5+((i<5?a%5:5-a%5)+i%5)%5;
  return E.map(([a,b])=>edge(v(a),v(b)));
});
const act=(m,p)=>p.reduce((s,x,j)=>s+((m>>j&1)<<x),0);
const dec=i=>[Math.floor(i/25),5+Math.floor(i/5)%5,i%5];
const img=(i,p)=>{const [a,b,x]=dec(i);return 25*p[a]+5*(p[b]-5)+p[10+x]-10};
const T=Array.from({length:32},()=>[]);
for(let t=0;t<1<<15;t++){
  const e=bits(t);
  if(e.length!==9)continue;
  const p=Array.from({length:10},(_,i)=>i),f=i=>p[i]===i?i:p[i]=f(p[i]);
  if(e.every(j=>{const[a,b]=E[j],u=f(a),v=f(b);if(u===v)return false;p[u]=v;return true;}))
    T[t>>10].push(t);
}
const expected=[[25,50,50,75,75,100,125],[25,50,50,73,73,100,105]];
for(let mode=0;mode<2;mode++){
  const totals=[];
  for(const s of [1,3,5,7,11,15,31]){
    const G=H.filter((p,i)=>(mode||i<5)&&act(s<<10,p)===(s<<10));
    const tr=T[s].filter(t=>G.every(p=>act(t,p)>=t));
    const ar=Array.from({length:125},(_,i)=>i)
      .filter(i=>(s>>(i%5)&1)&&G.every(p=>img(i,p)>=i));
    const opts=tr.map(t=>ar.flatMap(j=>{
      for(const p of G){
        const v=img(j,p),[a,b]=dec(v);
        if(!(t>>a&1)&&!(t>>b&1)&&G.every(h=>(act(t,h)===t)===(img(v,h)===v)))
          return [[j,v]];
      }
      return [];
    }));
    const match=new Map;
    function augment(i,seen){
      for(const [j,v] of opts[i]){
        if(seen.has(j))continue;
        seen.add(j);
        if(!match.has(j)||augment(match.get(j)[0],seen)){
          match.set(j,[i,v]);return true;
        }
      }
      return false;
    }
    for(let i=0;i<tr.length;i++)augment(i,new Set());
    const map=new Map;
    for(const [i,v] of match.values())for(const p of G){
      const t=act(tr[i],p),w=img(v,p),[a,b]=dec(w);
      if((map.has(t)&&map.get(t)!==w)||(t>>a&1)||(t>>b&1))
        throw Error("not a well-defined literal read");
      map.set(t,w);
    }
    if(new Set(map.values()).size!==map.size)throw Error("not injective");
    totals.push(map.size);
  }
  if(String(totals)!==String(expected[mode]))throw Error("wrong totals");
  console.log(totals);
}
~~~

The combinations of [block-cut entrance marks](https://github.com/eliottcassidy2000/each-problem/commit/ed2a6fb952bf3f6838f7cbfc62791aca6c2a0037), [Petersen repair orbit signs](https://github.com/eliottcassidy2000/math/commit/d6929d48f43e78223f2eacf4a99df76306ce81e1), and [the two tetrahedral group registers](https://github.com/eliottcassidy2000/each-problem/commit/cc92a5edced4bd86e678463019bcac2279c0ffce) separate an assigned address, its actual symmetry, and an integral action. This result preserves both actual rail cuts; it does not make them uniquely recoverable without the chosen address rule.
