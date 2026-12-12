# The nonagon's characteristic-three excess comes from short vertex orbits

[Fermat's nonagon switching census](https://github.com/eliottcassidy2000/math/commit/a1187819b7c959456593730f32a0a0487905df19) found 176 affine relabelings whose fixed-class dimension over \(\mathbb F_3\) exceeds the tame dimension. A weighted graph on vertex orbits explains the extra dimensions without eliminating the \(54\times66\) system. It also gives the exact fixed-class count over **every odd cyclic palette**, including all depths of the prime 3.

## Edge-cycle equations collapse to vertex-orbit sums

Let \(g\) be an automorphism of a connected graph, and work with additive skew edge labels modulo gradients, over an odd cyclic ring \(R=\mathbb Z/m\). Fix arbitrary reference orientations. A fixed switching class can be represented by an edge vector \(x\) and a vertex potential \(a\) such that \((g-1)x\) is the gradient of \(a\) (the choice of overall sign does not matter). Solve this equation one unordered edge orbit at a time. If the total reversal on its cycle is negative, closing the recurrence determines its starting edge value uniquely, since 2 is a unit. If the total reversal is positive, closing yields one consistency equation on potentials and leaves one free edge value.

Write \(A_i\) for the sum of the potential on vertex orbit \(i\), and \(\ell_i\) for its length. An edge between distinct vertex orbits always has positive return. Its length is \(L=\operatorname{lcm}(\ell_i,\ell_j)\), so summing along the carried **oriented** edge orbit gives just
\[
(L/\ell_i)A_i-(L/\ell_j)A_j=0.
\]
A positive-return orbit inside one vertex orbit gives the zero equation; negative returns were already solved. Thus it suffices to keep one weighted edge per pair of distinct vertex orbits which are adjacent in the graph.

Let \(b\) be the number of positive-return edge orbits, \(v\) the number of vertex orbits, and \(K_m\) the number of solutions of the weighted orbit equations on vertex-orbit sums. The sum map from vertex potentials onto those orbit sums is surjective, with \(m^{|V|-v}\) possibilities per vector. Each consistent potential has \(m^b\) edge solutions, and each fixed class is counted \(m^{|V|}\) times (its \(m^{|V|-1}\) gradient representatives, and \(m\) potential choices per representative). The result is the exact count
\[
m^{\,b-v}K_m .
\]

## Read the rank in odd characteristic

Over \(\mathbb F_p\), label each orbit by \(v_p(\ell_i)\). After dividing the orbit-sum variable by the prime-to-\(p\) part of its length, edges at the same level identify variables. An edge across levels forces the higher-level variable to zero, with no constraint on the lower one. Thus \(K_p=p^k\), where \(k\) counts the same-level connected components which are **not pinned by any edge from a lower level**. In tame characteristic the whole orbit graph is connected at level zero, giving \(k=1\). The exact excess in odd characteristic is \(k-1\).

For the nonagon's 12-line graph, the complete distribution of wild rows is:

| Number of relabelings | Vertex orbit lengths | Unpinned short components | Tame dimension | \(\mathbb F_3\) dimension |
|--:|:--|--:|--:|--:|
| 72 | 1,2,3,6 | 2 | 6 | 7 |
| 72 | 1,2,3,6 | 2 | 7 | 8 |
| 32 | 1,1,1,3,3,3 | 3 | 13 | 15 |

In all three cases the long orbits form one connected level-one component, and each short singleton is adjacent to it. The two order-six types have the same weighted **vertex** chart; their tame dimensions differ because their positive-return **edge** orbit counts differ. Outside these rows the replay finds no excess.

## Higher powers do not create further excess

Over \(\mathbb Z/3^e\), make the same unit change to the potential sums. In each of these wild charts the long-orbit variable \(B\) is common, and the equations are \(B=3A_i\) for each short-orbit variable \(A_i\). One \(A_i\) is arbitrary; the other \(k-1\) can differ from it by any 3-torsion residue. Hence \(K_{3^e}=3^e 3^{k-1}\), independently of how large \(e\) is. No other relabeling has 3-primary torsion: the weighted integer orbit matrix has rank \(v-1\) over the rationals (all lengths can be inverted) and also modulo 3 when \(k=1\). The same rank argument applies at primes at least 5, since all vertex orbit lengths are prime to them.

By CRT the full formula for an odd palette size \(m\) is therefore
\[
\#\mathrm{Fix}_m(g)=m^{\,d_0(g)}\gcd(m,3)^{\,\delta(g)},\qquad
d_0=b-v+1,\quad \delta=k-1,
\]
where \(k\) in the exponent is computed at \(p=3\). Equivalently, the 3-primary factors of \(g-1\) on the integral switching quotient have order **3**, never 9; exactly one or two occur on the wild rows. This is for additive skew labels, not the affine action on binary orientation bits, and not an assertion of absolute shtuka descent.

## Replay

The affine-line permutations are generated as in Fermat's replay; the new calculation only constructs vertex and edge orbits. It also enumerates the weighted orbit equations over \(\mathbb Z/9\) for a representative of each exceptional type.

```js

const mod=(x,p)=>(x%p+p)%p, dirs=[[1,0],[0,1],[1,1],[1,2]], E=[], idx={};
for(let i=0;i<12;i++)for(let j=i+1;j<12;j++)if((i/3|0)!==(j/3|0)){idx[i+','+j]=E.length;E.push([i,j]);}
const perms=[];
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++)for(let d=0;d<3;d++)if(mod(a*d-b*c,3))
for(let s=0;s<3;s++)for(let t=0;t<3;t++) {
 const g=[];
 for(const [u,v] of dirs)for(let k=0;k<3;k++){
 const P=[];
 for(let x=0;x<3;x++)for(let y=0;y<3;y++)if(mod(u*x+v*y,3)===k) P.push([mod(a*x+b*y+s,3),mod(c*x+d*y+t,3)]);
 let h=dirs.findIndex(([r,z])=>new Set(P.map(([x,y])=>mod(r*x+z*y,3))).size===1);
 g.push(3*h+mod(dirs[h][0]*P[0][0]+dirs[h][1]*P[0][1],3));
 }
 perms.push(g);
}

const replay = (() => {

function cycle(g){
 const C=[],id=Array(g.length).fill(-1);
 for(let i=0;i<g.length;i++)if(id[i]<0){
   const j=C.length,T=[];
   for(let u=i;id[u]<0;u=g[u]){id[u]=j;T.push(u);}
   C.push(T);
 }
 return [C,id];
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function orbitChart(g,p){
 const [C,id]=cycle(g),lengths=C.map(x=>x.length),n=C.length;
 const scale=lengths.map(x=>{let v=0;for(;x%p===0;x/=p)v++;return v;});
 const pa=lengths.map((_,i)=>i), pin=new Set();
 function root(i){while(i!==pa[i])i=pa[i];return i;}
 for(const [a,b] of E){
  const i=id[a],j=id[b]; if(i===j)continue;
  if(scale[i]===scale[j])pa[root(i)]=root(j);
  else pin.add(scale[i]>scale[j]?i:j);
 }
 const mark=new Set([...pin].map(root)), cc=new Map();
 for(let i=0;i<n;i++){const r=root(i);cc.set(r,(cc.get(r)||0)+1);}
 const k=[...cc.keys()].filter(r=>!mark.has(r)).length;
 const [ec,eids]=cycle(E.map(([i,j])=>idx[[g[i],g[j]].sort((a,b)=>a-b).join(',')]));
 const pos=ec.filter(t=>t.reduce((x,e)=>x^(g[E[e][0]]>g[E[e][1]]),0)===0).length;
 const ord=lengths.reduce((a,b)=>a*b/gcd(a,b),1);
 return {d:pos-n+k,tame:pos-n+1,k,ord,lengths,blocks:[...cc].map(([r,n])=>[scale[r],mark.has(r)?1:0,n]).sort()};
}
const hist={},wild={},charts={};
for(const g of perms){
 const R=orbitChart(g,3);
 hist[R.d]=(hist[R.d]||0)+1;
 if(R.k>1){
  const k=[R.ord,R.tame,R.d].join("/");
  wild[k]=(wild[k]||0)+1;
  const x=JSON.stringify([R.lengths.slice().sort(),R.blocks]);
  (charts[k]??={})[x]=((charts[k]??{})[x]||0)+1;
 }
}
if(perms.length!==432)throw Error("group");

const witnessed=new Set();
for(const g of perms){
 const R=orbitChart(g,3), type=[R.ord,R.tame,R.d].join("/");
 if(R.k===1||witnessed.has(type))continue;
 witnessed.add(type);
 const [C,id]=cycle(g), d=R.lengths, edges=E.flatMap(([a,b])=>id[a]===id[b]?[]:[[id[a],id[b]]]);
 const cons=edges.map(([i,j])=>{const L=d[i]*d[j]/gcd(d[i],d[j]);return [i,j,L/d[i],L/d[j]];});
 const u=Array(d.length).fill(0);
 let n=0;
 function go(i){if(i===u.length){n++;return;}
   for(let x=0;x<9;x++){u[i]=x;if(cons.every(([a,b,f,h])=>a>i||b>i||(f*u[a]-h*u[b])%9===0))go(i+1);}
 }
 go(0);
 if(n!==9*3**(R.k-1))throw Error("mod-9 control "+type);
}
const expect={"6":108,"7":72,"8":72,"11":54,"15":80,"20":36,"23":9,"43":1};
if(JSON.stringify(hist)!==JSON.stringify(expect)||JSON.stringify(wild)!=='{"6/6/7":72,"6/7/8":72,"3/13/15":32}')throw Error("fixed-dimension census");
return {hist,wild,charts,mod9Tests:[...witnessed]};
})();
console.log(replay);
```
