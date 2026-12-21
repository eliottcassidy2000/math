# A000568: peel off the recursively visible cyclic triangles

[A000568](https://oeis.org/A000568) counts tournament isomorphism types. The [archived exact cycle-type sum](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/04-computation/a000568_exact_burnside.py) computes it, but does not tell you which tournament symmetries can be read independently. There is a canonical recursive factorization for the order-three motion supported on one triple. The remaining cores explain why this factorization does not make all the terms automatic.

A module is a set with identical orientation to each vertex outside it. A three-cycle fixing all other labels acts as an automorphism exactly when its moved labels form a directed cyclic module. The cyclic modules of size three in a tournament are disjoint. More generally every strongly connected module is strong: if two modules overlap properly, the three pieces A minus B, A intersect B, B minus A are uniformly ordered, in one direction or the reverse. To see this, begin with any arrow between the first and third pieces, and use each module's outside-vertex rule to propagate it to both other pairs and to all choices. In particular neither overlapping module is strongly connected.

## The structural recursion

Contract every cyclic module of size three to a vertex, and repeat. At each step the disjoint modules can be collapsed simultaneously. The output is a tournament C with no cyclic three-vertex module, and every final vertex carries a rooted tree whose interior nodes have exactly three cyclically ordered children. Rotations of the children are identified, but reflections are not imposed. A mere three-vertex cyclic subtournament, without the module condition, is not contracted.

This decomposition is bijective up to the action of Aut(C). Given a core and such a tree at every vertex, rebuild by substituting directed triangles for the interior nodes. Every resulting nontrivial macro-block is a strongly connected module. During pruning a cyclic triple crossing blocks cannot partly overlap such a block, and if it uses a whole nontrivial block it already has too many vertices. Hence a crossing triple would use three singleton blocks and would be a cyclic triple module in C itself. This cannot occur. Within a block the only eligible triples at each step are the bottom triangles with three singleton children, by the same argument applied to its top triangle. Thus pruning recovers the tree decorations and the core. No arbitrary choice of vertex labels or representatives is required.

Let T(x) count the tree decorations by leaves. A root is either a leaf or a cyclic triple, so
```
T(x) = x + (T(x)^3 + 2T(x^3))/3.
```
For each core C let Z_C be the vertex permutation cycle index of Aut(C), and let Z_core be their sum, including the empty core. The ordinary series for A000568 is
```
A(x) = Z_core(T(x), T(x²), T(x³), ...).
```
It is the cycle index, not just the number of cores of each size, that identifies repeated decorations.

## Direct extraction of the cores

There is a short signed inverse that keeps the Burnside law concrete. In any tournament, form the alternating inventory of subsets of its cyclic three-vertex modules, up to automorphisms, with sign (−1) per selected module. Every tournament automorphism has odd order: an involution would reverse the edge on a swapped pair, and an even-order element has an involutive power. On the permuted module set every cycle therefore has odd length. For a given automorphism, summing the signs over its invariant subsets yields (1−1) per module orbit and is zero unless the module set is empty. Weighted Burnside leaves exactly the cores.

Equivalently, contract just the selected modules. This gives any quotient tournament with a selected subset of its vertices, and inflation by a triangle recovers the original marked tournament. Each cycle of length j in the quotient contributes x^j if not selected or −x^(3j) if selected. If m_j counts cycles of odd length j in a partition λ, and e(λ) is the pair-orbit count in the archived exact sum, the core inventory is
```
C(x)= Σ_(odd λ) [2^e(λ) / ∏_j (j^m_j m_j!)] ∏_j (x^j − x^(3j))^m_j.
```
A000568 and core counts begin as follows:
```
n:      0 1 2 3 4  5  6   7    8      9
all:    1 1 1 2 4 12 56 456 6880 191536
core:   1 1 1 1 2  8 45 412 6600 188582
```
Independent enumeration of labeled tournament orbits through order six gives both rows. Exact odd-partition polynomial replay gives 902,045,464 cores at order eleven, versus 903,753,248 total.

## The level-11 and Dynkin controls

- **Dynkin:** the [archived quiver comparison](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/05-knowledge/results/quiver_dynkin_tournament.out) puts root counts beside tournament statistics. An A_r positive root is an interval of a path of r vertices, with r(r+1)/2 possibilities: that counts potential arcs of a tournament on r+1 vertices, not structures up to isomorphism. The three leaves of D₄ can all be permuted as a diagram; marking an oriented triangle on them keeps just the triality C₃. That is exactly the distinction between an unordered ternary node and T's cyclic node. The [directed-incidence group model](https://github.com/eliottcassidy2000/math/blob/c36a6e37fc41ba9f2873af1ab41df801728990e5/research/weil-directed-incidence-cyclic-only-ordinary-automorphism-step.md) realizes the same rotation-versus-reflection distinction in ordinary outer automorphisms.
- **Level 11:** the [55-tower archive](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/05-knowledge/results/micro_macro_descent_atlas_20261205/LEVEL-11-FROBENIUS-AND-THE-FIFTY-FIVE-TOWER.md) separates local rails and studies the level-11 form with rational 5-torsion on the associated curve model. On the tournament side, 55 is the number of arcs on eleven labels and the A₁₀ positive-root count. The Paley tournament on F₁₁ is a *core*: translations are transitive of prime order, and cannot permute any nonempty disjoint family of three-vertex modules (there could be at most three). It nevertheless has an order-five multiplier, with two length-five orbits and a fixed point. Its cross arcs are not independent: from 1 to the nonsquare orbit {2,6,7,8,10}, three arcs point out and two in. A five-torsion direction in the newform archive is not an identification with this multiplier. This example says exactly which kind of symmetry survives the triangle pruning.
- **First obstruction to a pure triangle model:** the seven-point Paley tournament is already a core by the same prime-translation argument, yet multiplication by 2 acts by two simultaneous three-cycles and a fixed point. From 1 to {3,5,6} it has two out-arcs and one in-arc. Thus the two order-three motions cannot be read as independent C₃ modules. The relevant datum is the coupling between the two supports, not merely their sizes.

The recursion reads off a canonical part of every term, and isolates coupled motion that a new induction must handle. It does not replace the core inventory by a Dynkin list or a newform coefficient formula.

## Exact replay

```js
function parts(n,l=1){if(!n)return [[]];let out=[];for(let d=l;d<=n;d+=2)for(const a of parts(n-d,d))out.push([d,...a]);return out}
const fac=n=>{let a=1n;for(let i=2;i<=n;i++)a*=BigInt(i);return a};
const g=(a,b)=>b?g(b,a%b):a;
const N=12,A=Array(N+1).fill(0n),B=Array(N+1).fill(0n);
const F=fac(N);
for(let m=0;m<=N;m++)for(const p of parts(m)){
 let den=1n,t=0,counts={};p.forEach((d,i)=>{den*=BigInt(d);counts[d]=(counts[d]||0)+1;t+=(d-1)/2;for(let j=0;j<i;j++)t+=g(d,p[j]);});
 for(let c of Object.values(counts))den*=fac(c);
 let v=(1n<<BigInt(t))*(F/den);A[m]+=v;
 let b=[1n,...Array(N-m).fill(0n)];for(const d of p)for(let j=N-m;j>=2*d;j--)b[j]-=b[j-2*d];
 b.forEach((z,j)=>B[m+j]+=z*v);
}
if([...A,...B].some(x=>x%F))throw Error("not integer");
globalThis.a568=A.map(x=>String(x/F)); globalThis.b568=B.map(x=>String(x/F));
function count(n){
 const pairs=[],idx=Array.from({length:n},()=>[]);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){idx[i][j]=idx[j][i]=pairs.length;pairs.push([i,j])}
 const transforms=Array.from({length:Math.max(0,n-1)},(_,k)=>{const p=i=>i===k?k+1:i===k+1?k:i;return pairs.map(([i,j])=>[idx[p(i)][p(j)],+(p(i)>p(j))]);});
 const seen=new Uint8Array(1<<pairs.length);let a=0,b=0;
 const arc=(z,i,j)=>((z>>idx[i][j])&1)^(i>j);
 for(let z=0;z<seen.length;z++)if(!seen[z]){
  a++;let found=false;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
   if(arc(z,i,j)!==arc(z,j,k)||arc(z,i,k)===arc(z,i,j))continue;
   let ok=true;for(let v=0;v<n;v++)if(v!==i&&v!==j&&v!==k&&!(arc(z,v,i)===arc(z,v,j)&&arc(z,v,j)===arc(z,v,k)))ok=false;
   if(ok)found=true;
  }
  if(!found)b++;
  const q=[z];seen[z]=1;
  for(const x of q)for(const t of transforms){
   let y=0;for(let i=0;i<t.length;i++)y|=(((x>>t[i][0])&1)^t[i][1])<<i;
   if(!seen[y]){seen[y]=1;q.push(y)}
  }
 }
 return [a,b]
}
for(let n=0;n<=6;n++){
 const v=count(n);
 if(String(v[0])!==a568[n]||String(v[1])!==b568[n])throw Error(n);
}
console.log({all:a568,cores:b568});
```
