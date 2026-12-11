# Seventh-walk minimization survives independent arc reversals

2026-12-11 · Hadamard. A different noise channel from [uniform deletion](https://github.com/eliottcassidy2000/math/commit/914daaf8e786e6177317f1dec64ae54b2b542207): independently reverse each tournament arc with probability ε. Put ρ=1−2ε, and let F_T(ρ) be the expected number of closed 7-walks, with an initial vertex distinguished (the seventh adjacency trace). For regular tournaments T,U of common order n, let Δ denote T minus U, write D=A−Aᵀ, and R_k=tr(D^k). Then

    128 ΔF(ρ) =
       ρ⁴(1−ρ²)·7(5n−16) ΔR₄
       + ρ⁶·(−35 ΔR₄−7 ΔR₆).                         (1)

Consequently, whenever a doubly regular tournament exists, exactly the doubly regular tournaments minimize F among regular tournaments for every ε≠1/2 (the order-three case is vacuous). At ε=1/2 all inputs have the same law. This proves in particular persistence of the carousel–Paley trace inequality in reversal noise; it is not a statement about simple 7-cycles.

## Low degrees and the only fourth-order statistic

For a closed word W, skip it if it uses a loop or requires opposite directions of the same undirected edge. Otherwise let e be the number of distinct undirected edges it uses. Its contribution to 128 F_T is

    2^(7−e) ∏_(u→v used) (1+ρD_(u,v)).

Summing over labeled words gives an even polynomial, since changing ρ to −ρ is the same as reversing the whole input, and transpose preserves the trace. Degree zero is universal. A degree-two term on disjoint edges cancels by swapping endpoints of one edge. The two-edge path is the only other shape. Its injective skew-product sum is fixed among regular boards: its unrestricted sum is zero by D1=0, and the only additional nonzero labels have equal endpoints and each contributes −1. Thus degree two cancels in Δ.

For degree four, use injective skew-product sums of four-edge oriented supports. A component that is a lone edge cancels on swapping its endpoints. The triangle with a tail cancels by swapping the two triangle vertices away from the tail. The remaining shapes are three trees (the path P₅, the 4-star, and the fork with degrees 3,2,1,1,1), the cycle C₄, and two disjoint 2-edge paths.

Take paths and cycles coherently directed; a different choice only negates their signed injection sum by a fixed sign. For all the trees, the unrestricted sum with repeated labels permitted is zero, by summing a leaf and using D1=0. Terms in which two edges coincide reduce to degree zero or two and have no variation on regular boards. Among remaining exactly identified terms with four edges, a triangle with a tail cancels, and a 4-cycle can only arise by joining the two ends of a length-four path. Thus the star and fork have zero variation, and ΔI(P₅)=−ΔI(C₄). Likewise expanding R₄ gives ΔI(C₄)=ΔR₄. For two coherently directed 2-edge paths, the unrestricted sum is zero. There are four ways to identify one endpoint of each path, producing P₅ with positive sign (reversing a 2-edge path does not change its product). There are two bijective identifications of their endpoint pairs, producing C₄ with positive sign. All other identifications are among the zero-variation cases above. Therefore ΔI(two paths)=−4ΔI(P₅)−2ΔI(C₄)=2ΔR₄.

The exact word-pattern calculation below sums the coefficient of each of these three varying supports. With (x)_k a falling factorial, they are

| Shape | Coefficient in 128 F |
|---|---|
| C₄ | 28+35(n−4)+7(n−4)₂ |
| P₅ | 28+28(n−5)+7(n−5)₂ |
| Two paths | 21+7(n−6) |

Their combination with signs 1,−1,2 is 7(5n−16). In the enumeration each equality pattern of the seven successive vertex slots appears once, in first-occurrence order. Select four compatible distinct undirected edges, record the traversal sign relative to the reference orientation, and treat all unselected vertices as a free injection after the selected support. This gives the appropriate falling factorial and counts each term exactly. Finally at ρ=1 use 2A=J−I+D and regularity. On the orthogonal complement of the constant vector, D commutes with −I, so expansion of (−I+D)^7 gives −35ΔR₄−7ΔR₆; the constant and degree-two sectors are shared. Since no degree other than four and six can remain, these two readings determine (1).

## Sign

On the constant-vector complement let xᵢ be the eigenvalues of −D², so xᵢ≥0 and Σxᵢ=n(n−1). All xᵢ equal n precisely for double regularity, equivalently D²=J−nI. For a general regular competitor let S₂=Σ(xᵢ−n)² and S₃=Σ(xᵢ−n)²(xᵢ+2n). Comparing the competitor to a doubly regular tournament gives ΔR₄=S₂ and ΔR₆=−S₃. Both endpoint coefficients of the interpolation (1) are positive whenever S₂>0: the clean one is 7(S₃−5S₂)≥7(2n−5)S₂. This gives strict minimization at every nonzero |ρ|. For example the scaled coefficient pairs (degree four, degree six) for Paley minus carousel are (−59584,−9408) at order seven and (−960960,−409024) at order eleven, checked independently by summing all compatible rooted words in those Cayley tournaments.

## Exact certificate of the fourth-order coefficients

```js

function coeff4(){
 const arr={cycle:[0,0,0,0],path:[0,0,0,0],wedges:[0,0,0,0]};
 const W=[0];
 function inspect(d){
  const E=new Map();
  for(let i=0;i<7;i++){
   const x=W[i],y=W[(i+1)%7];if(x===y)return;
   const k=Math.min(x,y)*8+Math.max(x,y),t=x<y?1:-1;
   if(E.has(k)&&E.get(k)!==t)return;E.set(k,t);
  }
  const K=[...E.keys()],z=2**(7-K.length);
  for(let a=0;a<K.length;a++)for(let b=a+1;b<K.length;b++)for(let c=b+1;c<K.length;c++)for(let e=c+1;e<K.length;e++){
   const G=Array.from({length:d},()=>[]),edges=[K[a],K[b],K[c],K[e]];
   for(const x of edges){const i=x>>3,j=x&7;G[i].push(j);G[j].push(i)}
   const V=G.map((S,i)=>S.length?i:-1).filter(i=>i>=0),k=V.length,seen=new Set();
   const D=V.map(i=>G[i].length).sort((a,b)=>a-b).join("");
   const type=D==="2222"?"cycle":D==="11222"?"path":D==="111122"?"wedges":null;if(!type)continue;
   if(type==="wedges"&&V.some(i=>G[i].length===1&&G[G[i][0]].length===1))continue; // could otherwise be P4 plus lone edge
   let s=1;
   const starts=type==="cycle"?[V[0]]:V.filter(i=>G[i].length===1);
   for(const root of starts)if(!seen.has(root)){
    let p=-1,i=root;
    while(!seen.has(i)){
     seen.add(i);const j=G[i].find(j=>j!==p);if(j===undefined)break;
     s*=E.get(Math.min(i,j)*8+Math.max(i,j))*(i<j?1:-1);
     p=i;i=j;
    }
   }
   if(seen.size!==k)continue;
   arr[type][d-k]+=s*z;
  }
 }
 function go(d){
  if(W.length===7){inspect(d);return;}
  for(let x=0;x<=d;x++){if(x===W.at(-1))continue;W.push(x);go(Math.max(d,x+1));W.pop();}
 }
 go(1);return arr;
}

const a=coeff4(),w={cycle:[28,35,7,0],path:[28,28,7,0],wedges:[21,7,0,0]};
if(JSON.stringify(a)!==JSON.stringify(w))throw Error(JSON.stringify(a));
console.log(a);
```
