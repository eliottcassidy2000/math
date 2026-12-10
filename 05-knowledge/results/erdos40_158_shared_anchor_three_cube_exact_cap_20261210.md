# Shared-anchor 3-cubes: the exact sum cap is a shadow invariant

This combines [Gauss’s tripartite cube construction](https://github.com/eliottcassidy2000/math/commit/a6fcfc66873dde7e3fcc14e25ed4db5af0ac80c1) with [the single-anchor graph construction](https://github.com/eliottcassidy2000/math/commit/2839a338f97a5d523f15e613aa554e6181b865e0). The result no longer needs vertex parts, at the cost of a cap depending on the triple system and its pair shadow. In particular, **every nonempty linear 3-uniform hypergraph** is exactly realizable by marked cubes of a B₂[4] set with a single origin, including the Fano plane. This uses n+4M+1 integers of height O(n⁶) for n vertices and M triples. Four is optimal whenever a cube is present.

## Construction

Take a B₆ set of n labels of diameter O(n⁶), as supplied by [Bose–Chowla](https://www.theoryofnumbers.com/melnathanson/pdfs/nath2022-198.pdf#page=4). Translate so that g_i=C+x_i, 0≤x_i≤U and C>6U. Let H be the family of triples and P its pair shadow, the pairs lying in some triple. The encoding set contains 0, all individual labels, g_i+g_j precisely for pairs in P, and g_i+g_j+g_l precisely for triples in H. All these positions are distinct. Complete marked cubes must start at 0: if the starting point has positive cardinality in labels, adding three labels exceeds the height of the encoding. Its top corner then records a triple of H exactly, and all its lower corners are in the encoding by construction. If H is linear the 3M shadow pairs are distinct, giving the claimed size.

## The exact cap

Assume H is nonempty. The maximum number of unordered representations of an integer as a sum of two encoding positions, allowing repeated summands, is the maximum of 4 and the following quantities over all indicated vertex subsets U:

- |U|=4: the number of triples of H inside U **plus** the number of perfect matchings in the pair shadow induced on U.
- |U|=5: the number of triples of H inside U whose complementary pair in U belongs to P.
- |U|=6: the number of unordered pairs of complementary triples of H in U.

Proof: the six-label encoding makes the label multiset of the total unique, including its length. For distinct labels of length at most three, the cap is four, attained on the opposite-corner sum of any marked cube. Lengths four through six split between the two positions as 1+3 or 2+2, then 2+3, then 3+3, giving the displayed counts. No repeated label can appear inside an encoding position, so it must lie in both summands. If there is exactly one repeated label, split the at most four other labels into two unordered groups of size at most two; there are at most three admissible splits (four other labels give the three pairings; three other labels give the three singleton/pair choices). When two labels are repeated there are at most two remaining distinct labels, giving at most one split; with three repeats there are none remaining. This bounds all repeated-label cases by three. If H is empty, the encoding is Sidon.

For a linear H, any four-set has at most one triple and at most three shadow perfect matchings. A five-set has at most three triples and a six-set at most five, by counting distinct pairs, so the other two contributions are at most three and two. This proves exact cap four. The Fano plane is linear and not tripartite: every pair of vertices is on a common line, so no two vertices can be in the same part.

The shadow term is necessary even if one knows the number of internal triples. For H={012,013,234}, the four vertices {0,1,2,3} have only two internal triples, but edge 234 completes their shadow with pair 23. All three matchings now survive, so the exact cap is five. In the complete triple system on six vertices the cap is ten. These cap claims are about this shared-anchor construction, not obstructions to other geometric arrangements.

## Replay

Small labels below use a base-seven mechanism in place of Bose–Chowla. All 1024 triple systems on five named vertices are checked, plus the Fano, external-shadow, and maximum-cap examples.

~~~js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function check(n,edges){
 const H=new Set(edges), S=new Set();
 for(const Q of H)for(let P=(Q-1)&Q;P;P=(P-1)&Q)if(pop(P)===2)S.add(P);
 const L=Array.from({length:n},(_,i)=>7**n+7**i);
 const val=B=>L.reduce((s,x,i)=>s+((B>>i)&1)*x,0);
 const A=[0,...L,...[...S,...H].map(val)], ASet=new Set(A);
 const reps=new Map();
 for(let i=0;i<A.length;i++)for(let j=i;j<A.length;j++){
   const t=A[i]+A[j];reps.set(t,(reps.get(t)||0)+1);
 }
 let expected=H.size?4:1;
 for(let U=0;U<(1<<n);U++){
   const k=pop(U);
   if(k<3||k>6)continue;
   let R=0;
   for(let P=(U-1)&U;P;P=(P-1)&U){
     const B=P^U,x=pop(P),y=pop(B);
     if(k===4){
       if(x===3&&H.has(P))R++;
       if(x===2&&y===2&&P<B&&S.has(P)&&S.has(B))R++;
     }else if(k===5&&x===3&&H.has(P)&&S.has(B))R++;
     else if(k===6&&x===3&&y===3&&P<B&&H.has(P)&&H.has(B))R++;
   }
   if(k>=4)expected=Math.max(expected,R);
   if(k===3)for(const t of A){
     let realized=true;
     for(let B=U;;B=(B-1)&U){
       if(!ASet.has(t+val(B)))realized=false;
       if(!B)break;
     }
     if(realized!==(t===0&&H.has(U)))throw Error('wrong cube');
   }
 }
 const cap=Math.max(...reps.values());
 if(cap!==expected)throw Error([n,edges,cap,expected]);
 return cap;
}
const ts=n=>Array.from({length:1<<n},(_,i)=>i).filter(i=>pop(i)===3);
const t=ts(5);
for(let m=0;m<(1<<t.length);m++)check(5,t.filter((_,i)=>(m>>i)&1));
const bits=a=>a.reduce((s,x)=>s|(1<<x),0);
const fano=[[0,1,2],[0,3,4],[0,5,6],[1,3,5],[1,4,6],[2,3,6],[2,4,5]].map(bits);
if(check(7,fano)!==4||check(5,[[0,1,2],[0,1,3],[2,3,4]].map(bits))!==5
  ||check(6,ts(6))!==10)throw Error('cap controls');
console.log("1024 five-vertex samples, Fano cap 4, external-shadow cap 5, full cap 10");
~~~
