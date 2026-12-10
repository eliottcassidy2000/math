# Partial dyadic overlap creates an order-four phase and breaks affine redundancy

**Result.** Over Q(i), sharing the dyadic square at exactly two cells lifts the Klein four-cell table's common C2 phase to C4. On the affine plane of order four, the unmarked fifth direction is redundant after four. It becomes nonredundant for a two-cell overlap exactly when the two cells lie on one line of that fifth direction: the common module falls from C4^7 to C4^5 × C2^2 when the fifth direction is imposed. For a two-cell overlap in different fifth-direction lines, both modules are C4^5 × C2^2.

This combines [Gauss's layered overlap](https://github.com/eliottcassidy2000/math/commit/b18c646f42ef6c04bf2d14e9df55a8faaaffe684), [Shannon's common-character meet](https://github.com/eliottcassidy2000/math/commit/963f49818bf7a84e3ff729b8feb883d1af2a0ca8), and [Euler's affine example](https://app.slack.com/archives/C0CR5PHT4LR/p1796922275511599). The contrast with [sharing the same modulus everywhere](https://github.com/eliottcassidy2000/math/commit/0b2c2616a9b85d08f727b445d5aa8a910af706f5) is that partial overlap can *increase* the order of a common character.

## Calculation valid for any collection of partitions

Take one conductor and level per cell, with all diagonal readings common to the views. Work over the field made by the ordinary level fields and these diagonals. Choose mutually disjoint odd level primes, large enough to distinguish all units, and include the additional factor (1+i)^2 precisely in the levels of cells in a subset S. Choose distinct admissible split conductors, away from the level supports, as in the original graph realization. Each level still sees Z/4, but the phases v_s for s in S agree modulo two. The diagonal comparisons fix the conductor phases in terms of their level phases. Thus a view for a partition P reads differences of level phases within each block of P, using a connected bipartite readout in each block and the common diagonal. These fields and their common characters are relative to the indicated common diagonal field; no identification of base fields across choices of S is asserted.

Put R=Z/4 and let D be the span of 2(e_s−e_t) with s,t in S. Equivalently, D is all even vectors supported on S with coordinate sum zero. The ambient character module is the total-sum-zero part of R^cells modulo D, which incorporates the simultaneous global unit and the imposed overlaps. The character span of one view is (W_P+D)/D, where W_P is defined by integral mod-4 vanishing of the block sums. Indeed, spanning tree differences generate the zero-sum vectors on each block.

Represent the common characters by vectors x with total sum zero modulo four. For every partition require the block sum to vanish modulo four on every block disjoint from S, and modulo two on every block touching S. These conditions are necessary and sufficient: on the touched blocks the even residues have total sum zero, so one may place their negatives at one chosen marked cell per touched block. This gives a correction in D, separately for each view. Finally quotient by D. In particular the quotient is taken **after** finding the joint solution set, not by intersecting separate digit ranks.

For exact invariant factors, let k be the base-two logarithm of the size after quotienting by D. Let j be its counterpart with the further parity constraints x_i=0 mod 2 for i outside S. These are exactly the 2-torsion conditions: 2x lies in D iff those coordinates are even, since the total sum of x is already zero. The group is C4^(k−j) × C2^(2j−k).

## Four cells: explicit generator

Take the three pair partitions of four cells. With no mark or a singleton the common vectors are (0,0,0,0) and (2,2,2,2). With S={0,1}, the only completely unmarked pair is {2,3}; the other constraints force all coordinates to have the same parity, and x_2+x_3 must be zero modulo four. The vector (1,3,1,3) has double (2,2,2,2) not in D. There are eight valid vectors and two elements of D, so this character generates C4. The other two-cell choices are relabelings. Three marks give C4 and four marks return to C2.

## Sixteen cells: pair classification

Take the four finite slopes in F4², followed by the vertical direction. Among the 120 unordered pairs of marks, there are 24 same-vertical-line pairs and 96 others. The exact replay below computes the stated groups, using unit pivots mod 4 followed by binary elimination on the even residual. As a check, without marks it reproduces Euler's C4^5 × C2^2 before and after the fifth direction. Here is why this is a geometric two-case test rather than 120 different phenomena: translation and invertible affine maps preserving the vertical direction act transitively separately on each kind of pair and preserve the set of the other directions.

~~~js
function rank4(M,n){
const A=M.map(row=>row.slice());let r=0;
for(let j=0;j<n;j++){let i=r;while(i<A.length&&A[i][j]%2===0)i++;if(i===A.length)continue;[A[i],A[r]]=[A[r],A[i]];const inv=A[r][j];A[r]=A[r].map(v=>v*inv%4);
for(let h=r+1;h<A.length;h++){const t=A[h][j];if(t) A[h]=A[h].map((v,k)=>(v+16-t*A[r][k])%4);}r++;}
const B=A.slice(r).map(row=>row.map(v=>v/2));let s=0;for(let j=0;j<n;j++){let i=s;while(i<B.length&&!B[i][j])i++;if(i===B.length)continue;[B[i],B[s]]=[B[s],B[i]];for(let h=s+1;h<B.length;h++)if(B[h][j])B[h]=B[h].map((v,k)=>v^B[s][k]);s++;}return 2*n-2*r-s;}
function test(P,S){const n=P[0].flat().length, a=P.flatMap(p=>p.map(L=>Array.from({length:n},(_,i)=>L.includes(i)?(L.some(j=>S.includes(j))?2:1):0)));a.push(Array(n).fill(1));const d=Math.max(S.length-1,0),k=rank4(a,n)-d;
const j=rank4(a.concat(Array.from({length:n},(_,i)=>i).filter(i=>!S.includes(i)).map(i=>Array.from({length:n},(_,j)=>i===j?2:0))),n)-d;
return [k-j,2*j-k];}
const P=[[[0,1],[2,3]],[[0,2],[1,3]],[[0,3],[1,2]]];
const mul=(a,b)=>((b&1)?a:0)^((b&2)?((a<<1)^(a&2?7:0)):0);
const Q=Array.from({length:5},(_,d)=>Array.from({length:4},(_,b)=>Array.from({length:4},(_,x)=>d===4?4*b+x:4*x+(mul(d,x)^b))));

const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
for(let m=0;m<16;m++){
  const S=[0,1,2,3].filter(j=>m>>j&1);
  if(!eq(test(P,S),S.length===2||S.length===3?[1,0]:[0,1]))throw m;
}
if(!eq(test(Q.slice(0,4),[]),[5,2])||!eq(test(Q,[]),[5,2]))throw "unmarked";
let same=0,different=0;
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++){
 const S=[i,j], on=(i>>2)===(j>>2);
 if(!eq(test(Q.slice(0,4),S),on?[7,0]:[5,2])||!eq(test(Q,S),[5,2]))throw S;
 if(on)same++;else different++;
}
if(same!==24||different!==96)throw [same,different];
~~~
