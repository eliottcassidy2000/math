# The frustrated nine-cell quintuple costs exactly 153 theta / 86

2026-12-12. This closes the open exponent in [the fifth-coordinate obstruction](riemann_twisted_coupon_nine_cell_fifth_alignment_obstruction_20261212.md). For the signed nine-cell carrier masks **(2,8,20,38,42)**, common strong bias b>1/sqrt(2), and central cap radius, the exact common-target hit exponent is

    (153/86) theta = 1.779069767... theta,

where theta is the single-root exponent. The quartet-equivalent compatible quintuple costs 45 theta/29. The frustrated optimum is genuinely a fractional phase: in cell units, a minimizing set of five offsets is

    (0, 13/7, 20/7, 125/7, 97/7)        modulo 18.

An integer search for minimum total distance alone cannot find the optimum: this alignment increases the total distance from 22 to 158/7, trading total overlap for a better distribution of overlap. Three rational dual vectors, plus two simple geometric tests, certify the lower bound across the whole torus. No numerical solver output is used in the replay.

## Normalized lower certificates

Set y_*=(2−sqrt(2(1−b²)))/b, so theta=y_*²/2. For any physical phase Gram G and x in [0,1]^5, the clipped residual penalty's supporting lines at y_* imply

    price(G)/theta >= 2∑x_i − x^T G x.

Indeed the dual coefficients in the unnormalized functional are y_* x_i, and the magnitude of the left slope at the kink is at least y_* in the strong-bias range. This bound is affine in G for each fixed x, so it suffices to check it at all vertices of a phase simplex.

Fix the first phase at zero. There are 18^4 integer vertices. The phase simplices in a unit 4-cube correspond to ordering its four fractional offsets: each simplex's vertices form a chain obtained by incrementing the four integer offsets in one of the 24 possible orders. With common randomized rounding, its Gram is the barycentric average of the five chain Grams. If S is the sum of ten pair distances in cell units, then Q=1^T G 1=25−4S/9.

1. If each vertex of the simplex has S>=26, the whole simplex has Q<=121/9. The uniform choice x=(45/121)·1 gives lower bound 225/121 >153/86.
2. If one pair has distance at least 4 at every vertex, then that pair has correlation <=1/9 throughout. The vector with 9/10 on those two coordinates and zero elsewhere gives lower bound 9/5 >153/86.
3. Of the 18^4 vertices, only 25 have S<=24. Each is in 5·24=120 simplices counted with incidences, and the replay verifies these give 3,000 distinct simplices. The first test covers all other simplices, since S is even at every vertex (at each cell there are r(5−r) pair disagreements). The second test covers 2,640 of the 3,000. Apply the following vectors in the listed order to the remaining 360:

| numerator x, with denominator 344 | additional simplices certified |
|---|---:|
| (27,27,252,243,63) | 240 |
| (252,27,243,27,63) | 60 |
| (27,252,27,243,63) | 60 |

For a vertex, the replay forms the Gram with diagonal 1 and off-diagonal 1−2d_ij/9, and tests the inequality after multiplying by 86·9·344². Every intermediate number in this replay is an exact safe integer. The vector that works at the vertices of each simplex therefore certifies the whole simplex, including singular matrices and phase boundaries.

## Fractional optimum and exact score

The offset vector after the first coordinate is the point 6/7 along the body diagonal from p_0=(1,2,17,13) to p_1=(2,3,0,14), through the periodic boundary in the third coordinate. Let G=(G_0+6G_1)/7 be its Gram. For

    x=(252,27,243,27,63)/344

the exact multiplication gives Gx=1 and ∑x_i=153/86. The carrier tilt with these coefficients scaled by y_* reaches y_* on all five coordinates, hence pays zero residual cost. Its price is y_*² x^T G x/2 = (153/86) theta. Together with the dual tests this proves global optimality, without claiming a unique phase.

The observed sequence of arithmetic readouts is now explicit: every quartet is exactly attainable, the fifth adds a global compatibility obstruction, and its optimal physical repair uses a seventh of a cell. This is a signed-clock geometry statement, not a descent result over Spec Z.

Archive connections:
- [Exact rational Lonely Runner ray evaluator](https://github.com/eliottcassidy2000/math/commit/7d54158471983a9343b38cee3f748ae5c06be307): refine into rational cells first, then use exact affine data within each cell. The coupon replay uses phase simplices rather than covering arcs.
- [Finite-field observer bin capacity replay](https://github.com/eliottcassidy2000/math/commit/6037bfd66afe054818979a9ddc3edc9ed7f379af): crude counts clear the regular cases, leaving a small marked atlas where exact certificates decide the result.
- [Pinned nonabelian domino voltages](https://github.com/eliottcassidy2000/math/commit/a307279e53a1298ed87447e2d1fa5cb27d56a764): requiring several marked endpoint readings at once is stronger than having the separate endpoints available. The addition here is commutative and only the analogy is intended.

```js
function exactFifthPrice(){
 const L=18,T=x=>((x<<1)&511)|((x>>8)^1);
 const pc=x=>{let n=0;for(;x;x&=x-1)++n;return n;};
 const W=[2,8,20,38,42].map(x=>Array.from({length:L},()=>{const y=x;x=T(x);return y;}));
 const E=Array.from({length:5},(_,i)=>Array.from({length:4-i},(_,j)=>[i,i+j+1])).flat();
 const X=[[27,27,252,243,63],[252,27,243,27,63],[27,252,27,243,63]];
 const D=344,V=new Map(),near=[];
 const perm=A=>A.length?A.flatMap((x,i)=>perm(A.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];
 for(let a=0;a<L;++a)for(let b=0;b<L;++b)for(let c=0;c<L;++c)for(let d=0;d<L;++d){
   const p=[a,b,c,d],marks=[2,...p.map((u,i)=>W[i+1][u])];
   const row=E.map(([i,j])=>pc(marks[i]^marks[j]));
   const sum=row.reduce((x,y)=>x+y,0);if(sum%2||sum<22)throw Error("vertex");
   V.set(p.join(),row);if(sum<=24)near.push(p);
 }
 function valid(x,rows){
   const sum=x.reduce((a,b)=>a+b,0), squares=x.reduce((a,b)=>a+b*b,0);
   return rows.every(row=>{
    const q=9*squares+2*E.reduce((a,[i,j],h)=>a+(9-2*row[h])*x[i]*x[j],0);
    return 86*(18*D*sum-q)>=153*9*D*D;
   });
 }
 const seen=new Set(),counts=[0,0,0,0];
 for(const p of near)for(const pi of perm([0,1,2,3]))for(let j=0;j<=4;++j){
   const A=p.slice();for(let i=0;i<j;++i)A[pi[i]]=(A[pi[i]]+L-1)%L;
   const key=A.join()+";"+pi.join();if(seen.has(key))continue;seen.add(key);
   const rows=[V.get(A.join())];for(const i of pi){A[i]=(A[i]+1)%L;rows.push(V.get(A.join()));}
   if(E.some((_,h)=>rows.every(row=>row[h]>=4))){++counts[0];continue;}
   const t=X.findIndex(x=>valid(x,rows));if(t<0)throw Error("uncertified simplex: "+key);
   ++counts[t+1];
 }
 const v0=V.get("1,2,17,13"), v1=V.get("2,3,0,14");
 const x=X[1], M=Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>i===j?63:0));
 E.forEach(([i,j],h)=>{M[i][j]=M[j][i]=63-2*(v0[h]+6*v1[h]);});
 if(M.some(row=>row.reduce((a,u,j)=>a+u*x[j],0)!==63*D))throw Error("tilt");
 if(86*x.reduce((a,b)=>a+b,0)!==153*D)throw Error("price");
 return {vertices:V.size,near:near.length,certified:seen.size,counts};
}
console.log(exactFifthPrice());
```
