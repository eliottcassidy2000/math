# Simultaneous row and column caps: count low-rank half-graph repairs without assuming a staircase

2026-12-12. This addresses the simultaneous-cap gap in the [nonuniform edit law](https://github.com/eliottcassidy2000/math/blob/440d220acc5ac15ee4827587d5679cf52a7223eb/05-knowledge/results/gauss_halfgraph_nonuniform_edit_caps_and_exact_total_rank_cost_20261212.md). Let H(i,j)=1 if i≤j, otherwise 0, on indices 0,…,n−1. An edit changes one entry, possibly to a nonbinary field value. Row i has cap d_i and column j cap e_j.

**First nonmonotone case.** At n=5, take
```
d = (0,4,2,2,1)
e = (1,2,1,2,3).
```
The *only* rank-one repair over any field has support rows {0,2} times all columns, and all its nonzero values are 1. In particular no staircase rank-one repair satisfies these caps. Row 0 is immutable and all ones, so a rank-one candidate's rows must be constant. Its column-0 cap then permits at most one other nonzero row. Row 2 cannot be zero because its original weight is three but its cap is two. This forces the displayed support, which fits both cap lists. Exhausting the support rectangles below proves n=5 is minimal: for n≤4, every achievable rank-one cap profile admits a rank-one rectangle with prefix rows and suffix columns. It suffices to test the original edit-count profile of each rectangle, since relaxing any cap preserves feasibility. Over any field a rank-one support is rectangular, and replacing all its nonzero entries by 1 never costs more against a binary target. The zero matrix is irrelevant when asking for an exact nonzero rank-one repair.

## Exact count at rank one in O(n⁵) arithmetic operations

Over F₂ every nonzero rank-one matrix is a unique rectangle R×C. Fix its final sizes a,b≥1. Scan the pairs of decisions in order row 0, column 0, row 1, column 1, and so on. Retain in the state only the numbers of chosen rows and columns seen so far, denoted r,c. At row i the number of chosen columns j≥i is already determined as b−c. Then:
- Omitting row i costs n−i; including it costs n−i+b−2(b−c).
- Omitting column i costs i+1; including it costs i+1+a−2r', where r' includes the row-i decision.

Mark any transition violating its local cap as unavailable; count paths from (0,0) to (a,b), and sum over a,b. This scans O(n) layers, each with O(n²) states, for O(n²) choices of a,b. Thus it also decides rank≤1 over every field by a separate check for the zero matrix. For an arbitrary rectangular Ferrers matrix with ordered thresholds, use the event order in which each row is declared just before the first column on which its target entry is 1; rows at the same threshold can be declared successively. This is a count of exact supports, not of field-valued rank-one repairs over larger fields.

## Fixed higher rank over a fixed finite field

Fix r and F_q. Factor a proposed repair as U V with row types u_i∈F_q^r and column types v_j∈F_q^r. Guess their two final histograms, and retain their two consumed histograms during the same scan. At row i, its prospective edit count is
```
Σ_v [ seen(v)·1{u_i·v≠0} + (total(v)−seen(v))·1{u_i·v≠1} ].
```
The seen columns are exactly the zero-target side of this row. For column j, the seen rows are its one-target side, so swap zero and one in the analogous formula. This checks each cap without retaining the earlier ordering. Insist that both type supports span F_q^r; this is exactly the condition that U,V and their product have rank r. With q^r types the number of histogram pairs is polynomial in n for fixed q,r, so this gives an exact polynomial-time counting algorithm, not a claim of polynomial time with r or q as unrestricted input. Divide the total factorization count by |GL_r(F_q)|, since any two full-rank factorizations of the same matrix differ by a unique invertible change of the intermediate basis. Feasibility for rank≤r follows by summing exact ranks 0 through r.

The matrix-to-tournament dictionary is literal for marked cross-wing matrices: each altered entry reverses one chosen cross-wing arc, while the scan keeps the flags that distinguish the two wings. Rank-one repair no longer means contracting a contiguous interval of seams. This is a calculation on the half-graph carrier, not a claim that those half-graphs occur in Darby's actual wings.

## Replay

Over F₂, count by the scan and independently by rectangle enumeration, including all cap profiles through n=3 and the edit profile of every rectangle at n=4,5. There are 5,367 profile checks.
```js
function countOne(d,e){
 const n=d.length, L=n+1, key=(r,c)=>r*L+c;
 let ans=0n;
 for(let a=1;a<=n;a++)for(let b=1;b<=n;b++){
   let A=new Map([[0,1n]]);
   for(let i=0;i<n&&A.size;i++){
     const B=new Map();
     for(const [k,z] of A){
       const r=Math.floor(k/L),c=k%L;
       for(let x=0;x<=1;x++){
         if(r+x>a || (x ? n-i+b-2*(b-c) : n-i)>d[i])continue;
         for(let y=0;y<=1;y++){
           if(c+y>b || (y ? i+1+a-2*(r+x) : i+1)>e[i])continue;
           const j=key(r+x,c+y);
           B.set(j,(B.get(j)||0n)+z);
         }
       }
     }
     A=B;
   }
   ans+=A.get(key(a,b))||0n;
 }
 return ans;
}
const assert=v=>{if(!v)throw Error("check failed")};
function rect(n){
 const all=[];
 for(let R=1;R<2**n;R++)for(let C=1;C<2**n;C++){
   const rv=Array(n).fill(0),cv=rv.slice();
   for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(+(i<=j)!==(R>>i&1)*(C>>j&1)){rv[i]++;cv[j]++;}
   all.push({R,C,rv,cv,mon:(R&(R+1))===0&&(C|C-1)===(2**n-1)});
 }
 return all;
}
function find(n){
 const a=rect(n),m=a.filter(x=>x.mon),out=[];
 for(const x of a)if(!m.some(y=>y.rv.every((k,i)=>k<=x.rv[i])&&y.cv.every((k,i)=>k<=x.cv[i])))out.push(x);
 return out;
}
let checked=0;
const fits=(x,d,e)=>x.rv.every((k,i)=>k<=d[i])&&x.cv.every((k,i)=>k<=e[i]);
const word=(k,n)=>Array.from({length:2*n},(_,i)=>Math.floor(k/(n+1)**i)%(n+1));
for(let n=1;n<=5;n++){
  const a=rect(n);
  const profiles=n<=3?Array.from({length:(n+1)**(2*n)},(_,i)=>word(i,n)):a.map(x=>[...x.rv,...x.cv]);
  for(const w of profiles){
    const d=w.slice(0,n),e=w.slice(n),z=a.filter(x=>fits(x,d,e));
    assert(countOne(d,e)===BigInt(z.length));
    if(n<=4&&z.length)assert(z.some(x=>x.mon));
    checked++;
  }
}
const o=rect(5).filter(x=>fits(x,[0,4,2,2,1],[1,2,1,2,3]));
assert(o.length===1&&o[0].R===5&&o[0].C===31);
console.log({checked});
```
