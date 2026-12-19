# Exact frozen-carrier widths for any run count, with a minimizer count

The [power-of-two run theorem](https://github.com/eliottcassidy2000/math/blob/main/research/wolfram-power-of-two-run-width-exact.md) gives a closed width formula in the frozen Rule 210 lane. The entire arbitrary-run problem also has an exact solution: **a single dyadic fold computes the weight enumerator for every length and inverse depth**, without enumerating polynomials. It recovers the shortest width for every feasible run count and also counts the normalized minimizers. The same applies by reflection to Rule 154. No result is implied for words outside the carrier or the Rule 30 center.

## The two folds

For n coefficient positions, sum over F∈F₂[X] of degree <n divisible by (1+X)^d. Give position i a weight a_i if its coefficient is zero and b_i if it is one; multiply across positions and sum over F. Write this enumerator as E(n,d;w), where w lists the pairs (a_i,b_i). The ordinary weight enumerator uses (1,Y), and arbitrary pairs can preserve named forbidden positions or several kinds of marks.

For d=0 take the product of a_i+b_i; for d≥n only the zero polynomial survives. Otherwise take the largest dyadic T strictly below n, split F=A+X^T B and use X^T=1+(1+X)^T.

* **d<T:** divisibility is equivalent to divisibility of C=A+B by (1+X)^d. Fold each existing pair of coefficient sites i,i+T into one pair of weights
  `(a_i a_(i+T)+b_i b_(i+T), a_i b_(i+T)+b_i a_(i+T))`
  for C_i=0,1 respectively. Unpaired sites keep their weights. Recurse at length T and the same depth.
* **d≥T:** the degree-<T polynomial A+B must vanish, so A=B. Each paired site has folded weights
  `(a_i a_(i+T), b_i b_(i+T))`.
  Unpaired low sites must be zero, contributing the product of their a_i. Recurse at length n−T and depth d−T.

Every original coefficient assignment is counted exactly once in the local pair weights, so the proof works with ordinary counting polynomials, Boolean possible-weight sets, or multivariate marked weights. The recursion has just one branch and uses O(n) semiring arithmetic operations. With Boolean weights truncated at the requested run count, it is a practical exact width test. For a positive even run count m and d>0, a search interval is supplied by the m spaced sites 0,L,…,(m−1)L with L a dyadic ≥d; they are divisible by 1+X^L. Odd positive counts cannot occur at positive depth. Binary search on n then gives the first supported length, and the carrier span is 1+2(n−1). A nonzero polynomial at the shortest length has both extreme coefficients present (otherwise deleting a leading zero or translating the support shortens it).

One immediate formula beyond specific run families: at inverse depth T and even m≤2T, the least degree is T+m/2−1. Indeed below 2T the halves must agree; the shortest half occupies exactly m/2 sites contiguously. There is one normalized minimizing polynomial. Above depth T, the same branch is available below 2T precisely when the half problem at depth d−T fits, and can disappear even though a solution exists at a larger degree.

## Examples outside the power-of-two count

Each entry is (shortest physical span, number of minimizing polynomials).

| Depth | 6 runs | 10 runs | 12 runs | 14 runs |
|---:|---:|---:|---:|---:|
| 8 | (21,1) | (25,1) | (27,1) | (29,1) |
| 9 | (33,21) | (33,35) | (27,1) | (33,7) |
| 10 | (33,9) | (33,19) | (29,3) | (33,3) |
| 11 | (33,3) | (33,11) | (29,1) | (33,1) |
| 12 | (33,3) | (33,3) | (29,1) | (33,1) |
| 13 | (37,1) | (33,3) | (35,1) | (41,12) |
| 14 | (37,1) | (33,1) | (37,2) | (41,4) |
| 15 | (37,1) | (41,1) | (43,1) | (45,1) |
| 16 | (37,1) | (41,1) | (43,1) | (45,1) |

The replay also exhausts every polynomial of length up to ten against the enumerator, independently using repeated division by 1+X.

~~~js

function weights(n,d,m){
 const cap=(1n<<BigInt(m+1))-1n;
 function mult(a,b){let p=0n;for(let i=0;b;b>>=1n,i++)if(b&1n)p|=a<<BigInt(i);return p&cap;}
 function fold(v,k){
  const n=v.length;
  if(k>=n)return v.reduce((s,[a,b])=>mult(s,a),1n);
  if(!k)return v.reduce((s,[a,b])=>mult(s,a|b),1n);
  let h=1;while(2*h<n)h*=2;
  if(k>=h){
   const a=v.slice(n-h,h).reduce((s,[a,b])=>mult(s,a),1n);
   return mult(a,fold(v.slice(0,n-h).map(([a,b],i)=>[mult(a,v[i+h][0]),mult(b,v[i+h][1])]),k-h));
  }
  const w=v.slice(0,h).map(([a,b],i)=>{
   if(i+h>=n)return[a,b];
   const [u,z]=v[i+h];return[mult(a,u)|mult(b,z),mult(a,z)|mult(b,u)];
  });
  return fold(w,k);
 }
 return fold(Array.from({length:n},()=>[1n,2n]),d);
}
function minDegree(m,d){
 if(d&&m%2)return Infinity;
 if(!d)return m-1;
 let L=1;while(L<d)L*=2;let low=0,high=(m-1)*L+1;
 while(high-low>1){const n=(high+low)>>1;if(weights(n,d,m)>>BigInt(m)&1n)high=n;else low=n;}
 return high-1;
}
function enumerator(n,d,m=n){
 const unit=(w=0)=>Array.from({length:m+1},(_,i)=>i===w?1n:0n);
 const plus=(a,b)=>a.map((x,i)=>x+b[i]);
 function mult(a,b){const q=Array(m+1).fill(0n);for(let i=0;i<=m;i++)if(a[i])for(let j=0;j+i<=m;j++)if(b[j])q[i+j]+=a[i]*b[j];return q;}
 function F(w,d){
  const n=w.length;
  if(d>=n)return w.reduce((s,[a,b])=>mult(s,a),unit());
  if(!d)return w.reduce((s,[a,b])=>mult(s,plus(a,b)),unit());
  let T=1;while(T*2<n)T*=2;
  if(d>=T){
   const z=w.slice(n-T,T).reduce((s,[a,b])=>mult(s,a),unit());
   return mult(z,F(w.slice(0,n-T).map(([a,b],i)=>[mult(a,w[T+i][0]),mult(b,w[T+i][1])]),d-T));
  }
  return F(w.slice(0,T).map(([a,b],i)=>{
   if(i+T>=n)return[a,b];const [x,y]=w[i+T];
   return [plus(mult(a,x),mult(b,y)),plus(mult(a,y),mult(b,x))];
  }),d);
 }
 return F(Array.from({length:n},()=>[unit(),unit(1)]),d);
}
const pc=x=>x.toString(2).replace(/0/g,"").length;
function v(p){
 if(!p)return Infinity;
 let h=0;
 while(pc(p)%2===0){
  let q=0,z=0;
  for(let k=0;k<31-Math.clz32(p);k++){z^=p>>k&1;q|=z<<k;}
  p=q;h++;
 }
 return h;
}
for(let n=1;n<=10;n++){
 let C=Array.from({length:n+1},()=>Array(n+1).fill(0n));
 for(let p=0;p<1<<n;p++)for(let d=0;d<=Math.min(v(p),n);d++)C[d][pc(p)]++;
 for(let d=0;d<=n;d++)if(String(enumerator(n,d))!==String(C[d]))throw Error("brute "+[n,d]);
}

for(const m of [6,10,12,14])console.log(m,[8,9,10,11,12,13,14,15,16].map(d=>{
 const s=minDegree(m,d);return [d,2*s+1,String(enumerator(s+1,d,m)[m])];
}));
~~~

Archive links: [the submask panel](https://github.com/eliottcassidy2000/math/blob/05a3f4ce74358558a1f06d19161e09db1a04e1b5/research/euler-rule30-wing-pascal-panel-exact-overlap.md) makes the XOR fold physical; [the guarded Fibonacci/Ferrers code](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) distinguishes local multiplicity from a plain Boolean coordinate; [the sparse matrix comparison atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) preserves named observations through a smaller register. The present fold gives exact weighted counts for this independent frozen lane.
