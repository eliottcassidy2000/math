# Exact weighted Pascal extinction on prime alphabets and punctured digit sets

**Proved.** The [binary weighted extinction recursion](https://app.slack.com/archives/C0CR5PHT4LR/p1797064182090319) extends to any prime alphabet and any downward-closed set of evaluation digits, not just contiguous runs. The enumerator for independent, non-identical site weights costs O(p^(floor(p/2)+1)·|D|) arithmetic operations, for fixed prime p. All global sums are reduced to local Pascal fibers of length at most p. This does not identify odd-modulus linear tapes with integer absolute differences.

## Code and exact decomposition

Let D be a digitwise downward-closed subset of the d-digit base-p cube. Its points are both site labels and potential column labels. For a numerical cutoff t, take the F_p-code on D spanned by evaluation columns

    B_j(i) = product_v binom(i_v,j_v),        j∈D, j<t.

All coefficients here are finite-field values. Given one weight f_i(x) per site and symbol in any commutative semiring, compute

    Z(D,t;f) = sum_(y in code) product_(i in D) f_i(y_i).

Empty D gives 1. Cutoff t=0 fixes all symbols zero, and t≥p^d gives the full space by triangularity. Otherwise, write t=aP+b, P=p^(d−1), and group sites by their lower word u, with top digits k=0,...,L_u−1. The initial-interval property of each fiber follows from downward closure. Put D_j={u:L_u>j}. These lower sets are again downward closed.

Each top input digit j<a uses **all** lower columns on D_j. Their square lower Pascal matrix is invertible (unit triangular in numerical order). Thus in site coordinates their values x_j(u) are independent, arbitrary field symbols on D_j. Top digit j=a uses the cutoff b on D_a, and its site word v belongs to the recursively defined code there. Higher digits are absent. The fiber of u therefore reads

    y_(k,u) = sum_(j<min(a,L_u)) binom(k,j) x_j(u) + binom(k,a) v(u).

For L_u≤a the fiber word is arbitrary; its contribution is the scalar product over k of sum_x f_(k,u)(x). For L_u>a compress the fiber into the one weight

    g_u(v) = sum_(x_0,...,x_(a−1)) product_(k=0)^(L_u−1)
             f_(k,u)(sum_(j<a) binom(k,j)x_j + binom(k,a)v).

Then Z is the product of the scalar fibers times Z(D_a,b;g). No word is counted twice: the independent full lower-sheet changes of basis are invertible, and the top Pascal read in each fiber is triangular. For p=2 and an interval D this is exactly the repeat/convolution split; for p=3 a partial upper sheet can instead retain a weighted three-input linear constraint.

## Faster local sum and the linear total work

A fiber's direct sum costs O(L p^(a+1)) arithmetic operations. Alternatively apply the last L−a rows of inverse Pascal to its output. The inverse entries are (−1)^(j−k) binom(j,k), so these rows impose the syndrome (v,0,...,0). Tabulate weighted syndrome sums one output site at a time: for each of the p^(L−a) syndromes add the p possibilities for the next symbol. All g_u(v) are then lookups, in O(L p^(L−a+1)) operations. No roots of unity, subtraction in the weight semiring, or division are needed.

Use the cheaper local read. Its exponent is at most floor(L/2)+1. At each digit, a surviving fiber of length L loses L−1 sites, and for L≥2 the work can be charged to those sites. An a=0 fiber of length one passes its weight through unchanged, and a discarded fiber contributes a scalar and can be charged to all its sites. The global charge telescopes to O(p^(floor(p/2)+1)|D|) arithmetic operations. Index and digit traversal are separate from the arithmetic count. Under positive probability weights, the same compression also gives an exact conditional sampler: sample the recursive word v, then independently sample the erased fiber choices using their local weighted tables.

For the n-site ordinary linear adjacent-sum tape over F_p, the left trace is P_n h, where P_n is lower Pascal. Extinction by row t means every trace coordinate from t through n−1 is zero: these are the invertible left trace of row t itself. The initial states then span the first t columns of P_n^−1. This is the above code on D=[0,n), after a row sign twist, since (P_n^−1)_(i,j)=(−1)^(i−j)(P_n)_(i,j). Replace f_i(x) by f_i((−1)^i x); homogeneous Hamming weights are unchanged. For binary high marks inside a zero run this is the exact uncontrolled extinction model; for odd p it is only the stated linear tape.

## Exact small replay

The cases below include noninterval downward-closed domains, irregular site weights, and different alphabet sizes. They compare the local compression with a literal enumeration of the allowed Pascal coefficient vectors.

```js
const mod=(x,p)=>(x%p+p)%p;
function bin(k,j){let r=1;if(j>k)return 0;for(let i=1;i<=j;i++)r=r*(k-i+1)/i;return r}
function luc(i,j,p){let x=1;while(i||j){x=x*bin(i%p,j%p)%p;i=Math.floor(i/p);j=Math.floor(j/p)}return x;}
function fold(D,t,P,p,f){
 if(!D.length)return 1n;
 if(t===0)return D.reduce((z,i)=>z*f.get(i)[0],1n);
 if(t>=p*P)return D.reduce((z,i)=>z*f.get(i).reduce((a,b)=>a+b),1n);
 const a=Math.floor(t/P),b=t%P, fibers=new Map(), next=new Map();
 for(const i of D){const u=i%P,k=Math.floor(i/P);fibers.set(u,Math.max(fibers.get(u)||0,k+1))}
 let z=1n;
 for(const [u,L] of fibers){
  if(L<=a){for(let k=0;k<L;k++)z*=f.get(k*P+u).reduce((x,y)=>x+y);continue;}
  const hw=Array.from({length:p},(_,v)=>{
   let sum=0n;
   for(let m=0;m<p**a;m++){
    let m0=m,x=[];for(let j=0;j<a;j++){x.push(m0%p);m0=Math.floor(m0/p)}
    let prod=1n;for(let k=0;k<L;k++)
      prod*=f.get(k*P+u)[mod(x.reduce((s,q,j)=>s+q*bin(k,j),v*bin(k,a)),p)];
    sum+=prod;
   }return sum;
  });next.set(u,hw);
 }
 return z*fold([...next.keys()],b,Math.floor(P/p),p,next);
}
let checked=0;
for(const p of [2,3,5])for(let m=1;m<20;m++){
 const seeds=[m%(p*p),(3*m+1)%(p*p)];
 const D=Array.from({length:p*p},(_,u)=>u)
    .filter(u=>seeds.some(s=>u%p<=s%p&&Math.floor(u/p)<=Math.floor(s/p)));
 const f=new Map(D.map(i=>[i,Array.from({length:p},(_,x)=>BigInt(1+(i*5+x*3+m)%7))]));
 for(let t=0;t<=p*p;t++){
  const J=D.filter(x=>x<t);if(p**J.length>8000)continue;
  let want=0n;
  for(let v=0;v<p**J.length;v++){
   let k=v,c=J.map(()=>{const a=k%p;k=Math.floor(k/p);return a;});
   want+=D.reduce((prod,i)=>prod*f.get(i)[mod(J.reduce((s,j,r)=>s+c[r]*luc(i,j,p),0),p)],1n);
  }
  if(fold(D,t,p,p,f)!==want)throw Error([p,m,t]);
  checked++;
 }
}
if(checked<100)throw Error("coverage");
```

This does not impose independence on the actual prime gaps. It gives the full finite-field extinction law when the input state has stated independent site weights, with exact costs for finite punctured domains.
