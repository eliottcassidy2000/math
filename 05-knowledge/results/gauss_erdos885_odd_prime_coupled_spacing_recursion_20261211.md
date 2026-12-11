# Exact coupled odd-prime spacing for local square rectangles

The [seminar's zero-price square-rectangle test](https://app.slack.com/archives/C0CR5PHT4LR/p1797012791558579) extends to an exact positive-price recursion. For an odd prime p, let F_p(r,s) be the minimum v_p(V_X V_Y) among x_1,...,x_r and y_1,...,y_s in Z_p, distinct on each axis, such that all x_i+y_j are squares (zero included). This is also the minimum with y_j required individually to be squares, and a row anchored at zero: subtract any x_i from the x-axis and add it to the y-axis. This assertion is local, not a construction of integer square grids.

## The matching recursion

Put L_p(k)=Σ_(j=0)^(k−1) v_p(j!) and U_p(k)=binom(k,2)+L_p(k). For k free nodes the exact Vandermonde minimum is L_p(k); inside one prescribed residue class it is U_p(k). For the first fact, pairs congruent mod p^h contribute one unit each at level h: convexity minimizes the number with balanced occupancy, and 0,...,k−1 realizes those occupancies at every depth. The product of consecutive differences is ∏_(j<k)j!, giving the formula. The second fact is the first after factoring out p.

Choose nonempty occupied residue sets A,B with A+B contained in the square classes including zero. Assign positive multiplicities r_a and s_b summing to r,s. Then:

* An unmatched row class a (−a not in B) contributes U_p(r_a), and an unmatched column b contributes U_p(s_b).
* A matched pair (a,b) with a+b=0 contributes

      2 binom(r_a,2)+2 binom(s_b,2)+F_p(r_a,s_b).

Minimize the sum of these costs over the finite top-level choices. The case F_p(1,1)=0 is immediate. A matched block repeating the entire type (r,s) can be omitted: it adds the positive cost 2binom(r,2)+2binom(s,2) to that very same problem (except at the base case). Every other child has strictly smaller r+s. There is always a finite candidate with both axes in one nonzero-sum pair of classes. Thus this defines every value, with no free valuation cutoff.

Proof of the matched rule: all sums in the matched block are divisible by p and are squares, hence divisible by p². Taking differences across either axis inside the block shows all row nodes agree mod p², and all column nodes agree with their common negative. Write x_i=c+p²X_i and y_j=−c+p²Y_j. The smaller grid has all sums square, and each pairwise difference on either axis pays two more digits. The construction reverses exactly. Zero blocks do not constrain one another because zero positions between residue classes form a matching. All other blocks have square **units**, so any lifts of their node digits are allowed by the unit square criterion. That proves achievability as well as necessity. Finally translate the first actual row to zero to restore the square-column mark.

## Closed answer at three, and the first-digit bound

At p=3 the square classes are {0,1}. If both axes had two or more occupied residues, their sumset would be all of F_3. Thus one axis has a single class. In the n-by-n problem, if the other axis uses two classes, one must be matched to the singleton. All nodes on the singleton axis then agree mod 9, costing at least 2binom(n,2)+L_3(n), while the other axis costs at least L_3(n). If both axes use one class they cost at least 2U_3(n), attained with a unit sum. Consequently, at **every square order**,

    F_3(n,n) = 2 binom(n,2) + 2 Σ_(j<n) v_3(j!).

At the other odd primes the finite recursion need only inspect residue rectangles passing the sharper [Hanson–Petridis bound](https://doi.org/10.1112/plms.12322): |A||B|−|A∩(−B)|≤(p−1)/2. The correction is exactly the number of recursive blocks, not an error term. One way to see it is to use interpolation weights c_a=1/∏_(a'≠a)(a−a') and subtract 1 from Σ c_a(x+a)^((p−1)/2+|A|−1). Its degree is (p−1)/2 and its root at b has multiplicity at least |A| unless it contains a zero cell, when the multiplicity is |A|−1. The case |A|=1 is immediate. At p≡3 mod 4 there can be at most one zero match, because two distinct zero matches force both opposite nonzero cross sums to be squares.

For example the diagonal valuations at orders 3,4,5,6,7,8 are:

| p | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|
| 3 | 6 | 14 | 24 | 36 | 52 | 70 |
| 5 | 4 | 8 | 14 | 22 | 32 | 43 |
| 7 | 2 | 6 | 10 | 16 | 24 | 34 |
| 11 | 1 | 4 | 7 | 12 | 18 | 24 |
| 13 | 0 | 3 | 6 | 9 | 14 | 19 |
| 17 | 0 | 2 | 4 | 8 | 12 | 16 |

In the replay the initial table is built from literal residue supports and multiplicity compositions. The order-three values at 3,5,7 are independently attained by literal square rectangles mod p² with each axis distinct at that precision. Such a finite witness lifts: any residual zero cells form a matching because the axis addresses are distinct, so impose exact cancellation there, choose square column lifts, and lift unit parts of the remaining nonzero cells. This preserves every pairwise spacing read.

```js
function coupled(p,N){
 const Q=Array(p).fill(false),mod=x=>(x%p+p)%p; for(let x=0;x<p;x++)Q[x*x%p]=true;
 const bits=Array.from({length:2**p},(_,m)=>Array.from({length:p},(_,x)=>x).filter(x=>(m>>x)&1));
 const bank=[];
 for(let A of bits.slice(1)){if(A.length>N)continue;let m=0;for(let x=0;x<p;x++)if(A.every(a=>Q[(a+x)%p]))m|=1<<x;
  for(let j=m;j;j=(j-1)&m)if(bits[j].length<=N)bank.push([A,bits[j]]);
 }
 const vp=x=>{let j=0;while(x%p===0){x/=p;j++;}return j},b=x=>x*(x-1)/2;
 const L=[0],U=[0];let f=0;for(let i=1;i<=N;i++){L.push(L.at(-1)+f);f+=vp(i);U.push(b(i)+L[i]);}
 function comp(n,k){if(k===1)return [[n]];let a=[];for(let j=1;j<=n-k+1;j++)for(let t of comp(n-j,k-1))a.push([j,...t]);return a;}
 const C=Array.from({length:N+1},(_,n)=>Array.from({length:n+1},(_,k)=>k?comp(n,k):[]));
 const D=Array.from({length:N+1},()=>Array(N+1).fill(Infinity));D[1][1]=0;
 for(let r=1;r<=N;r++)for(let s=1;s<=N;s++){
  if(r===1&&s===1)continue;
  for(let [A,B] of bank){if(A.length>r||B.length>s)continue;
   const match=A.map(a=>B.indexOf(mod(-a))),seen=new Set(match);
   for(let x of C[r][A.length])for(let y of C[s][B.length]){
    let z=0;
    for(let k=0;k<A.length;k++){
     const j=match[k];if(j<0){z+=U[x[k]];continue;}
     if(x[k]===r&&y[j]===s){z=Infinity;break;}
     z+=2*(b(x[k])+b(y[j]))+D[x[k]][y[j]];
    }
    for(let j=0;j<B.length;j++)if(!seen.has(j))z+=U[y[j]];
    D[r][s]=Math.min(D[r][s],z);
   }
  }
 }
 return [p,Array.from({length:N},(_,i)=>D[i+1][i+1])];
}
function literal(p,n,h=2){
 const q=p**h,S=new Set(Array.from({length:q},(_,j)=>j*j%q));
 const R=Array.from({length:q},(_,i)=>i),Y=[...S].sort((a,b)=>a-b);
 const choose=(A,k,start)=>{let out=[],row=start.slice();function visit(j){if(row.length===k){out.push(row.slice());return;}
   for(let i=j;i<=A.length-k+row.length;i++){row.push(A[i]);visit(i+1);row.pop();}}visit(start.length);return out;};
 function v(A){let h=0;for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){let k=A[i]-A[j];while(k%p===0){k/=p;h++;}}return h;}
 let answer=Infinity;
 for(const b of choose(Y,n,[])){const d=v(b);for(const a of choose(R,n,[0])){
  const t=d+v(a);if(t<answer&&a.every(x=>b.every(y=>S.has((x+y)%q))))answer=t;
 }}
 return answer;
}
const table=[3,5,7,11,13,17].map(p=>coupled(p,8));
for(let i=0;i<3;i++)if(literal(table[i][0],3)!==table[i][1][2])throw Error("literal cross-check");
console.log(table);
```
