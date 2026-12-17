# Project 03: a short third jet can erase the reverse discount

The [two-branch exact reverse formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/af549d403c89a7500492a140fa2eb1837a967199/sources/project03-two-branch-wild-jet-exact-reverse-digits.md) and the [one-long, equally short formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b81d3403ebfe69c7907513abff6008e4c2fe5bb3/sources/project03-exact-reverse-one-long-wild-jet.md) do not determine the cost of an arbitrary ragged bank from its two longest branches. At p=5, d=20 and ℓ=1, adding a single length-one jet to lengths (7,2) raises the reverse cost from **6 to 7**: it erases the whole discount. A branch-ordered divided-difference solve gives the exact inverse for general lengths. It complements the [grade-ordered higher-digit pruning test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/75fcc14a51619681a90839d148172fa23bf58551/research/project03-wild-jet-higher-digit-carry-pruning.md).

## Solve from the shortest branch

Retain the [same marked local setup](https://github.com/eliottcassidy2000/math/blob/c2661ba60e67a568567e8fee859129e0b140f96a/research/hardy-project03-marked-wild-jet-lattice-denominator.md), with lengths m₀≥m₁≥…≥m_(c−1), unit offset marks r_i=α_i^ℓ with distinct residues, q=ℓ/d and T=(1+y)^q after rescaling by β. Let f_i be the target split coefficients. The unknown bank coefficients x_a have length m_a, and the constraints in that common frame are
```
f_i ≡ Σ_a r_i^a T^a x_a   mod y^(m_i).
```
Take the divided difference of f₀,…,f_b at the *fixed* marks r₀,…,r_b, truncated at m_b; call it g_b. This is an integral change of named coordinates: the Newton polynomial matrix is triangular with unit diagonal at every grade on the retained prefix. The b-th divided difference of r^a is zero for a<b, is one at a=b, and otherwise is the complete homogeneous polynomial h_(a−b)(r₀,…,r_b). For example, the latter identity follows by taking the divided difference of 1/(1−rt) and comparing t coefficients; it gives t^b/∏_(i≤b)(1−r_i t). Thus an exact recursion is
```
x_b = trunc_<m_b [T^(−b) g_b − Σ_(a>b) h_(a−b)(r₀,…,r_b) T^(a−b) x_a].
```
The truncation occurs *after* the bracket, with each previously found x_a already truncated to its own length. In particular, one cannot replace this by the moving-node Newton basis and then truncate every final coefficient independently: that can discard terms needed at the longer jets.

Compute the recursion on individual monomials g_b=y^j. The worst denominator so obtained is the exact reverse cost, since those monomials are an integral basis of the target. The algorithm uses scalar truncated series and no inversion of the full rational matrix. Appending shorter branches cannot reduce the reverse cost: set their new g's to zero and the old solve is unchanged.

There is a uniform consequence even if the full solve is not run. Put N=m₀−1, M=m₁, ρ=v_R(p), and W(N)=ρ[(v_p(d)−v_p(ℓ))N+v_p(N!)] in the wild case. If M>N, the two longest branches already attain W(N). Otherwise the whole-bank discount is at most ρ v_p binom(N−1,M−1), by keeping just the two longest branches and their top grade-zero term. This gives a universal logarithmic upper bound on the possible discount, and residue-digit conditions forcing full cost for *any* ragged tail.

## A third branch restores the full cost

Work over Z₅ with α=(1,i,−1), where i²=−1 and i≡2 mod 5, and take d=20, ℓ=1. Thus all α^d=1, q=1/20. Without the last branch the exact short-length-two formula gives cost W(6)−min(1,v₅(5))=6. Include it at length one and take g₂=1 and both other inputs zero. The recursion gives x₂=1, x₁=−(r₀+r₁)(1+qy), and
```
[y⁶] x₀ = r₀(r₀+r₁)[binom(q,6)+q binom(q,5)] − r₀² binom(2q,6).
```
Relative to q⁶/6! this coefficient reduces mod 5 to (1+2)(1+6)−2⁶ ≡ 2. That scale has valuation −7, so this entry restores W(6)=7. The restoration depends on the third branch, even though its own jet has only a constant. This is a concrete failure of inferring the marked full-bank cost from the two most extended jet lengths.

## Exact replay

The test compares the branch recursion with direct forward multiplication on every integral divided-difference basis vector in 510 ragged settings. Rational unit representatives are used for the generic algebra checks; the example's 5-adic lift has the same unit test by the mod-5 computation above.

```js

const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function R(a,b=1n){if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]}
const add=([a,b],[c,d])=>R(a*d+b*c,b*d);
const neg=([a,b])=>[-a,b];
const mul=([a,b],[c,d])=>R(a*c,b*d);
const div=(x,[a,b])=>mul(x,R(b,a));
const z=()=>[0n,1n],one=()=>[1n,1n];
const vp=(a,p)=>{if(!a)return Infinity;let n=0;while(a%p===0n){a/=p;n++}return n};
const val=([a,b],p)=>vp(a,p)-vp(b,p);
function C(A,B,n){let v=one();for(let i=0;i<n;i++)v=mul(v,R(A-B*BigInt(i),B*BigInt(i+1)));return v}
function inv(M){
 let m=M.length;
 const W=M.map((row,i)=>[...row,...Array.from({length:m},(_,j)=>i===j?one():z())]);
 for(let j=0;j<m;j++){
 const h=W.findIndex((row,i)=>i>=j&&row[j][0]);if(h<0)throw Error('singular');
 [W[h],W[j]]=[W[j],W[h]]; const d=W[j][j];
 W[j]=W[j].map(x=>div(x,d));
 for(let i=0;i<m;i++)if(i!==j&&W[i][j][0]){
 const f=W[i][j];W[i]=W[i].map((x,k)=>add(x,neg(mul(f,W[j][k]))));
 }
 }return W.map(row=>row.slice(m));
}

const pw=(q,a)=>q**BigInt(a);
function polys(r){
 let P=[1n],out=[];
 for(const u of r){
   out.push(P);
   let N=Array(P.length+1).fill(0n);
   for(let j=0;j<P.length;j++){N[j]-=u*P[j];N[j+1]+=P[j]}
   P=N;
 }return out;
}
function layout(m){let b=[];for(let j=0;j<m[0];j++)for(let a=0;a<m.length;a++)if(j<m[a])b.push([j,a]);return b}

function test(A,B,m,r,p){
 const ij=layout(m),D=polys(r),c=m.length;
 const G=ij.map(([h,i])=>ij.map(([j,a])=>h<j?z():mul(R(pw(r[i],a)),C(BigInt(a)*A,B,h-j))));
 const E=ij.map(([h,i])=>ij.map(([j,b])=>h!==j||b>i?z():R(D[b].reduce((s,c,k)=>s+c*pw(r[i],k),0n))));
 const H=Array.from({length:c},(_,b)=>{
   let v=Array(c-b).fill(0n);v[0]=1n;
   for(let i=0;i<=b;i++)for(let k=1;k<v.length;k++)v[k]+=r[i]*v[k-1];
   return v;
 });
 function sol(j,b){
  let x=Array.from({length:c},(_,a)=>Array.from({length:m[a]},z));
  for(let a=c-1;a>=0;a--)for(let h=0;h<m[a];h++){
   let v=a===b&&h>=j?C(-BigInt(a)*A,B,h-j):z();
   for(let u=a+1;u<c;u++)for(let w=0;w<m[u]&&w<=h;w++)
     v=add(v,neg(mul(mul(R(H[a][u-a]),C(BigInt(u-a)*A,B,h-w)),x[u][w])));
   x[a][h]=v;
  }return ij.map(([h,a])=>x[a][h]);
 }
 const J=ij.map(([j,b])=>sol(j,b));let rev=0;
 for(let h=0;h<G.length;h++)for(let j=0;j<G.length;j++){
   let v=z();for(let k=0;k<G.length;k++)if(G[h][k][0]&&J[j][k][0])v=add(v,mul(G[h][k],J[j][k]));
   if(String(v)!==String(E[h][j]))throw Error('branch recursion');
   rev=Math.max(rev,-val(J[j][h],BigInt(p)));
 }
 return {rev,entry:J[ij.findIndex(([j,b])=>j===0&&b===c-1)][ij.findIndex(([h,a])=>h===m[0]-1&&a===0)]};
}
let cases=0;
for(let p of [3,5,7])for(let c=2;c<=Math.min(4,p-1);c++)for(let d=1;d<=2;d++){
 const r=Array.from({length:c},(_,i)=>BigInt(i+1)+(i%2?-BigInt(p):0n));
 function go(m,max){
   if(m.length<c){for(let j=1;j<=max;j++)go([...m,j],j);return}
   const B=BigInt(p)**BigInt(d), rev=test(1n,B,m,r,p).rev, N=m[0]-1,M=m[1];
   const W=N*d+Array.from({length:N},(_,i)=>vp(BigInt(i+1),BigInt(p))).reduce((a,b)=>a+b,0);
   const K=M>N?0:vp(C(BigInt(N-1),1n,M-1)[0],BigInt(p));
   if(rev>W||rev<W-K)throw Error([p,d,m,rev,W,K]);
   if(c>2&&rev<test(1n,B,m.slice(0,-1),r.slice(0,-1),p).rev)throw Error('monotone');
   cases++;
 }go([],5);
}
const two=test(1n,20n,[7,2],[1n,2n],5), three=test(1n,20n,[7,2,1],[1n,2n,4n],5);

if(cases!==510||two.rev!==6||three.rev!==7||val(three.entry,5n)!==-7)throw Error('replay');
console.log({cases,two:two.rev,three:three.rev});
```

This concerns comparison within one local marked chart. The [Project 03 source](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-03/src/P/M35734.lean#L88-L130) provides the common-power offset motif, not these local jets or a global Frobenius descent.
