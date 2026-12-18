# Sixth-moment universal switching needs exactly 142 marks

This closes the 142-versus-144 gap in the [parity-bound library note](https://github.com/eliottcassidy2000/math/blob/71ca1422024e65036cac1ccccd920896734c9100/research/prouhet-sharp-cubic-moment-24-mark-library.md). The new ingredient is **universal coprimality on integer radices without unit polynomial resultant**. A prime dividing a cyclotomic norm can see the obstruction in a quadratic field but not at any integer radix.

Use a 14-mark switch with plus positions `0,18,27,58,64,89,101` and minus positions `1,13,38,44,75,84,102`. This is the shifted symmetric solution from the worked Gloden family example in [Borwein–Lisoněk–Percival, §1.2](https://www.cecm.sfu.ca/~pborwein/PAPERS/P163.pdf). Its signed polynomial P is divisible by (1−z)^7; let Q be the quotient. It is reciprocal.

The 128-mark switch is the product of (1−z^s) for steps `1,23,31,41,43,47,193`. The first six steps make 64 distinct subset sums in [0,186]; 193 separates the two copies. All seven steps are odd. The divided jump is the product of geometric sums [s]_b.

For a prime step s, the norm of Q in Z[z]/Φ_s is:
```
s        23   31      41       43   47       193
norm    1    61²     409²     1    563²     (33581·562785683)²
```
All displayed prime factors are −1 modulo their column's s. If a prime p divides both Q(b) and [s]_b, evaluation at b mod p forces p to divide the norm. But either b≡1 mod p and p=s, or the order of b mod p is s and s divides p−1. Neither can occur for the listed factors. The common divisor is therefore one for every integer b≥2. In geometric terms, the non-unit factors lie over degree-two cyclotomic points but have no residue-degree-one witness. The contrast is the same one that makes rational-point tests weaker than tests after field extension; no absolute-shtuka or prime-weighted conclusion is asserted.

The lower bound is the parity argument: at least one switch must have P(−1)≠0, since otherwise all divided jumps at b=2 share 3. Its odd-position imbalance is a nonzero multiple of 64, forcing at least 128 marks. A lone switch cannot work in every radix (its divided polynomial would have to be constant ±1, and the coefficients of (1−z)^7 are not admissible). A second nonzero switch requires at least 7 positions per side by Newton identities. This gives 142. Translating the 14-mark switch by 380 makes writable supports disjoint, if desired; Q(b) is coprime to b and the two factors have unit constant coefficients, so translation preserves the gcd. The 380-slot shared window is a construction, not a claim of width optimality.

## Exact replay
```js
const A=[0,18,27,58,64,89,101], B=[1,13,38,44,75,84,102];
let q=Array(103).fill(0n);
A.forEach(i=>q[i]++); B.forEach(i=>q[i]--);
for(let d=0;d<7;d++){for(let i=1;i<q.length;i++)q[i]+=q[i-1];if(q.pop())throw Error("moment");}
function norm(q,p){let c=Array(p).fill(0n);q.forEach((x,i)=>c[i%p]+=x);let M=Array.from({length:p-1},(_,i)=>Array.from({length:p-1},(_,j)=>c[(i-j+p)%p]-c[(p-1-j+p)%p]));
let h=1n;for(let k=0;k<p-2;k++){if(!M[k][k]){let i=M.findIndex((a,i)=>i>k&&a[k]);if(i<0)return 0n;[M[i],M[k]]=[M[k],M[i]]}let v=M[k][k];for(let i=k+1;i<p-1;i++)for(let j=k+1;j<p-1;j++)M[i][j]=(v*M[i][j]-M[i][k]*M[k][j])/h;h=v}return M.at(-1).at(-1)}
const factors={23:[],31:[61],41:[409],43:[],47:[563],193:[33581,562785683]};
let S=new Set([0]);
for(const s of [1,23,31,41,43,47,193])S=new Set([...S,...[...S].map(x=>x+s)]);
if(S.size!==128)throw Error("collision");
for(const [s,L] of Object.entries(factors)){
 let r=1n; for(const p of L){
   if(p%Number(s)!==Number(s)-1)throw Error("linear prime");
   for(let j=2;j*j<=p;j++)if(p%j===0)throw Error("factor is not prime");
   r*=BigInt(p);
 }
 if(norm(q,Number(s))!==r*r)throw Error("norm");
}
```
The norm calculation folds modulo z^s−1 and then eliminates z^(s−1) via Φ_s, giving the multiplication matrix. Bareiss elimination computes its determinant over the integers.
