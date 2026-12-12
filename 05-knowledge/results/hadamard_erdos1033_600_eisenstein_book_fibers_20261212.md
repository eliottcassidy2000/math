# The integer book fibers at fixed tripartite density are Eisenstein shells

This completes the integer side of the [weighted tripartite range](https://github.com/eliottcassidy2000/math/commit/ce6a914cca89fc73cb85d13e7d94fab54c90e2b2) and complements [Littlewood's sharp cubic inverse](https://github.com/eliottcassidy2000/math/commit/efc6e0c5787e54b57b611606dbb8c1d4dba91310).

Fix integers n,m with n²/4<m≤n²/3 and put D=n²−3m. Let F(n,m) be the number of different largest-book widths among complete tripartite graphs with n vertices and m edges. Precisely:

- If D=0, the only width is n/3.
- If some prime p≡2 mod 3 has odd exponent in D, the fiber is empty.
- Otherwise put P(D)=∏_(p≡1 mod 3)(v_p(D)+1) and I(D)=1 if D is a square, 0 otherwise. Then
```
F(n,m) = P(D)+I(D)       if n ≡ 0 (mod 3);
F(n,m) = [P(D)+I(D)]/2   otherwise.
```
In particular there are fixed (n,m) with arbitrarily many book widths, although each such graph has the same degree sum 2n on every triangle. The list itself, not just the count, is read from the sector recipe below.

Sort the three positive part sizes x≥y≥z and put a=x−y,b=y−z. There is an exact marked change of coordinates:
```
D=a²+ab+b²,     a,b≥0,     a−b≡n (mod 3);
x=(n+2a+b)/3,   y=(n−a+b)/3,   z=(n−a−2b)/3.
```
In these coordinates the largest book is x. Positivity of z is automatic: a+2b≤2√D<n, where the strict inequality is exactly the super-Mantel hypothesis. Distinct sector solutions cannot give the same x, because then y+z=n−x and yz=m−x(n−x) fix the unordered remaining pair.

The form is the norm of a+b exp(iπ/3) in the Eisenstein integers. Unique factorization gives 6P(D) full-plane norm solutions if the inert-prime test passes: a split prime of exponent e gives e+1 allocations between its two conjugate primes, an inert prime of even exponent gives one, the ramified prime 3 gives one, and the unit gives six. The closed 60° sector a,b≥0 contains one sixth of the full-plane count, plus one when the shell meets its boundary rays. Indeed the six closed sectors double-count the six boundary points exactly when D is square. Finally D≡(a−b)²≡n² mod 3. If n≡0 the congruence is automatic. Otherwise swapping a,b pairs the entire sector, with no fixed points, and one of each pair has the required sign of a−b mod 3. This proves the formula.

For example n=45 and m=528 give D=441 and exactly four part lists:
```
(22,22,1), (26,17,2), (28,13,4), (29,8,8).
```
Taking D=9·7^j and any n≡0 mod 3 with n>2√D makes F(n,m)=j+1+1_(j even), with m=(n²−D)/3. This is a prime-factor allocation doing actual work: the quadratic lattice classifies how many book readings share identical order, edge and triangle-degree-score data. It does not address the fixed-cap extremal limit of #600.

## Exact finite check

The following checks all 94,675 super-Mantel integer (n,m) pairs through n=150 by enumerating sorted part sizes independently.

```js
function formula(D,n){
 if(!D)return n%3?0:1;
 let v=D,p=1;
 for(let q=2;q*q<=v;q++){
  let e=0;while(v%q===0){e++;v/=q;}
  if(q%3===2&&e%2)return 0;
  if(q%3===1)p*=e+1;
 }
 if(v%3===2)return 0;
 if(v>1&&v%3===1)p*=2;
 return (p+(Number.isInteger(Math.sqrt(D))?1:0))/(n%3?2:1);
}
let count=0;
for(let n=3;n<=150;n++){
 const lo=Math.floor(n*n/4)+1,hi=Math.floor(n*n/3),hits=new Map();
 for(let z=1;3*z<=n;z++)for(let y=z;2*y+z<=n;y++){
  const x=n-y-z,m=x*y+y*z+x*z;
  if(m>=lo){
   if(!hits.has(m))hits.set(m,new Set());
   hits.get(m).add(x);
  }
 }
 for(let m=lo;m<=hi;m++){
  if(formula(n*n-3*m,n)!==(hits.get(m)?.size||0))throw Error([n,m]);
  count++;
 }
}
if(count!==94675)throw Error(count);
```
