# Two cyclic summands: the exact three-band angular Smith law

The [one-long-summand theorem](https://github.com/eliottcassidy2000/math/blob/028c7767c79ef213d2483cfdbf076c2c4109b686/research/scalar-angular-smith-one-long-cyclic-summand.md) solves one chain mixed with an elementary chart. For rank two with *both* chains long, the following three-band multiplicity formula holds. Let B=C_(p^a)×C_(p^b), a≥b≥1, and use the angular weight ω^j, 1≤j≤p−2. The multiplicity of p^s is
```
(j+1)p^s                 if 0≤s<b
p^b                      if b≤s<a
(p−j)p^(a+b−1−s)         if a≤s<a+b.
```
The proof below handles every depth; the original 44 exact checks with b≥2 (p=3,5,7,11) are retained as an independent replay. It agrees with the known extreme counts and the full reciprocal duality: swap j with p−1−j and reverse s around a+b−1. Its dimension is (p+1)(p^b−1)/(p−1)+(a−b)p^b, the count of nonidentity cyclic marks, by grouping elements by order and dividing by φ at each positive depth. None of these consistency checks by itself proves the middle factors.

Examples, listing multiplicities from exponent zero upwards:
```
(p,a,b,j)=(3,2,2,1):  2,6,6,2
(p,a,b,j)=(3,4,3,1):  2,6,18,27,18,6,2
(p,a,b,j)=(5,3,2,1):  2,10,25,20,4
(p,a,b,j)=(5,2,2,2):  3,15,15,3
```
In particular increasing a with b fixed inserts one middle block of multiplicity p^b, rather than growing either edge band. The quotient calculation below retains the common generator and the integral p-shift.

## Proof

**Quotient truncation.** Modulo p^h any row indexed by a character of order >p^h vanishes because its weight is p^(d−1) at order p^d. The surviving rows are the characters of B/p^hB. An element generator projects either to zero or to a generator of a quotient cyclic mark, and switching to the marked generator multiplies that column by a Teichmüller unit. Every quotient mark occurs, by lifting its generator. Clear the repeated columns and zero rows. This proves that Smith multiplicities at exponents <h agree with those of the quotient angular matrix.

**Balanced case.** Write B=(Z/p^b)^2 and N_b=(p+1)Σ_(i=0)^(b−1)p^i. The elementary case b=1 follows from the mod-p angular rank j+1 and reciprocal duality. At higher b, truncation at b−1 determines all exponents ≤b−2. [Reciprocal duality](https://github.com/eliottcassidy2000/math/blob/877ea21d7eda40e68b046ec22bf1e75362fef343/research/scalar-angular-incidence-reciprocal-smith-duality.md) at the inverse weight determines the exponents ≥b+1. Only the two adjacent exponents b−1,b are unassigned. As their combined dimension is known, it remains to compute the determinant valuation.

Use the alternating pairing on the two cyclic coordinates; it differs from the original evaluation by an invertible dual coordinate change. The marks of order p^d are the projective line P_d over Z/p^d, with generators normalized to (1,u) or to (u,1) where p divides u. The reductions P_d→P_(d−1) for d≥2 have fibers of size p. Over Q_p put W_1=Q_p^(P_1), and let W_t (t≥2) consist of functions on P_t with sum zero on each fiber. Fiber averaging decomposes Q_p^(P_d) into the pullbacks of W_t for t≤d. Use this same rational basis for domain and range, so determinant valuation is unchanged. No claim about an integral Smith basis is made.

For a row of order p^d and a column of order p^e put t=d+e−b. If t≤0 the pairing is trivial and the block is zero. Otherwise the block is p^(d−1) times the pullback of F_t on P_t in both indices, where F_t evaluates η at det(u,v)/p^(t−1) modulo p if the division is integral, and is zero otherwise, also taking η(0)=0. For t≥2, a nonzero entry requires a shared parent on P_(t−1). Within each parent fiber the resulting p×p matrix is the circulant η(v−u), up to changing its sign convention by the unit η(−1) in the other chart. The fiber row and column sums vanish. Hence F_t kills all lower waves, and summing in the column fibers kills waves above t. It acts on the copies of W_t by anti-diagonal blocks with d+e=b+t. There are b−t+1 such blocks; their scalar is p^(d−1)·p^(e−t)=p^(b−1), the second factor being the column-fiber cardinality. At t=1 the same statement uses all of W_1, with no lower waves.

On each parent fiber the p−1 nonzero circulant eigenvalues are the Gauss sums Σ_x η(x)ζ_p^(kx), k≠0. For k=1, expansion in π=ζ_p−1 has its first nonzero coefficient mod p at degree p−1−j: sum x^j binom(x,l) over F_p, and use the sum of powers. Lower coefficients divisible by p cannot interfere because v_π(p)=p−1. The other k change the Gauss sum by units, so each parent fiber contributes p−1−j to the determinant valuation in p-units. There are (p+1)p^(t−2) such fibers at t≥2. The elementary F_1 has determinant valuation p−j. In total the valuation is
```
(b−1)N_b + b(p−j) + (p−1−j)(p+1) Σ_(i=0)^(b−2)(b−1−i)p^i .
```
This equals the weighted sum of the proposed balanced profile. For instance, after subtracting (b−1)N_b from that weighted sum, it is Σ_(i=0)^(b−1)p^i[(p−2j−1)(b−i)+(j+1)]; taking the difference between adjacent b yields the same recurrence and the base is p−j. The two unknown multiplicities are at adjacent exponents, so their combined dimension and weighted sum fix both.

**Unequal depths.** From (a−1,b) to (a,b), a>b, truncation at a−1 preserves all s≤a−2. Truncation at b at the reciprocal weight fixes the same low exponents on both sides, so (by reciprocal duality) all old s≥a−1 move to s+1. The only leftover exponent is a−1, and its count is p^b, because each new top-order mark has a unique generator (1,v), v in Z/p^b. Iterating from the balanced case proves all three bands.

The insertion argument in fact works for C_(p^a)×D once a>log_p|D|: write n=log_p|D|. The complementary cutoff n is at least the exponent depth of D and leaves the same quotient on both sides. The new marks (1,v) contribute |D| factors at a−1. The balanced determinant argument above is specific to rank two.

## Exact finite replay

The following uses values modulo p^20 with Teichmüller lifting and selects a smallest-valuation pivot at every step. A zero pivot at available precision is explicitly rejected; all tested pivots occur below p^20. Mark representatives are generated by enumerating the underlying group and identifying generator powers, not by assuming a projected distribution.
```js
const smith=(p,A,j)=>{
 const P=BigInt(p),O=P**20n,mod=x=>(x%O+O)%O,a=Math.max(...A);
 const pw=(x,e)=>{let r=1n;while(e){if(e&1n)r=mod(r*x);x=mod(x*x);e>>=1n}return r;};
 const E=Array.from({length:p},(_,i)=>i?pw(pw(BigInt(i),P**19n),BigInt(j)):0n);
 const N=A.reduce((v,x)=>v*p**x,1),D=A.map(x=>p**x),V=Array.from({length:N},(_,x)=>D.map(d=>{let y=x%d;x=Math.floor(x/d);return y;}));
 const key=v=>v.join(),seen=new Set(),M=[];
 for(const v of V){if(v.every(x=>!x)||seen.has(key(v)))continue;
  let h=1;for(let i=0;i<v.length;i++){let x=v[i],w=D[i];while(x%p===0&&w>1){w/=p;x/=p;}h=Math.max(h,w);}
  for(let k=1;k<h;k++)if(k%p)seen.add(key(v.map((x,i)=>x*k%D[i])));
  M.push([v,h/p]);
 }
 const H=p**a,T=M.map(([x,h])=>M.map(([y])=>{let d=x.reduce((s,v,i)=>s+v*y[i]*(H/D[i]),0)%H;return d%(H/p)?0n:BigInt(h)*E[d/(H/p)];}));
 const ord=x=>{if(x===0n)return 99;let a=0;while(x%P===0n){x/=P;a++;}return a;};
 let out=[];
 for(let i=0;i<T.length;i++){let a=99,r,c;for(let b=i;b<T.length;b++)for(let d=i;d<T.length;d++){let k=ord(T[b][d]);if(k<a){a=k;r=b;c=d;}}
 if(a===99)throw Error("prec");
 [T[r],T[i]]=[T[i],T[r]];for(const row of T)[row[c],row[i]]=[row[i],row[c]];
 const u=pw(T[i][i]/P**BigInt(a),(P-1n)*P**19n-1n);
 for(let b=i+1;b<T.length;b++){let k=T[b][i]/P**BigInt(a)*u;for(let c=i;c<T.length;c++)T[b][c]=mod(T[b][c]-k*T[i][c]);}out.push(a);
 }
 const h=[];for(let v of out)h[v]=(h[v]??0)+1;return h;
};
const shapes={3:[[2,2],[3,2],[4,2],[5,2],[3,3],[4,3],[5,3],[4,4],[5,4],[5,5]],5:[[2,2],[3,2],[4,2],[3,3],[4,3]],7:[[2,2],[3,2]],11:[[2,2]]};
let n=0;
for(const [p0,V] of Object.entries(shapes)){
 const p=+p0;
 for(const [a,b] of V)for(let j=1;j<=p-2;j++){
  const observed=smith(p,[a,b],j);
  const expected=Array.from({length:a+b},(_,s)=>s<b?p**s*(j+1):s<a?p**b:p**(a+b-1-s)*(p-j));
  if(String(observed)!==String(expected))throw Error(JSON.stringify({p,a,b,j,observed,expected}));
  n++;
 }
}
if(n!==44)throw Error(n);
```
The replay is an independent check of the scalar theorem; it is not an arithmetic projective lift.
