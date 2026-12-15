# The critical angular Smith step splits its middle band for the quadratic weight

The [three-band theorem](https://github.com/eliottcassidy2000/math/blob/fb6b73aca8ccde90db520967ebb8dadeda50574b/research/scalar-angular-two-long-rank-two-smith-conjecture.md) describes long-chain insertion for C_(p^a) × D once a > log_p|D|. At the **boundary** a = log_p|D|, the old middle multiplicity and all incoming marks must first be pooled. For the quadratic angular weight they then split equally between the two new middle exponents. This holds for arbitrary finite abelian p-group D, including ones with several long summands.

## Exact critical step

Let p be odd, |D|=p^n with n≥1, A=C_(p^(n−1)) × D and B=C_(p^n) × D. Interpret C₁ as trivial. For η=ω^((p−1)/2), suppose the old angular Smith multiplicities at exponents 0,…,2n−2 are
```
L, c, reverse(L),    length(L)=n−1.
```
Then the new multiplicities at exponents 0,…,2n−1 are exactly
```
L, (c+p^n)/2, (c+p^n)/2, reverse(L).
```
For any nontrivial weight η, the same quotient argument preserves the low band and moves the old high band up one exponent. The two new middle multiplicities sum to c+p^n and swap under η↦η⁻¹. It is specifically self-duality that pins the two individually without any determinant.

**Proof.** The angular matrices for A and B have identical Smith multiplicities below n−1 by the quotient-truncation proof in the three-band theorem: reducing modulo p^(n−1) sees the same quotient angular matrix, up to extra zero entries and repeated columns. At n=1 the assertion about the low band is empty. By [reciprocal angular duality](https://github.com/eliottcassidy2000/math/blob/877ea21d7eda40e68b046ec22bf1e75362fef343/research/scalar-angular-incidence-reciprocal-smith-duality.md), the reciprocal weight reverses exponents about 2n−2 in A and 2n−1 in B. This determines the new high band from the old one. Exactly p^n new marks are added: identify A with the subgroup of B whose first coordinate lies in pC_(p^n). Every cyclic subgroup not contained in it has a unique generator with first coordinate 1, with second coordinate any element of D. Removing the two determined outer bands therefore leaves c+p^n marks in the middle. For the quadratic weight the two middle exponents pair with one another. QED.

For example, at p=3 with D=C₉ × C₃, the old ladder is (3,11,21,11,3); the critical step gives (3,11,24,24,11,3), **not** the naive insertion of 27 beside 21. At p=5 with D=C₅² one gets (6,19,6) → (6,22,22,6). That elementary D case also follows from the [one-long-summand block decomposition](https://github.com/eliottcassidy2000/math/blob/028c7767c79ef213d2483cfdbf076c2c4109b686/research/scalar-angular-smith-one-long-cyclic-summand.md); D=C₉×C₃ is already outside that case.

## Determinant-free consequence at rank two

At a=b>1 take D=C_(p^b); the old group is isomorphic to C_(p^b) × C_(p^(b−1)). The stable insertion step from the balanced depth b−1 places exactly p^(b−1) factors at its central exponent b−1. The critical split above therefore gives both new middle bands multiplicity p^(b−1)(p+1)/2 for the quadratic weight. Starting at C_p, this proves the whole rank-two **quadratic-weight** law by truncation, duality and size alone. Nonreciprocal weights still need an independent middle-band calculation.

The reusable operation is a midpoint count after a complementary pairing, not an integral splitting of a basis. Compare the [shared-label Smith calculation](https://github.com/eliottcassidy2000/math/blob/f7dda56f7f695bccf1f6e48f15145e393a19a01f/research/gilbreath-verdict-newton-shared-label-smith-modulus.md) for why the cutoff concerns invariant factors rather than a copy budget; the [character square](https://github.com/eliottcassidy2000/math/blob/14c68c1ad334bf58711758770d42a6391ad5f2fb/research/project-zeros-scalar-character-lambda-ring-commuting-frobenius.md) for why distinct operations need not be a single chart; and the [scalar Frobenius gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b72f80722442b6b3563ecf1b5f3b981bece3eada/translations/absolute-shtuka/scalar-three-node-frobenius-gluing-test.md) for the boundary between the scalar calculation and a projective source transfer.

## Independent direct-elimination replay

Uses the angular matrix enumerator of the cited three-band theorem and checks both sides directly. This is not part of the proof and does not identify the Lean projective endpoint.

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

const rows=[[3,[1],[1],[2,2]],[3,[1,1],[3,7,3],[3,8,8,3]],[3,[2,1],[3,11,21,11,3],[3,11,24,24,11,3]],[5,[1,1],[6,19,6],[6,22,22,6]],[7,[1,1],[10,37,10],[10,43,43,10]]];
for(const [p,D,E,F] of rows){const n=D.reduce((s,e)=>s+e,0),A=n>1?[n-1,...D]:D,B=[n,...D],j=(p-1)/2;
 const e=smith(p,A,j),f=smith(p,B,j),low=e.slice(0,n-1),m=(e[n-1]+p**n)/2;
 if(String(e)!==String(E)||String(f)!==String(F)||String(f)!==String([...low,m,m,...low.reverse()]))throw Error("critical insertion mismatch");
}

```
