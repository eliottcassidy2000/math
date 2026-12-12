# The first lost bit of the odd tournament kernel at even-width seams

The [two-tip theorem](https://github.com/eliottcassidy2000/math/commit/937f65b6773a57104cc2d17dd6154c55095988bd) made congruence modulo four equivalent to exact compatibility. Four or more new ports behave differently. This measures kernel restriction, not the regular-extension triangle-defect objective in [Kaczynski's fan estimate](https://github.com/eliottcassidy2000/math/commit/3ce0d6d765d9ae155a56cc5675f126d317530cc0) or [Cauchy's population reduction](https://github.com/eliottcassidy2000/math/commit/eabcb74094e32b954b46e609daf95acb54b17c98).

## Exact elimination and the width-independent first obstruction

Fix an odd tournament S of size n, an even port tournament D of positive size k, and the signed cross block U. Work over Z_2. Let w be the old kernel vector with first coordinate 1, so all its entries are odd. Since D mod 2 = I+J, D is invertible. Eliminating the port variables in the enlarged skew matrix gives
`S + B,  B=U D^(-1) U^T.`
If every old coordinate is prescribed as w, the port vector has to be D^(-1)U^T w. Hence the normalized enlarged vector restricts correctly modulo 2^h iff B w=0 modulo 2^h. For uniqueness modulo 2^h one can delete the first row and column of the Schur complement: it is invertible mod 2, since B mod 2=0. The first row follows from alternation and the normalized first coordinate. The same argument is exact over Z_2.

Write row r_i=r_0+2d_i and c_i= parity(number of sign differences between r_i and r_0). Since D^(-1)1=1 modulo 2, B_ij=2(c_i+c_j) mod 4. With w odd and n odd, (B w)_i is 2(c_i+Σ c_j) mod 4. Thus the mod-4 test passes exactly when all U rows have the same parity of negative entries, independent of D and S. For independent fair U entries, the probability is 2^(1−n) for every k. When k=2, a common parity forces all rows proportional over the integers and B=0. For k=4, already with an old directed triangle and transitive D, the rows (++ ++), (++ ++), (−+−+) give B w=(−4,−4,8), so passing mod 4 does not imply passing mod 8.

## Second digit: a finite quadratic form and its exact probability

After the mod-4 test has passed, let x_i be the binary flip mask from r_0 to r_i, in the even-weight subspace H of F_2^k. Write d(x)=−r_0⊙x with its signed integer lift, and [r,s]=r D^(-1) s^T. Set q(x)=[r_0,d(x)]/2 mod 2 (the numerator is even on H). The lift of x+y is d(x)+d(y)−2d(x∧y), so q has polar form x·y on H. The same relation yields
`B_ij/4 = q(x_i)+q(x_j)+x_i·x_j = q(x_i+x_j)  (mod 2).`
As q(1)=0 by alternation, q descends to a nondegenerate quadratic form on V=H/<1> of size M=2^(k−2). This is the reduced space of port signs after the common parity and simultaneous sign reversal are removed. In particular the mod-8 condition is independent of the old tournament: B is divisible by 4, so only w mod 2 enters.

Let X=Σ x_i and recenter to y_i=x_i+X in V. Since n is odd, Σ y_i=0. The row sums of B/4 vanish exactly when all q(y_i) coincide. Indeed row i has sum q(x_i)+Σ q(x_j)+x_i·X, and q(x_i)+x_i·X=q(y_i)+q(X). Conversely if q(y_i) is constant then all row sums are equal, and alternation makes their total zero; odd n makes each zero. Since x_0=0, the recentering is a bijection from the other n−1 masks in V to ordered n-tuples summing to zero.

Conditioned on all fair rows having the same parity, and on r_0, the other masks descend independently and uniformly to V. The two fibers of q have sizes N_±=(M±√M)/2 in some order. To see this, square Σ_x (−1)^q(x), translate one variable by the other, and use nondegeneracy: only the zero difference contributes, giving M. Count zero-sum tuples using additive characters. At nontrivial characters the Fourier sums of the two complementary fibers are negatives of each other, so their n-th powers cancel for odd n. The trivial character gives (N_+^n+N_-^n)/M. Dividing by M^(n−1) proves the exact conditional survival probability
`[(1+2^(1−k/2))/2]^n + [(1−2^(1−k/2))/2]^n.`
The two-port conditional probability is 1. At four ports it is (3/4)^n+(1/4)^n. Neither the port tournament nor the old tournament changes this conditional probability. This averaging result is not a pointwise assertion.

## Four balanced ports: the port tournament does become visible

For four-port rows with two plus and two minus entries, the first digit always passes. Up to a whole-row sign, the types are R0=(++−−), R1=(+−+−), R2=(+−−+). Let N_i be their populations. If the port matrix upper entries in lexicographic order are a,b,c,d,e,f, put A=af, C=cd, E=−be, so Pf(D)=A+C+E. Directly multiply the inverse:
* R0 and R1 interact modulo 8 iff A=E.
* R0 and R2 interact modulo 8 iff A=C.
* R1 and R2 interact modulo 8 iff E=C.

For example Pf(D)[R0,R1]=2(e+f−a−b); divisibility by 8 fails iff a,b,e,f have product −1, equivalently A=E. The other two numerators are 2(a+c−d+f) and −2(b+c+d+e), respectively. Multiplication by the odd Pfaffian does not affect the test. Opposite signs of a whole row do not affect B/4 mod 2.

So the type graph is a triangle when |Pf(D)|=3, and one edge plus an isolated type when |Pf(D)|=1. The mod-8 test asks that every occupied type have an even number of rows in its neighboring types. For odd n and independent uniformly balanced rows this gives:
* Triangle: one occupied type, or three odd populations. Probability (3^n+9)/(4·3^n).
* Single edge: an unoccupied endpoint, or both endpoint populations even. The two-even count is (3^n+1)/4 by the parity filter. Add 2^n labelings in which one endpoint is empty and the other is odd. Probability [(3^n+1)/4+2^n]/3^n.

At n=3 these are 1/3 and 5/9. Both tend to 1/4, with different finite corrections. **Balanced rows are not the same as a regular extension.** If both the old and the whole board are regular, their kernel vectors are all ones and the restriction is exact. For such an old board and a row-balanced U, regularity of the extension requires the extra column equation U^T 1=D1. Our unconditioned counts do not apply after imposing it. Cauchy's population moves preserve the signed totals in that additional constraint.

This is a finite decorated-seam test: eliminate an invertible block, keep its signed contraction, and only then reduce to a quadratic form. It does not produce descent for analytic absolute shtukas. At mod 16 the old tournament really can enter, with the same U and D in both cases. Take the three distinct balanced types in order and choose port edges (a,b,c,d,e,f)=(1,−1,1,1,1,1), Pf(D)=3. Then
`3B = [[0,4,4],[-4,0,-4],[-4,4,0]].`
Choose either normalized old triangle kernel w=(1,1,−1) or w'=(1,−1,−1); both are realized by sign switching a directed triangle. The mod-8 return holds in both; the first is exact and the second has residual (−8,0,−8)/3, so it fails mod 16. This is a first precision at which the identical marked ports do not suffice to tell whether the old chart returns.

## Replay (JavaScript)

157,440 balanced type lists over all 64 four-port orientations; 69,904 parity-conditioned lists at k=2,4,6,8.
```js

const mod = x => (x%8+8)%8;
const signs = k => Array.from({length:2**k},(_,z)=>Array.from({length:k},(_,i)=>z>>i&1?-1:1));
function board(k,bits) {
  let z=0,D=Array.from({length:k},()=>Array(k).fill(0));
  for(let i=0;i<k;i++)for(let j=i+1;j<k;j++){
    D[i][j]=bits>>z++&1?-1:1;D[j][i]=-D[i][j];
  }
  return D;
}
function inverse(D){
  const n=D.length,M=D.map((row,i)=>[...row.map(mod),...Array.from({length:n},(_,j)=>+(i===j))]);
  for(let j=0;j<n;j++){
    const r=M.findIndex((row,i)=>i>=j&&row[j]%2===1);
    if(r<0)throw Error("no unit pivot");
    [M[r],M[j]]=[M[j],M[r]];
    const p=M[j][j];M[j]=M[j].map(x=>mod(p*x));  // every odd residue squares to 1 mod 8
    for(let i=0;i<n;i++)if(i!==j){
      const a=M[i][j];M[i]=M[i].map((x,l)=>mod(x-a*M[j][l]));
    }
  }
  return M.map(r=>r.slice(n));
}
function pairs(R,D){
  const E=inverse(D);
  return R.map(r=>R.map(s=>mod(r.reduce((x,a,i)=>x+a*E[i].reduce((v,b,j)=>v+b*s[j],0),0))));
}
function scan(P,n,fixed){
  let accepted=0,total=0;
  const rec=L=>{
    if(L.length===n){total++; if(L.every(i=>mod(L.reduce((s,j)=>s+P[i][j],0))===0))accepted++;return;}
    for(let i=0;i<P.length;i++)rec([...L,i]);
  };
  rec(fixed?[0]:[]);return [accepted,total];
}
let balanced=0,full=0;
for(let d=0;d<64;d++){
  const D=board(4,d), [a,b,c]=D[0].slice(1), e=D[1][2], f=D[1][3],g=D[2][3];
  const triangle=Math.abs(a*g-b*f+c*e)===3;
  const R=[[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]];
  const P=pairs(R,D);
  for(const n of [1,3,5,7]){
    const [cnt,N]=scan(P,n,false);balanced+=N;
    const expected=triangle?(N+9)/4:(N+1)/4+2**n;
    if(cnt!==expected)throw Error("balanced count");
  }
}
for(const k of [2,4,6,8])for(const d of [0,1,23,529]){
  const D=board(k,d), R=signs(k).filter(r=>r.reduce((x,y)=>x*y,1)===1), P=pairs(R,D);
  const [cnt,N]=scan(P,3,true);full+=N;
  const z=2**(1-k/2),q=((1+z)/2)**3+((1-z)/2)**3;
  if(cnt!==N*q)throw Error("full count");
}
console.log({balanced,full});

```
