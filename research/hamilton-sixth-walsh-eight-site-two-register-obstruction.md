# Two Hamilton registers: quadratic obstruction and exact cubic match on the wide sixth shell

**Proved.** For the fair labeled tournament let h=H/EH, A the skew sign matrix, s=A1, b=As, Q=||s||²−E||s||², and W=Σ_i(−2b_i²+4s_i²b_i−s_i⁴). Write R for the Walsh-degree-four part of W. The [two-scalar predictor](https://github.com/eliottcassidy2000/each-problem/commit/a72eb7b6e92f3da6abfc816688b7624a43a34475) obtains R by subtracting the mean and the projection onto Q. No quadratic polynomial in Q,W can match the degree-six Walsh coefficients of h on all eight-site supports. In fact, its normalized MSE is Ω(n⁻⁴) from these supports alone. But the same reads give a cubic polynomial
```
−(Q³ + 3 Q R) / (6 (n)_6)
```
whose degree-six coefficients match h on **every support using eight or nine vertices**. This does not claim an improved total MSE for the full predictor; changing the cubic part can also change lower Walsh shells.

## Reduce the support calculation to eight names

The even path-block rule gives the coefficients of h: an edge set is nonzero only if its components are even paths, and r such components at total degree six have coefficient magnitude 2^r/(n)_6 with orientation sign. Sum over labels in Q and W, using A_ij=−A_ji. In a relabeling-invariant polynomial an isolated edge component forces its coefficient to vanish: swapping that edge's endpoints negates the monomial and fixes every other edge. Thus every potentially nonzero six-edge support on eight sites has exactly two components, both trees. The size pairs are 3+5 or 4+4; the 2+6 case has an isolated edge.

Q is pure degree two with wedge coefficients. Every four-edge support of R is connected: the expressions b_i², s_i²b_i and s_i⁴ initially consist of walks or star edges rooted at i, and no edge cancellation can occur in a term of degree four. For QR to have six edges on eight vertices, its input supports must be vertex-disjoint. For R² to have six edges on eight vertices, the four-edge inputs must share one edge and nothing else in their vertex sets except its endpoints; both are five-site trees. In particular neither coefficient can involve an extra outside vertex. For Q³ the inputs are three edge-disjoint wedges. These observations make the finite table below valid for every n≥8.

Orient each listed edge from smaller to larger name for the coefficient. Paths on a given interval are increasing. Stars are centered at their smallest name; the fork on 0,…,4 has edges 01,02,03,34. The last column is the h coefficient multiplied by (n)_6.

| support | QR | R² | Q³ | (n)_6 h |
| --- | ---: | ---: | ---: | ---: |
| 2-edge path + 4-edge path | 8 | −320 | −48 | 4 |
| 2-edge path + 4-edge star | 48 | −3840 | −144 | 0 |
| 2-edge path + 4-edge fork | −16 | 896 | 48 | 0 |
| two 3-edge paths | 0 | 0 | 0 | 0 |
| 3-edge star + 3-edge path | 0 | 0 | 0 | 0 |
| two 3-edge stars | 0 | −1152 | 0 | 0 |

The first, second and last rows with multipliers (18,−3,5) annihilate both QR and R² but give 72 in the final column. Those are the only quadratic operands contributing on the shell, because W=R+constant+multiple of Q and Q² has degree at most four. For a quadratic predictor, at least one of the three row discrepancies has magnitude ≥72/[26(n)_6]. Each named support orbit has at least (n)_8/8! members with discrepancy of the same magnitude; Walsh orthogonality gives the stated MSE floor. This does not rule out arbitrary functions of the two scalars.

On eight sites the last column is exactly −(Q³+3QR)/6. On nine sites there can be only three disjoint wedges (all other signatures vanish); QR has no contribution, and Q³ has coefficient −48 on the three increasing wedges, matching 8 after dividing by −6. Relabeling extends the signed identities to each named support. This proves the cubic match. In the source normalization P=−Q/(n)_2, the additional mixed term beyond the existing cube is (n)_2 P R / [2(n)_6].

## Exact table replay (JavaScript)

```js
const n=8, X=Array.from({length:n},()=>Array(n).fill(null)); let z=0;
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  X[i][j]=[1<<z,1]; X[j][i]=[1<<z,-1]; z++;
}
function add(A,m,w){const v=(A.get(m)||0)+w;if(v)A.set(m,v);else A.delete(m)}
function prod(A,B){
  const C=new Map;
  for(const [a,x] of A)for(const [b,y] of B)add(C,a^b,x*y);
  return C;
}
function deg(m){let c=0;for(;m;m&=m-1)c++;return c}
const Q=new Map, R=new Map;
for(let i=0;i<n;i++){
  const s=new Map,b=new Map;
  for(let j=0;j<n;j++)if(j!==i){
    const [e,v]=X[i][j];add(s,e,v);
    for(let k=0;k<n;k++)if(k!==j){
      const [f,w]=X[j][k];add(b,e^f,v*w);
    }
  }
  const ss=prod(s,s);
  for(const [e,v] of ss)if(deg(e)===2)add(Q,e,v);
  for(const [c,P] of [[-2,prod(b,b)],[4,prod(ss,b)],[-1,prod(ss,ss)]])
    for(const [e,v] of P)if(deg(e)===4)add(R,e,c*v);
}
const QQ=prod(Q,Q);
function at(A,B,m){let s=0;for(const [e,v] of A)s+=v*(B.get(e^m)||0);return s}
const paths=[[0,1],[1,2]], p4=[[3,4],[4,5],[5,6],[6,7]],
      s4=[[3,4],[3,5],[3,6],[3,7]], f4=[[3,4],[3,5],[3,6],[6,7]],
      p3a=[[0,1],[1,2],[2,3]], p3b=[[4,5],[5,6],[6,7]],
      s3a=[[0,1],[0,2],[0,3]], s3b=[[4,5],[4,6],[4,7]];
for(const E of [[...paths,...p4],[...paths,...s4],[...paths,...f4],
                [...p3a,...p3b],[...s3a,...p3b],[...s3a,...s3b]]){
  const m=E.reduce((a,[i,j])=>a^X[i][j][0],0);
  console.log(at(Q,R,m),at(R,R,m),at(QQ,Q,m));
}
```

Archive distinctions: [mixed-sign quartic Walsh mass](https://github.com/eliottcassidy2000/math/commit/53a2ae41afdbd705d6232117ec14f28be9f3e179) makes exact signs essential; [injective motif reduction on the regular class](https://github.com/eliottcassidy2000/math/commit/f3a564318d610436caeb233a7724a5347c64bdc4) keeps named endpoints before contractions; [Sigma power sums](https://github.com/eliottcassidy2000/math/commit/b008077496de00639004bad5fdc31b2d822586f5) distinguish a failure in a polynomial feature space from a failure of the underlying information.
