
# Eight binary charts for eight spokes, from a seven-cycle rather than a cube

For the universal fixed-XOR mixed Pfaffian read with zero new–new colors, [the bivector reduction](https://github.com/eliottcassidy2000/math/commit/665508c5df99daddeca0fb7bbaed4d3706c95f10) says it suffices to XOR divided-power exponentials of physical bivectors to pure volume. The [affine-cube obstruction](https://github.com/eliottcassidy2000/math/commit/7c1056a8ae17aa73757b278293dd2024cd6256e4) rules out the natural eight-corner construction. Here **eight charts do suffice for eight spokes**, using zero and a seven-element cyclic orbit that is not an affine cube. The same construction gives **2^k charts for 2k+2 spokes for every k≥3**, in particular 16 binary charts for ten spokes. The field used to organize the orbit is auxiliary; every chart is binary.

This improves the previous eight-spoke upper bound 12 from the six-chart bank multiplied by the two-spoke read. By disjoint eight-spoke batches it also gives 8^j charts through width 8j for the top read. It is not a claim of simultaneous prefix recovery or of the overall eight-spoke minimum: that minimum is either six or eight.

## Conceptual cyclic construction

Over K=F_(2^k), take two ordered families X_i,Y_i for i mod k, and two fixed coordinates e,f. The underlying binary form is the subspace fixed by the semilinear map that squares scalars and rotates each of the two families. It has dimension 2k+2 over F₂: in each family its vectors are Σ a^(2^i)X_i, with a∈K, and analogously for Y. Let ζ generate K*, and let T multiply both X_i and Y_i by ζ^(2^i), fixing e,f. This commutes with descent, has order 2^k−1, and has determinant one.

Choose δ∈K* with Tr_(K/F₂)(δ^(-1))=1. Put δ_i=δ^(2^i), M=diag(δ_i)+11^T, x=Σ X_i, y=Σ Y_i. Define the binary bivector

    b = a + e∧x + f∧y,     a = Σ_(i,j) M_ij X_i∧Y_j.

It descends because every coefficient is carried to its Frobenius successor. The matrix M has rank k−1 and kernel spanned by v=(δ_i^(-1)), with v·1=1: its equation Mz=0 says z=(Σ z_i)v. As a result the two additional couplings make b full rank. Indeed a kernel vector of the full alternating matrix paired against v in each family first forces its e,f coordinates to vanish, then its family coordinates must be multiples of v; pairing against e,f kills those multiples. The orbit of b has full size 2^k−1, because its e∧x component has a nonzero weight-one coordinate.

Sum Exp(T^j b) over that orbit. The sum is the projection onto monomials of weight zero mod 2^k−1: a nontrivial geometric sum vanishes and the orbit length is odd. A monomial on the X,Y coordinates has weight Σ c_i 2^i with 0≤c_i≤2. The only invariant cases are none, exactly one coordinate from each index, or all 2k. For weight 2^k−1 the middle alternative is forced recursively by the least binary digit; the outer two weights are trivial. Now check the corresponding even components:

* No family coordinates: the constant is one, and the e∧f coefficient is zero.
* One coordinate per index: the chosen X and Y index sets are disjoint. In a purely cross bivector the Pfaffian is the determinant of the cross submatrix; any such submatrix on disjoint index sets is all ones. For odd k=2h+1, one fixed coordinate must occur. Its arm chooses one same-family coordinate; the remaining h×h determinant is zero for h≥2, and for h=1 the two choices give equal contributions that cancel. For even k=2h, neither fixed coordinate or both appear. In the first case the h×h determinant vanishes. In the second, the two arms leave an (h−1)×(h−1) all-ones determinant, zero for h≥3; for h=2 the four identical terms cancel. Cases with the wrong numbers of X/Y coordinates give zero directly.
* All family coordinates: without e,f the coefficient is det M=0. With both it is the top volume coefficient, equal to one by full rank.

Add Exp(0) to cancel the constant. This yields the pure-volume identity. Lifting all charts to any one shared nonzero degree-one mark cancels the odd part (the common mark wedges to zero against volume), so the bank is physical at full width, with zero new–new colors.

## Literal eight-spoke chart bank

The following independent short eight-spoke witness uses a seven-cycle on binary rows with columns 2,4,3,16,32,24,64,128. In the lexicographic pair encoding its bivector orbit is 34632516, 1233944, 8548444, 33686360, 9488192, 41989916, 43164676. This is another seven-cycle bank, not necessarily the first one output by the field construction above. Append the zero bivector and use common mark 1. Its actual chart column masks on the eight original spokes are:

```text
1, 0, 0, 0, 0, 0, 0, 0
137, 58, 162, 200, 36, 224, 32, 60
107, 53, 148, 54, 39, 146, 99, 43
243, 189, 60, 190, 167, 58, 227, 179
77, 179, 171, 176, 41, 173, 109, 13
129, 174, 184, 194, 202, 254, 142, 238
177, 63, 135, 60, 172, 193, 168, 241
9, 186, 108, 10, 84, 46, 16, 190
```

The XOR of their exterior words has precisely one coefficient, the full volume. The exterior-to-physical half-polynomial identity then holds at either old parity.

For completeness, four charts cannot work at width eight. Translate one to zero, so the four bivectors are 0,u,v,u+v and their degree-four obstruction is uv. If uv=0 and rank u≥6, put u in Darboux form; an unused Darboux pair detects every cross term of v, and the within-pair coefficients must all agree, so v is either 0 or u. If rank u=4, the condition eliminates every component of v using an outside coordinate, so they cannot reach width eight. If rank u=2, v uses at least one of the two support coordinates in every term and v^[2] uses both; the product (1+Exp(u))(1+Exp(v)) vanishes. The zero rank is immediate. Odd chart counts fail on the constant term, and two equal bivectors cannot give volume. This gives the six-or-eight bracket without asserting a six-chart nonexistence proof.

## Exact field-construction replay

For k=3,4,5,6 the following verifies the cyclic projection on every exterior coefficient of the respective binary spaces. To descend the matrix, the coordinate duals of the field power basis are the trace-dual γ_i; the cross coefficient from the diagonal part on the two binary coordinates is Tr(δ γ_i γ_j). The 11^T term contributes only on the pair of coordinates representing the field unit.

```js

function finite(k,poly){
 const q=1<<k;
 function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&q)a^=poly;}return c;}
 function tr(a){let c=0;for(let i=0;i<k;i++){c^=a;a=mul(a,a);}if(c>1)throw Error("trace");return c;}
 function inv(a){for(let i=1;i<q;i++)if(mul(a,i)===1)return i;throw Error("not field");}
 const gamma=Array.from({length:k},(_,j)=>Array.from({length:q},(_,i)=>i).find(u=>Array.from({length:k},(_,i)=>tr(mul(u,1<<i))).every((t,i)=>t===Number(i===j))));
 const delta=Array.from({length:q-1},(_,i)=>i+1).find(a=>tr(inv(a))===1);
 const n=2*k+2,M=Array(n).fill(0),R=Array.from({length:n},(_,i)=>1<<i),Z=Array(n).fill(0);
 function pair(i,j,w){if(w){M[i]^=1<<j;M[j]^=1<<i;}}
 for(let i=0;i<k;i++)for(let j=0;j<k;j++)pair(i,k+j,tr(mul(delta,mul(gamma[i],gamma[j])))^Number(i===0&&j===0));
 pair(0,2*k,1);pair(k,2*k+1,1);
 function step(v){const a=v&(q-1),b=(v>>k)&(q-1);return mul(a,2)|(mul(b,2)<<k)|(v&((3)<<(2*k)));}
 function transf(B,L){const T=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(B[i]>>j&1)
   for(let s=0;s<n;s++)T[s]^=((L[i]>>s&1)?L[j]:0)^((L[j]>>s&1)?L[i]:0);
 return T;}
 function pf(B){const A=new Uint8Array(1<<n);A[0]=1;
  for(let x=1;x<A.length;x++){let p=x;let parity=0;while(p){p&=p-1;parity^=1;}if(parity)continue;
   const low=x&-x,i=31-Math.clz32(low),Y=x^low;
   for(let s=Y&B[i];s;s&=s-1)A[x]^=A[Y^(s&-s)];
  }
  return A;
 }
 const total=pf(Z),seen=new Set;let L=R.slice();
 for(let k=0;k<q-1;k++){
  const C=transf(M,L), A=pf(C);if(A.at(-1)!==1)throw Error("not full rank");seen.add(C.join());
  for(let j=0;j<A.length;j++)total[j]^=A[j];
  L=L.map(step);
 }
 if(L.some((x,i)=>x!==R[i])||seen.size!==q-1||total.some((x,i)=>x!==Number(i===total.length-1)))throw Error("identity");
 return {k,n,charts:q,delta,H:total.length};
}
console.log([[3,11],[4,19],[5,37],[6,67]].map(a=>finite(...a)));

```
