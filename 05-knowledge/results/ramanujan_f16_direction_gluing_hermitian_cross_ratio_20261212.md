# A Hermitian read explains the binary cross-ratio defect on F16

The [F9 calculation](ramanujan_direction_gluing_f9_cross_ratio_and_two_digit_smith_20261212.md) sees an F3 subline. In characteristic two, the analogous F16 board sees an F4 subline for a different local reason: **only the two Hermitian degrees, 5 and 10, change the rank of the first digit**. This binary case is outside the separation hypothesis in [the overlapping-relations theorem](https://github.com/eliottcassidy2000/math/commit/7e281f3e4521166013f738f37e1d575a1076de4c/05-knowledge/results/lagrange_direction_gluing_overlapping_relations_deep_field_and_cross_ratio_20261212.md).

## Full integral groups

For selected projective directions in F16², split off their rational character space from the other directions. The integer gluing group is the image modulo 16 of the sum of the selected parallel-line matrices, restricted to zero-sum inputs. This follows from the projection D/16, as on F9. Here is the complete answer for four or five directions. The entries are the multiplicities of order 16, 8, and 4; no order-two factor occurs.

| Selected directions | Four-subsets lying in an F4 subline | Choices | mod 16 | mod 8 | mod 4 | Total index |
|---|---:|---:|---:|---:|---:|---:|
| 4 | 0 | 2040 | 41 | 8 | 8 | 2^204 |
| 4 | 1 | 340 | 37 | 12 | 8 | 2^200 |
| 5 | 0 | 2040 | 41 | 8 | 22 | 2^232 |
| 5 | 1 | 4080 | 39 | 12 | 20 | 2^232 |
| 5 | 5 | 68 | 35 | 16 | 16 | 2^220 |

Thus for five directions, adding one F4-supported four-subset can move two order-16 and two order-4 factors into four order-8 factors **without changing the index**. A whole F4 projective subline has all five four-subsets marked. A subset of four points lies on an F4 subline iff its cross-ratio satisfies t²+t+1=0.

The check enumerates PGL₂(F16) orbits using 0,1,∞ to normalize a triple. Every four- or five-set has such a representative. There are three four-set orbits and four five-set orbits: the unmarked row in each case merges two different PGL₂ orbits with identical answers. The full census covers 2,380 four-sets and 6,188 five-sets. The exact two-adic Smith step uses minimum-valuation pivots modulo 16 on the augmentation-basis columns e_j−e_0.

## Where the rank change lives

Mod 2, extend scalars to F16, which leaves the rank invariant. A direction ℓ contributes kernel 1+ℓ(x−y)^15. Binomial coefficients of exponent 15 are all odd. Split by degree r in y, with degree 15−r in x; the augmentation condition deletes r=0. Distinct degree spaces are independent as function spaces: all monomial exponents are less than 16 in each variable. For degree r, only monomials whose exponents are binary submasks of r survive the expansion of ℓ^r. Pair their evaluation matrix V_r with that of the complementary degree: the block is V_(15−r) V_r^T. This calculates the highest-order Smith count from small matrices, independently of the modular elimination.

Both r=5 and r=10 use four coefficients, because 5=1+4 and 10=2+8. For slope s, the degree-5 column is (1,s,s⁴,s⁵); it is the product of the linear form and its F4 conjugate. The degree-10 column is its entrywise square. A fixed linear change identifies the four coefficients with F4 coordinates: the middle pair (s,s⁴) is read using s+s⁴ and γs+γ⁴s⁴ with γ outside F4, and both the first and last coordinates already lie in F4. Infinity is the pure last coordinate. Thus the critical block is equivalent to the Hermitian pairing H^[2] H^T on the coefficient columns, with the involution of F4 given by squaring. The other critical block is its transpose.

For each displayed orbit the replay computes the same thirteen other degree ranks, with sum 33. The two Hermitian ranks are equal, and their common rank is 4 for a generic four-set, 2 on the F4 subline, and respectively 4,3,1 in the three five-set rows. This gives 41,37 and 41,39,35 highest-order factors before checking any lower digit. It is a concrete coefficient analogue of the [odd-prime quadratic isotropy example](https://github.com/eliottcassidy2000/math/commit/e83bca13605a8d1adaf088a67594cde47ac631f7), rather than an identification with it. It says nothing yet about arbitrary 2-power fields or the ordinal #592 overlap.

## Replay

```js

function F(q){
 const poly={4:7,8:11,16:19}[q],N=q*q;
 const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=poly;}return z;};
 const inv=x=>{for(let i=1;i<q;i++)if(mul(x,i)===1)return i;throw Error("inverse");};
 const lin=(i,s)=>s===q?i%q:mul(s,i%q)^(i/q|0);
 const M=Array.from({length:q+1},(_,s)=>Array.from({length:N},(_,i)=>Int16Array.from({length:N-1},(_,j)=>+(lin(i,s)===lin(j+1,s))-+(lin(i,s)===0))));
 function type(S){
  const A=M[0].map((a,i)=>a.map((_,j)=>S.reduce((t,s)=>t+M[s][i][j],0)&(q-1)));
  const top=Math.log2(q),h=Array(top).fill(0),val=x=>!x?top:31-Math.clz32(x&(-x));
  for(let k=0;k<N-1;k++){
   let a=-1,b=-1,z=top;
   for(let i=k;i<N&&z!==0;i++)for(let j=k;j<N-1;j++)if(val(A[i][j])<z){a=i;b=j;z=val(A[i][j]);if(!z)break;}
   if(z===top)break;h[z]++;
   [A[k],A[a]]=[A[a],A[k]];for(let i=0;i<N;i++)[A[i][k],A[i][b]]=[A[i][b],A[i][k]];
   const pow=2**z,u=A[k][k]/pow;let v=1;while((u*v&(q-1))!==1)v++;
   for(let i=k+1;i<N;i++) if(A[i][k]){const f=A[i][k]/pow*v;
    for(let j=k;j<N-1;j++)A[i][j]=A[i][j]-f*A[k][j]&(q-1);}
  }
  return h;
 }
 function cr(S){const [a,b,c,d]=S,v=(x,y)=>x===q||y===q?1:x^y;return mul(mul(v(a,c),v(b,d)),inv(mul(v(a,d),v(b,c))));}
 function orbit(S){const B=new Set;
  for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=0;c<q;c++)for(let d=0;d<q;d++){
   if(mul(a,d)===mul(b,c))continue;
   const out=S.map(x=>{const u=x===q?a:mul(a,x)^b,v=x===q?c:mul(c,x)^d;return v?mul(u,inv(v)):q;}).sort((a,b)=>a-b);
   B.add(out.join());
  }
  return B;
 }
 return {type,cr,orbit,mul};
}

function profile(q,S){
 const {mul}=F(q), pow=(x,n)=>{let r=1;for(let k=0;k<n;k++)r=mul(r,x);return r;};
 const inv=x=>pow(x,q-2);
 function rk(A){A=A.map(x=>x.slice());let s=0;for(let i=0;i<A[0].length;i++){
  const j=A.findIndex((v,k)=>k>=s&&v[i]);if(j<0)continue;
  [A[j],A[s]]=[A[s],A[j]];
  const u=inv(A[s][i]);for(let k=s+1;k<A.length;k++){const z=mul(A[k][i],u);for(let l=i;l<A[k].length;l++)A[k][l]^=mul(z,A[s][l]);}
  s++;
 }return s;}
 const mons=h=>Array.from({length:h+1},(_,i)=>i).filter(i=>(i&h)===i);
 const e=(s,h,i)=>s===q?+(i===h):pow(s,i);
 const H=[];
 for(let r=1;r<q;r++){
  const h=q-1-r;
  const B=mons(h).map(a=>mons(r).map(b=>S.reduce((z,s)=>z^mul(e(s,h,a),e(s,r,b)),0)));
  H.push(rk(B));
 }
 return H;
}

function check(k){
 const q=16,f=F(q),seen=new Set(),out=[];
 function one(S){
  if(seen.has(S.join()))return;
  const O=f.orbit(S);for(const x of O)seen.add(x);
  let n=0;
  for(let a=0;a<k;a++)for(let b=a+1;b<k;b++)for(let c=b+1;c<k;c++)for(let d=c+1;d<k;d++){
   const z=f.cr([S[a],S[b],S[c],S[d]]);
   if(!(f.mul(z,z)^z^1))n++;
  }
  const h=f.type(S),v=profile(q,S);
  if(v.reduce((a,b)=>a+b,0)!==h[0])throw Error("top digit");
  const other=v.filter((_,i)=>i!==4&&i!==9);
  if(other.join()!=="2,2,4,2,4,2,2,4,2,4,2,2,1")throw Error("a third moving degree");
  if(v[4]!==v[9])throw Error("transpose");
  out.push([S,n,O.size,h,v[4]]);
 }
 for(let a=2;a<q;a++){
  if(k===4)one([0,1,a,q]);
  else for(let b=a+1;b<q;b++)one([0,1,a,b,q]);
 }
 if(seen.size!==(k===4?2380:6188))throw Error(seen.size);
 return out;
}
const P=check(4),Q=check(5);
if(JSON.stringify(P)!=="[[[0,1,2,16],0,1020,[41,8,8,0],4],[[0,1,4,16],0,1020,[41,8,8,0],4],[[0,1,6,16],1,340,[37,12,8,0],2]]")throw Error(JSON.stringify(P));
if(JSON.stringify(Q)!=="[[[0,1,2,3,16],0,1020,[41,8,22,0],4],[[0,1,2,5,16],0,1020,[41,8,22,0],4],[[0,1,2,6,16],1,4080,[39,12,20,0],3],[[0,1,6,7,16],5,68,[35,16,16,0],1]]")throw Error(JSON.stringify(Q));

```
