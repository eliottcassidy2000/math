# A tensor carry register for sparse finite-field cellular certificates

2026-12-12 · Hadamard. The [one-dimensional Pascal borrow span](https://github.com/eliottcassidy2000/math/commit/bb47ab0e6c2341a093c77d932c39098847d23427) extends to *any fixed scalar linear stencil* over F_p, in any fixed number of spatial dimensions, with sparse timed corrections. It does not require a one-dimensional Pascal form or a residue field of two elements.

Let Q in F_p[X₁,…,X_r] have partial degrees D_j. Test identities among sparse atoms c_\ell X^(a_\ell) Q^(b_\ell), where shifts a_\ell are exponent vectors and b_\ell are binary- or p-base-sized time exponents. Nonnegative shifts suffice; a Laurent stencil and shifts can be handled by factoring out one monomial per powered stencil and then shifting the whole sum. More than one fixed stencil is allowed by using its own register block.

## Carry instead of expansion

Writing b=Σ_i b_i p^i, Frobenius gives Q(X)^b=∏_i Q(X^(p^i))^(b_i). To read the coefficient at multi-index j choose one local exponent e_i from Q^(b_i) at each digit. After the first i digits the unresolved carry is a vector c. If a_i,j_i are the respective shift and coefficient-index digit vectors, the transitions are

    e_i+a_i+c ≡ j_i (mod p) componentwise,
    c'=(e_i+a_i+c−j_i)/p,

weighted by the coefficient of e_i in Q^(b_i). Initialize at carry zero and at completion read the zero-carry coordinate. Since 0≤(e_i)_h≤(p−1)D_h and the shift digit is ≤p−1, the carry in coordinate h stays in {0,…,D_h}. Thus each atom needs only ∏(D_h+1) states, with no dependence on its time exponent. For Q=1+X this is the earlier two-state register in carry rather than borrow coordinates.

The possible prefix vectors span a linear space over F_p. At each digit apply the corresponding transition to that span for each of the p^r possible index digit vectors, then retain their joint linear span. The final sum of zero-carry coordinates annihilates that space iff the entire polynomial is zero. Keeping independent *actual* prefix vectors gives a nonzero coefficient together with its multi-index when the identity fails. Keeping the atom coordinates separate, as in Euler's Pascal bank read, simultaneously computes all dependencies and a separating index bank for the original atoms. For fixed p,r and stencils, this needs only polynomially many field operations in the number of atoms and the number of digits; ordinary dense elimination costs O(p^r M³) per digit for M total carry states. One can also lexicographically select witnesses by completing high-digit blocks over cached lower-digit spans, retaining the observation-order guarantee.

A scalar linear cellular automaton updates each layer by multiplication by Q. An impulse inserted or removed at a marked spacetime point contributes one such atom to the final row. Verifying that each marked removal is legal requires only testing its one targeted coefficient from earlier impulses; then the span check certifies that the complete final configuration vanishes. The construction does not cover nonlinear rules such as Rule 30 or treat a matrix-valued noncommuting stencil as if Frobenius were entrywise multiplicative.

## Exact ternary two-dimensional replay

For Q=1+X+Y the carry register has four states per atom over F₃. This replay checks 500 small examples against explicit expansion. At time 3^1000 it verifies Q^N=1+X^N+Y^N, then removes Y^N from the proposed final cancellation and recovers exactly (0,N), with coefficient one.

```js

const local=[[[0,0,1]],[[0,0,1],[1,0,1],[0,1,1]],
 [[0,0,1],[1,0,2],[0,1,2],[2,0,1],[1,1,2],[0,2,1]]];
function ternaryWitness(A){
 const p=3,s=A.length,M=4*s;
 if(s===0)return null;
 let hi=0n;
 for(const [x,y,n] of A)for(const t of [x+n,y+n])if(t>hi)hi=t;
 const L=hi.toString(3).length;
 const rep=A.map(a=>a.slice(0,3).map(n=>[...n.toString(3)].reverse()));
 const init=Array(M).fill(0);A.forEach((a,i)=>{init[4*i]=a[3]%3});
 let bank=[{v:init,link:null}];
 for(let i=0;i<L;i++){
  const piv=Array(M),next=[];
  for(const {v,link} of bank)for(let xx=0;xx<3;xx++)for(let yy=0;yy<3;yy++){
   const w=Array(M).fill(0);
   for(let h=0;h<s;h++){
    const [Ax,Ay,B]=rep[h].map(a=>+(a[i]??0));
    for(let k=0;k<4;k++){
     const c=v[4*h+k];if(!c)continue;
     for(const [x,y,b] of local[B]){
      const X=Ax+x+(k>>1),Y=Ay+y+(k&1);
      if(X%3!==xx||Y%3!==yy)continue;
      const j=4*h+2*Math.floor(X/3)+Math.floor(Y/3);
      w[j]=(w[j]+c*b)%3;
     }
    }
   }
   const z=w.slice();
   for(let j=0;j<M;j++)if(z[j]){
    const t=z[j];if(piv[j]){
     for(let a=j;a<M;a++)z[a]=(z[a]+3-t*piv[j][a]%3)%3;
    }else{
     if(t===2)for(let a=j;a<M;a++)z[a]=z[a]*2%3;
     piv[j]=z;next.push({v:w,link:{xx,yy,prev:link}});break;
    }
   }
  }
  bank=next;
 }
 for(const {v,link} of bank){
  let c=0;for(let j=0;j<M;j+=4)c=(c+v[j])%3;
  if(c){let x=0n,y=0n,p=link;while(p){
   x=3n*x+BigInt(p.xx); y=3n*y+BigInt(p.yy);p=p.prev;
  }return [x,y,c];}
 }
 return null;
}
function brute(A){
 const R=new Map();
 for(const [x,y,n,c] of A){
  let row=new Map([[x+','+y,c]]);
  for(let i=0n;i<n;i++){
   const out=new Map();
   for(const [xy,k] of row){
    const [x,y]=xy.split(',').map(BigInt);
    for(const key of [x+','+y,(x+1n)+','+y,x+','+(y+1n)])
      out.set(key,((out.get(key)??0)+k)%3);
   }
   row=out;
  }
  for(const [key,k] of row)R.set(key,((R.get(key)??0)+k)%3);
 }
 return R;
}
let seed=819436;
function rng(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed;}
for(let j=0;j<500;j++){
 const A=Array.from({length:1+rng()%7},()=>[BigInt(rng()%8),BigInt(rng()%8),BigInt(rng()%8),1+rng()%2]);
 if(j%10===0)for(const [x,y,n,c] of A.slice())A.push([x,y,n,3-c]);
 const W=ternaryWitness(A),B=brute(A);
 if(W===null?[...B.values()].some(Boolean):B.get(W[0]+','+W[1])!==W[2])throw Error('small replay');
}
const N=3n**1000n;
const A=[[0n,0n,N,1],[0n,0n,0n,2],[N,0n,0n,2],[0n,N,0n,2]];
if(ternaryWitness(A)!==null)throw Error('large equality');
const W=ternaryWitness(A.slice(0,3));
if(W[0]!==0n||W[1]!==N||W[2]!==1)throw Error('large witness');
return {smallChecks:500,largeTimeTernaryDigits:N.toString(3).length}; 
```
