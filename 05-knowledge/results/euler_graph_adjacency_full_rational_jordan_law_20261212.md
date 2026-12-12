# The probability of every rational Jordan type of a labeled graph

This extends [the individual nilpotent shape law](hadamard_graph_nilpotent_jordan_shape_probability_20261212.md) to all rational elementary divisors of a loopless symmetric adjacency modulo two. In particular, the possible similarity types of the adjacency itself (not its square) have a short test:

1. For the zero primary, every even chain length has even multiplicity.
2. In each nonzero primary, every odd chain length has even multiplicity.
3. For positive order there must be either a zero primary or at least one nonzero primary chain of length at least two.

The third clause excludes invertible semisimple adjacencies even when all primary multiplicities have the required parity. It is the cost of returning from an alternating bilinear geometry to the labeled dot-product basis.

## Exact weight of every shape

In a primary of an irreducible p use K=F_(2^deg p), q=|K|, chain multiplicities m_l, individual lengths l_i, dimensions D=sum l_i and C=sum_(i<j) min(l_i,l_j). Let E_q(m) and F_q(m) be the counts of nonsingular alternating and all nonsingular symmetric m-by-m matrices over K. At size zero both are one. Then E_q is zero for odd size, and for even size |GL|/|Sp|. Add |GL|/|O| for the nonalternating forms at positive m. Here |O|=|Sp_(m-1)| at odd m, or q^(m-1)|Sp_(m-2)| at positive even m, by choosing a norm-one companion to the characteristic vector and then a symplectic isometry.

Call a length l symmetric-top if l is odd at p=X or l is even at p!=X. Set s_l=ceil(l/2) at p=X and floor(l/2) at p!=X. Define the following three counts for this primary:

    M_p = q^(D+2C-sum m_l²) product_l |GL_(m_l)(q)|
    T_p = q^(C-sum binom(m_l,2)) product_l E_q(m_l)
    B_p = q^(C+sum_l m_l*s_l - sum_l b_l) product_l W_l
    b_l = binom(m_l,2) + m_l       on a symmetric top
          binom(m_l,2)             otherwise
    W_l = F_q(m_l) on a symmetric top, E_q(m_l) otherwise.

The exact number of graphs of this rational type in the prescribed n-vertex basis is

    |O_n(F2)| * (product_p B_p - product_p T_p) / product_p M_p.

Divide by 2^binom(n,2) for probability. For n=0 use the single empty graph separately.

## Why the parity test flips between zero and nonzero

Fix one rational matrix A of the requested type and vary the symmetric nondegenerate bilinear form b for which A is self-adjoint and b(-,A-) is alternating. Primary pieces are orthogonal. On a primary, its semisimple part is multiplication by a scalar lambda in K (take a sufficiently large Frobenius power of A that kills its nilpotent part and fixes K). The trace pairing identifies invariant F2 forms with invariant K forms. Alternation descends and ascends: scaling both arguments reads all scalar multiples of a diagonal value under the trace. Write N=A-lambda.

At zero, for a chain generator x the moments b(x,N^j x) vanish for odd j. The forms for even j remain free: the odd condition is precisely alternation of b(-,A-) on the chain, and off-chain cross terms cancel on taking diagonals. At nonzero, instead work with g=b(-,A-). Since A is invertible this is a bijection between the compatible b and nonsingular alternating invariant g, setting b=g(-,A^-1-). Now the even self-moments g(x,N^(2j)x) vanish and the odd ones are free. In either model each distinct pair of chains has min(l_i,l_j) free cross moments. Every equal-length top block must be nonsingular; the usual leading-coefficient triangular test on the module modulo N proves this is sufficient. Its diagonal is allowed exactly when the top self-moment at exponent l-1 is free. Counting the dimensions of these top blocks and the free lower moments gives B_p.

If b itself must additionally be alternating, both its even and odd power forms are alternating, and under A or A^-1 every corresponding moment of g is alternating as well. Thus all self-moments vanish, giving T_p. The ordinary module centralizer gives M_p by the same leading-block triangular test. Globally a compatible b is the fixed-basis dot-product type exactly when not all primary forms are alternating. Counting pairs of a rational canonical conjugate and a compatible nonalternating b, then dividing by the number |GL_n|/|O_n| of such forms, proves the formula.

The parity constraints are exactly nonvanishing of the top counts. If they hold, a nonalternating b can be made whenever some primary admits a free self-moment (then either choose a nonalternating symmetric top or change a lower moment). There is such a moment for any zero primary, or for any nonzero chain of length at least two. If neither occurs, all forms must be alternating, proving the extra condition.

## Exact replay through six labels

This checks the graph count for every possible rational type, including the unrealized types. The numbers of types tested are 2,6,14,34,74,166 at n=1,...,6. The positive types number 1,2,4,9,14,29.

```js
const deg=p=>31-Math.clz32(p);
function rem(p,f){while(p&&deg(p)>=deg(f))p^=f<<(deg(p)-deg(f));return p;}
function irreducibles(n){
 const L=[];
 for(let p=2;p<1<<(n+1);p++){
  if(deg(p)>n)break;
  if(!L.some(f=>2*deg(f)<=deg(p)&&rem(p,f)===0))L.push(p);
 }
 return L;
}
function product(A,B){return A.map(a=>{let z=0;for(let i=0;i<B.length;i++)if(a>>i&1)z^=B[i];return z;});}
function rank(A){A=A.slice();let r=0;for(let j=0;j<A.length;j++){let i=r;while(i<A.length&&!(A[i]>>j&1))i++;if(i===A.length)continue;[A[i],A[r]]=[A[r],A[i]];for(let k=r+1;k<A.length;k++)if(A[k]>>j&1)A[k]^=A[r];r++;}return r;}
function evalp(A,p){
 let Q=A.map((_,j)=>1<<j);
 for(let i=deg(p)-1;i>=0;i--){Q=product(Q,A);if(p>>i&1)for(let j=0;j<Q.length;j++)Q[j]^=1<<j;}
 return Q;
}
function data(A,P){
 const n=A.length,T=[];let taken=0;
 for(const p of P){
  const e=deg(p), B=evalp(A,p);let Q=B,t=n-rank(Q);if(!t)continue;
  let del=[t/e];
  for(let k=2;;k++){Q=product(Q,B);const u=n-rank(Q);del.push((u-t)/e);if(u===t)break;t=u;}
  let m=del.slice(0,-1).map((x,i)=>x-del[i+1]);T.push(p+':'+m.join(','));taken+=t;if(taken===n)break;
 }
 return T.join(';');
}

const pw=(q,a)=>BigInt(q)**BigInt(a);
function gl(q,m){let x=pw(q,m*(m-1)/2);for(let j=1;j<=m;j++)x*=pw(q,j)-1n;return x;}
function sp(q,m){if(m%2)throw Error("symplectic dimension");let x=pw(q,(m/2)**2);for(let j=1;j<=m/2;j++)x*=pw(q,2*j)-1n;return x;}
function ort(q,m){if(!m)return 1n;return m%2?sp(q,m-1):pw(q,m-1)*sp(q,m-2);}
function ec(q,m){return m%2?0n:gl(q,m)/sp(q,m);}
function form(q,m){return ec(q,m)+(m?gl(q,m)/ort(q,m):0n);}
function part(p,a){
 const q=1<<deg(p);let C=0,D=0,P=0,F=0,S=0,R=0,A=1n,T=1n,G=1n;
 for(let j=0;j<a.length;j++){
  const l=j+1,m=a[j],b=m*(m-1)/2, top=((l%2===1)===(p===2));
  D+=l*m;P+=m*m;C+=l*b;for(let i=0;i<j;i++)C+=m*a[i]*(i+1);
  F+=b;S+=m*(p===2?Math.ceil(l/2):Math.floor(l/2));R+=b+(top?m:0);
  A*=top?form(q,m):ec(q,m);T*=ec(q,m);G*=gl(q,m);
 }
 return [A?A*pw(q,C+S-R):0n,T?T*pw(q,C-F):0n,G*pw(q,D+2*C-P)];
}
function count(n,shape){
 let A=1n,T=1n,G=1n;
 for(const z of shape.split(';')){
  const [p,s]=z.split(':');const [a,t,g]=part(+p,s.split(',').map(Number));
  A*=a;T*=t;G*=g;
 }
 const num=ort(2,n)*(A-T);
 if(num%G)throw Error([n,shape,String(num),String(G)]);
 return num/G;
}
for(let n=1;n<=6;n++){
 const P=irreducibles(n), es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)es.push([i,j]);
 const got=new Map();
 for(let t=0;t<1<<es.length;t++){
  const X=Array(n).fill(0);es.forEach(([i,j],k)=>{if(t>>k&1){X[i]|=1<<j;X[j]|=1<<i;}});
  const s=data(X,P);got.set(s,(got.get(s)||0n)+1n);
 }
 let checked=0;
 function rec(i,left,z){
  if(!left){const s=z.join(';'),real=got.get(s)||0n,pred=count(n,s);if(real!==pred)throw Error([n,s,String(real),String(pred)]);checked++;return;}
  if(i===P.length)return;
  rec(i+1,left,z);
  const p=P[i],e=deg(p),v=Array(left/e|0).fill(0);
  function fill(j,L){if(j===v.length){if(L===left)return;const w=v.slice();while(!w.at(-1))w.pop();rec(i+1,L,[...z,p+':'+w.join(',')]);return;}
  for(let t=0;t*(j+1)*e<=L;t++){v[j]=t;fill(j+1,L-t*(j+1)*e);}
  }
  fill(0,left);
 }
 rec(0,n,[]);console.log({n,checked,realized:got.size});
}

```
