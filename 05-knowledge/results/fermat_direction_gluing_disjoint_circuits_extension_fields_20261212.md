# Extension fields erase the ternary exception for disjoint direction circuits

Let q=p^f with p odd and f≥2, B=F_q^d with d≥2, and let S contain k≥1 distinct projective directions in the dual. Assume their matroid is a direct sum of r circuits and independent singletons, each circuit having size at least three. This means the spans of these blocks form a direct sum. It includes one circuit with any number of independent extra directions, and disjoint independent circuit blocks of arbitrary sizes. On the zero-sum integral board lattice, split the rational space into the Fourier wings of S and their complement. The quotient by the sum of the integral intersections is
```
E = f(d−1), m = k(q−1), C_j = Z/p^j (C_0 trivial)
C_E^(m−k+1−2rf) + C_(E−f)^(k−1) + C_(E−1)^(2rf).
```
In particular over F9 there is no analogue of [the prime-field exception for the one-circuit case](fermat_direction_gluing_one_circuit_exact_prime_smith_20261212.md). For four directions on F9³, a three-circuit plus a singleton gives exactly the same Smith factors as a four-circuit: 25 of order 81, four of order 27, and three of order 9. Over F9⁴ two independent triangle circuits give 35 of order 729, eight of order 243, and five of order 81. The theorem does not cover overlapping dependencies such as the balanced F9 plane systems.

## Proof by separating relations in the marginals from relations in synthesis

Choose coordinates and representatives so that in each circuit the last linear form equals the sum of the others, and singleton forms are separate coordinates. Use notation I for the integral zero-sum profiles on F_q, M=I^k, U for the board-to-fiber sums, and T for synthesis, the sum of the pulled-back profiles. Put n=q^(d−1)=p^E. The normalized map TU/n is the rational orthogonal projection to the selected wings because distinct direction pairs have uniform fibers. The requested quotient is the image of TU mod n.

A character of M into Q/Z is a tuple of functions on F_q explicitly normalized to vanish at zero. Assigning the phased sum of those functions to each point minus the origin describes the whole annihilator of U. For one circuit, restriction to one nonzero coordinate determines every ordinary function by the final one, and restriction to two coordinates imposes Cauchy's relation. Independent blocks separate by restricting to one block at a time. Therefore U(L) is specified by r independent F_q first-moment conditions H_j(v)=0, where H_j(v) is Σ_t t times the final profile minus the corresponding sum from the ordinary profiles. This follows by pairing each moment with all additive characters Tr(a·)/p of F_q. It has index p^(rf) and contains pM. Modulo n, the marginal image has m−rf factors of exponent E and rf factors of exponent E−1.

Synthesis relations over Z/n are a tuple of constant functions with constant sum zero, together with one arbitrary additive function F_q→Z/n for each circuit, attached with the signs forced above. This is again the one-coordinate and two-coordinate Cauchy test. Each constant has to lie in the q-torsion, while the additive functions lie in p-torsion and sum to zero over the field (pair t with −t). Thus the constant directions contribute k−1 kernel factors of order q, and the additive directions contribute rf of order p.

To locate these kernel factors in the marginal image rather than merely count them, use primitive representatives modulo p before multiplying by the appropriate powers of p. For constants use the zero-sum lattice lifts with constant value on the q−1 nonzero labels. Their mod-p profiles are genuinely constant on all q labels, and their moments vanish because Σ t=0. For additive directions use the profiles Tr(at) with their circuit signs. Their moments vanish as well: every sum Σ_(t in F_q) t^(p^j+1) is zero, since 0<p^j+1<q−1 for odd p, f≥2 and 0≤j<f. Constant and additive directions are independent in M/pM (the additive profiles vanish at zero; disjoint blocks are separate). They lie in the kernel of the rf marginal conditions, so extend their joint list to a basis of that kernel and then lift to a p-adic basis of M. In that basis each of the k−1 constant directions shortens a long factor by f digits. Each of the rf additive directions shortens a different long factor by one digit, joining the rf already-short factors of the marginal image. This gives the displayed group without a Smith computation on the full board.

The p=3, f=1 contrast comes precisely from the failed inequality at exponent 2. This is a finite integral dictionary, not an absolute shtuka or an ordinal partition theorem.

## Independent modular board replay

Use only the additive-coordinate presentation F_(p²)≅F_p² to enumerate points. Generate the marginal image by modular elimination on point-minus-origin columns, then synthesize the retained generators on every board point and eliminate again. This does not assume the first-moment classification or the trace pairing. Eight boards include F9⁴, F25² and F49².
```js
const mod=(a,n)=>(a%n+n)%n;
function calc(p,d,parts,lone){
 const q=p*p,N=q**d,n=N/q,E=2*(d-1);
 function add(x,y){return (x%p+y%p)%p+p*((Math.floor(x/p)+Math.floor(y/p))%p);}
 const P=Array.from({length:N},(_,x)=>{
  const a=Array.from({length:d},(_,i)=>Math.floor(x/q**i)%q);
  const out=[];let off=0;
  for(const s of parts){const block=a.slice(off,off+s-1);out.push(...block,block.reduce(add,0));off+=s-1;}
  return out.concat(a.slice(off,off+lone));
 });
 const k=P[0].length,m=k*(q-1);
 const A=P.slice(1).map(u=>{const f=new Int32Array(m);u.forEach((v,i)=>{if(v)f[i*(q-1)+v-1]=1});return f;});
 const inv=(a,b)=>{let x=a,y=b,u=1,v=0;while(y){const t=Math.floor(x/y);[x,y]=[y,x-t*y];[u,v]=[v,u-t*v];}if(x!==1)throw Error("not a unit");return mod(u,b);};
 // Retain an image-generating subset after column elimination. Rows of A are columns of B.
 let r=0;const order=Array.from({length:m},(_,i)=>i);
 for(;r<m;r++){
  let a=-1,b=-1,h=n;
  search:for(let i=r;i<A.length;i++)for(let j=r;j<m;j++){
   let v=A[i][order[j]];if(!v)continue;
   let f=1;while(v%p===0){v/=p;f*=p}
   if(f<h){a=i;b=j;h=f;if(f===1)break search;}
  }
  if(a<0)break;
  [A[a],A[r]]=[A[r],A[a]];[order[b],order[r]]=[order[r],order[b]];
  const c=order[r],v=inv(A[r][c]/h,n/h);
  for(let i=r+1;i<A.length;i++)if(A[i][c]){
   const f=(A[i][c]/h*v)%(n/h);
   for(let j=r;j<m;j++){const j0=order[j];A[i][j0]=mod(A[i][j0]-f*A[r][j0],n);}
  }
 }
 const wings=A.slice(0,r).map(f=>Array.from({length:k},(_,i)=>{
  const a=Array.from(f.slice(i*(q-1),(i+1)*(q-1)));return [mod(-a.reduce((x,y)=>x+y,0),n),...a];
 }));
 const B=P.map(x=>Int32Array.from(wings,f=>mod(x.reduce((s,t,i)=>s+f[i][t],0),n)));
 const ct=Array(E+1).fill(0);
 for(let u=0;u<r;u++){
  let a=-1,b=-1,v=E;
  fire:for(let i=u;i<N;i++)for(let j=u;j<r;j++){
    let x=B[i][j];if(!x)continue;
    let w=0;while(x%p===0){w++;x/=p;}
    if(w<v){[a,b,v]=[i,j,w];if(!w)break fire;}
  }
  if(a<0)break;
  ct[E-v]++;[B[a],B[u]]=[B[u],B[a]];
  for(let i=u;i<N;i++)[B[i][b],B[i][u]]=[B[i][u],B[i][b]];
  const h=p**v,y=inv(B[u][u]/h,n/h);
  for(let i=u+1;i<N;i++)if(B[i][u]){
   const z=(B[i][u]/h*y)%(n/h);
   for(let j=u;j<r;j++)B[i][j]=mod(B[i][j]-z*B[u][j],n);
  }
 }
 const t=parts.length,w=Array(E+1).fill(0);
 w[E]=m-k+1-4*t;if(E>2)w[E-2]=k-1;w[E-1]=4*t;
 if(w.join()!==ct.join())throw Error(JSON.stringify({p,d,parts,lone,ct,w}));return ct;
}
for(const t of [[3,2,[3],0],[3,3,[3],0],[3,3,[3],1],[3,3,[4],0],[3,4,[3,3],0],[5,2,[3],0],[7,2,[3],0],[3,3,[],3]])console.log(t,calc(...t));
```
