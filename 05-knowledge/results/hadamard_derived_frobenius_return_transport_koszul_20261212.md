# Derived return phases: dimensions stabilize but their transport does not

[Fermat's shared-return minimum law](fermat_joint_frobenius_return_phase_dimension_20261212.md) computes the vectors satisfying all wrapped difference tests. The same finite geometry has an explicit description of **every Koszul homology grade, along with its inclusion and trace under wild coefficient extensions**. This is a finite derived comparison model, not an absolute shtuka.

## The derived slot

Use Fermat's notation: d=d0·ell with ell a p-power and p∤d0; g=gcd(d0,c_1,...,c_r); X_j=S_j−1; N_j a p-power; k_j=a_j N_j+b_j with 0<=b_j<N_j. Take the homological Koszul complex of the commuting operators X_j^(k_j) on the full phase grid. Its top homology is the simultaneous kernel, and its degree-zero homology is the quotient by the images.

On any tame Frobenius eigenspace outside the common fixed sector, one σ^(c_j)−1 is invertible, hence so is X_j. That Koszul sector is contractible. On the common sector write R=F_(q^g)[t]/t^ell with Frobenius σ^g=1+t and use the bounded spatial basis of
```
R[X_1,...,X_r]/(X_j^(N_j) − T_j),  T_j=(1+t)^(c_j/g)−1.
```
A chain associated to Koszul subset J with spatial monomial coordinate u belongs to the conserved residue i=u+Σ_(j∈J) k_j e_j mod N. The differential drops j from J and multiplies by X_j^(k_j), preserving i. In that slot its coefficient is multiplication by T_j^(a_j + 1_(i_j<b_j)), because the source residue in direction j is i_j−k_j mod N. Thus each conserved slot is literally an r-generator Koszul complex over one copy of R.

Let L be the minimum *untruncated* t-valuation of those r scalars (a zero scalar is valuation infinity; a zeroth power is one). Then the entire slot complex is isomorphic to the complex of [t^L,0,...,0], taking t^infinity=0. Indeed over the formal series ring choose a scalar of least valuation, divide every other scalar by it and clear those entries by invertible row operations on generators. This also works before truncation, so the same change of basis works at every wild length. In degree j, the homology is
```
(R/t^L) ^ binomial(r−1,j)   plus   ann_R(t^L) ^ binomial(r−1,j−1).
```
Each summand has the same Frobenius chain length min(ell,L). In particular all Jordan chain lengths in grade j are exactly the original slot lengths with multiplicity binomial(r,j), and over F_q the dimension is binomial(r,j) times Fermat's joint minimum dimension.

## Inclusion and trace go in opposite directions

Enlarge the coefficient degree by a p-power with d0 and twists fixed, so ell becomes ell'>ell and g is unchanged. Put delta=ell'−ell, lambda=min(ell,L), mu=min(ell',L), and a=max(0,mu−delta). In the single normal-basis coefficient chain, the subfield is exactly ker(t^ell)=t^delta R', so its inclusion is multiplication by t^delta up to a unit. The relative trace is projection R'→R up to a unit: followed by the inclusion it is the geometric operator sum of (1+t)^ell, which equals t^delta in characteristic p. For original coefficient degrees with a tame factor d0/g, that factor merely permutes the terms of the same trace sum. Both maps use the same spatial shift coordinates.

In the cokernel-type summand, inclusion has rank a and trace has rank lambda. In the annihilator-type summand, inclusion has rank lambda and trace has rank a. The first pair follows by multiplying the smaller quotient by t^delta, or reducing the larger quotient. For annihilators, inclusion injects, and projection of t^(ell'−mu) R' onto R has the displayed length. Consequently the two ranks on homology grade j in this slot are respectively
```
binomial(r−1,j) a + binomial(r−1,j−1) lambda,
binomial(r−1,j) lambda + binomial(r−1,j−1) a.
```
Sum over slots and multiply by g for F_q ranks. Real dimensions can stay the same while transport loses whole summands. For example the 2×2, k=(3,3), twists (σ,σ²) over F2 has dimensions (6,12,6) at coefficient degrees 4 and 8. Inclusion from degree 4 to 8 has ranks (0,6,6); relative trace back has ranks (6,6,0). A saturated degree-zero count need not survive inclusion at all.

This is a concrete comparison between forgetting through a quotient and preserving a marked simultaneous solution. It explains the opposite behavior even though both readings have the same size at every fixed slot.

## Literal replay

Wrapped shifts in cyclic normal-basis coordinates, independent binary elimination on the full Koszul differentials, and the literal inclusion and relative trace after doubling. 1,340 homology dimensions and 1,340 transport ranks checked across 220 small grids including tame pieces.
```js
const gd=(a,b)=>b?gd(b,a%b):a,bit=k=>1n<<BigInt(k),ind=x=>x.toString(2).length-1;
function lin(A,kernel=false){
 const B=new Map,K=[];
 A.forEach((x,i)=>{let a=kernel?bit(i):0n;while(x){const j=ind(x);if(B.has(j)){const [t,b]=B.get(j);x^=t;a^=b;}else{B.set(j,[x,a]);return;}}if(kernel)K.push(a);});
 return [B.size,K];
}
const two=(a)=>a&-a;
function choose(n,k){if(k<0||k>n)return 0;let z=1;for(let j=1;j<=k;j++)z=z*(n+1-j)/j;return z;}
function build(d,N,c,k){
 const r=N.length,W=N.reduce((a,b)=>a*b,1),V=W*d;
 let mul=1;const stride=N.map(x=>{const y=mul;mul*=x;return y;});
 const f=c.map((x,j)=>{
  const p=Array.from({length:V},(_,i)=>{const q=i%d,v=Math.floor(i/d),u=Math.floor(v/stride[j])%N[j];return u+1<N[j]?(v+stride[j])*d+q:(v-(N[j]-1)*stride[j])*d+(q+x)%d;});
  return p.map((_,i)=>{let y=bit(i);for(let j0=0;j0<k[j];j0++){let z=y;for(let u=y;u;u^=two(u))z^=bit(p[ind(two(u))]);y=z;}return y;});
 });
 const G=Array.from({length:r+1},()=>[]);for(let s=0;s<1<<r;s++)G[s.toString(2).replaceAll("0","").length].push(s);
 const D=G.map((Q,h)=>Q.flatMap(s=>Array.from({length:V},(_,i)=>{
  let z=0n;for(let u=s;u;u&=u-1){const b=u&-u,j=31-Math.clz32(b),where=G[h-1].indexOf(s^b);z^=f[j][i]<<BigInt(where*V);}return z;
 })));
 D.push([]);return {D,V,G};
}
let seed=7607, rnd=n=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n;};
let dims=0,maps=0;
for(let z=0;z<220;z++){
 const r=1+rnd(3),N=Array.from({length:r},()=>1+rnd(2)),c=N.map(()=>rnd(9)),k=N.map(x=>rnd(5*x+1)),d=1+rnd(6);
 const ell=d&-d,g=c.reduce(gd,d/ell),L=[],W=N.reduce((a,b)=>a*b,1);
 for(let a=0;a<W;a++){let ix=a,l=Infinity;for(let j=0;j<r;j++){const i=ix%N[j];ix=Math.floor(ix/N[j]);const p=Math.floor(k[j]/N[j])+ +(i<k[j]%N[j]);const u=p===0?0:c[j]===0?Infinity:(c[j]&-c[j])*p;l=Math.min(l,u);}L.push(l);}
 const A=build(d,N,c,k),B=build(2*d,N,c,k);
 const sr=A.D.map(x=>lin(x,true)),tr=B.D.map(x=>lin(x,true));
 function trace(x){let y=0n;for(let u=x;u;u^=two(u)){const i=ind(two(u)),j=Math.floor(i/(2*d))*d+(i%d);y^=bit(j);}return y;}
 function inclusion(x){let y=0n;for(let u=x;u;u^=two(u)){const i=ind(two(u)),j=2*(i-i%d)+i%d;y^=bit(j)^bit(j+d);}return y;}
 for(let j=0;j<=r;j++){
  const small=L.reduce((a,b)=>a+Math.min(b,ell),0),large=L.reduce((a,b)=>a+Math.min(b,2*ell),0);
  if(A.D[j].length-sr[j][0]-sr[j+1][0]!==g*choose(r,j)*small||B.D[j].length-tr[j][0]-tr[j+1][0]!==g*choose(r,j)*large)throw Error("dimension");
  const got=lin(B.D[j+1].concat(sr[j][1].map(inclusion)))[0]-tr[j+1][0];
  const survive=L.reduce((a,b)=>a+Math.max(0,Math.min(b,2*ell)-ell),0);
  const want=g*(choose(r-1,j)*survive+choose(r-1,j-1)*small);
  if(got!==want)throw Error(JSON.stringify({N,c,k,d,j,got,want}));
  const trgot=lin(A.D[j+1].concat(tr[j][1].map(trace)))[0]-sr[j+1][0];
  const trwant=g*(choose(r-1,j)*small+choose(r-1,j-1)*survive);
  if(trgot!==trwant)throw Error("trace rank");
  dims+=2;maps+=2;
 }
}
console.log({dims,maps});
```
