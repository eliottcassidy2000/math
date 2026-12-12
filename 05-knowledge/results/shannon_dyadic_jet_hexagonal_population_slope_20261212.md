# Hexagonal packing slopes for every even two-mark cutoff

December 12, 2026. Extends [Lagrange's cutoff-eight calculation](https://github.com/eliottcassidy2000/math/commit/923c3a60dab3307a7a819578f0078d54d84656c3) and [Ramanujan's boundary packing formulation](https://github.com/eliottcassidy2000/math/commit/ab3866b201f96577472591a7cf79235585944b18). Erdős and Lagrange independently found the dyadic slope and new certificates through 64; the nondyadic cyclic construction is below.

Let \(P=4k\) be a power of two, let \(D\ge P\) be a dyadic long cutoff, and take two marks of cutoff \(P\) and \(r\) square-zero marks. The algebra over \(\mathbb F_2\) has basis the monomials of total normalized weight \(<1\), with weights \(1/D,1/P,1/P,1/2,\ldots,1/2\). An admissible substitution embeds this algebra into \(\mathbb F_2[u]/(u^N)\).

The optimal **monomial** cutoff is
\[
N=D\bigl(3k^2r+O(k^2(\sqrt r+1))\bigr),
\]
with an absolute implied constant. The exact lower bound is \(N\ge D\max(3k^2r,\,2k(4k+1)+k(2k+1)r)\). At the certified nonlinear heights below, the **unrestricted** minimum is exactly \(D[2k(4k+1)+k(2k+1)r]\). Thus for these heights the linear penalty in units of \(D\) is \(k(k-1)\) per added mark, and the ratio of slopes is \(3k/(2k+1)\). The monomial statement holds at every height, with no search.

## Why the triangle consumes a hexagon

At normalized integer weight \(D-1\), the long mark fills any remainder. The pure short core has address triangle \(T_{4k-1}\), where \(T_m=\{(x,y):x,y\ge0,\ x+y\le m\}\). Each square-zero mark carries a translated copy of \(T_m\) for \(m=2k-1\); there are no words containing two such marks. Any admissible substitution sends a generator of cutoff \(J\) to order at least \(N/J\), so all top words lie in the last \(\lfloor N/D\rfloor\) coefficients. Linear independence gives the unrestricted lower bound.

In a monomial substitution, the common address map \(\phi:\mathbb Z^2\to\mathbb Z\) uses the short exponent offsets after subtracting \(D/P\) times the long exponent. Define
\[
S=\{0\le x,y\le 2k-1,\quad k-1\le x+y\le3k-2\}.
\]
The removed opposite corners have sizes \(k(k-1)/2\) and \(k(k+1)/2\); hence \(|S|=3k^2\). This is the odd-diameter hexagonal anticode shape (compare [Etzion, Schwartz and Vardy](https://arxiv.org/abs/math/0406246)). In the norm \(\|(x,y)\|=\max(|x|,|y|,|x+y|)\), we have \(S-S\subseteq T_m-T_m=\{\|v\|\le m\}\). The second equality follows by writing positive and negative coordinate parts separately: each part has coordinate sum at most \(m\) exactly when the norm is at most \(m\).

Thus \(\phi(S)\) has no collisions because \(\phi(T_m)\) has none, and the actual center differences that avoid collisions of \(T_m\)-translates also avoid collisions of \(S\)-translates. Moreover \(\operatorname{diam}\phi(S)\le\operatorname{diam}\phi(T_m)\). Align their minima once; all \(r\) shadow copies lie in the same physical top interval, even when some offsets are negative or the long exponent has rounding slack. This proves the geometric lower bound \(3k^2rD\).

For the upper bound use the lattice \(k\{(a,b):a\equiv b\pmod3\}\). Its index is \(3k^2\) and nonzero vectors have norm at least \(2k\), since no norm-one direction obeys the congruence. With \(L=3k\lceil\sqrt{r/3}\rceil\), the half-open square \([0,L)^2\) contains \(L^2/(3k^2)\) such centers. Choose any \(r\). Encode each coordinate pair by \(x+by\), with \(b=L+4k\), and offset the entire bank by \(1+(4k-1)b\) so it lies above the core. The projection is injective on all addressed points since \(0\le x<b\). All resulting short-address tags are in \([0,v)\) with \(v=L^2+O(kL+k^2)\). Using long exponent \(v\) and adding each tag to its nominal weighted exponent gives a monomial injection at \(N=Dv\). The short tags are nonnegative; distinct integer weights use disjoint \(v\)-blocks, and every word of weight at least \(D\) vanishes.

## Nonlinear certificates and lift

Write \(C=P(P+1)/2,\ H=(P/2)(P/2+1)/2,\ M=C+rH\). We certify two nested ranks for \(f_1=u,\ f_2=f\): the products \(u^i f^j\) with \(i+j<P\) form a basis mod \(u^C\), and those with \(i+j<P/2\) form a basis mod \(u^H\). Use the short jets \(f_1,f_2\) and square-zero tags with extra factors \(u^{C+jH}\), \(0\le j<r\). In the \(M\)-coefficient boundary block these give an invertible block-triangular matrix: the pure core has rank \(C\) in the first block, and each added mark has rank \(H\) in its own block. A smaller integer-weight layer uses a subset of these columns and stays independent in its own block, so all weights combine by triangular elimination even when a jet has a tail in later blocks. In the full substitution use long exponent \(M\), multiply each short jet by \(u^{DM/P}\) and each square-zero factor by \(u^{DM/2}\). The vanishing relations hold by order, and this gives the exact target \(DM\).

The certified heights are (P=8,16,32,64). For instance at (P=64), the exact nonlinear target is (D(2080+528r)), while monomial targets already cost at least (768Dr). The binary rank certificates below verify both heights directly; the geometry replay tests 88 packs and 10,072,683 ordered shadow pairs. No general existence claim for the optimal nonlinear jets at uncertified heights is needed for the monomial theorem.

```js
const masks={"8":"ca89c2896","16":"4827ad2796e8ab6119158868fca89c2896","32":"2c21a7615ba30ebac889a2d3a8dc2ec0243862a1127b5d24138c35ea78e62426363dbedd0eedff148ccdbf2e6aeb3c15494827ad2796e8ab6119158868fca89c2896","64":"3f8502ce644d2920ec407b148773da257ad783fedfa8d3ea7f6bd100ac31a70582f826cd42197e7dd70bfa56a06ca0b6bb352bebd740dd2f504e30fd5c6aa17500c4afb73372a0ee8a8538799ccbd93c1a69738ab71d1946928fb8dcd71548d6bff94df15ea3fc9207042d4ad708af9c9d9292c1369071a42c395336cdad9339869b175c6a6c49e48947b1cc90bfc0137f0f1ded0aec8534d3034a31f2e3d57381f3dbf5ab2dd0d337c0b1481cdd963c6d52671117baaee90e92549ac427e5da2b0b2c21a7615ba30ebac889a2d3a8dc2ec0243862a1127b5d24138c35ea78e62426363dbedd0eedff148ccdbf2e6aeb3c15494827ad2796e8ab6119158868fca89c2896"};
function rank(P,f){
 const N=P*(P+1)/2,mask=(1n<<BigInt(N))-1n, base=Array(N).fill(0n);
 const mul=(x,y)=>{let z=0n;while(y){if(y&1n)z^=x;y>>=1n;x<<=1n;}return z&mask;};
 let r=0,p=1n;
 for(let j=0;j<P;j++,p=mul(p,f))for(let i=0;i+j<P;i++){
  let x=(p<<BigInt(i))&mask;
  while(x){const l=x.toString(2).length-1;if(base[l])x^=base[l];else{base[l]=x;r++;break;}}
  if(!x)return r;
 }
 return r;
}

for(const [p,hex] of Object.entries(masks)){const P=Number(p), f=BigInt('0x'+hex);if(rank(P,f)!==P*(P+1)/2||rank(P/2,f)!==(P/2)*(P/2+1)/2)throw Error('jet rank '+P);}
const tri=m=>Array.from({length:m+1},(_,x)=>Array.from({length:m+1-x},(_,y)=>[x,y])).flat();
const norm=(x,y)=>Math.max(Math.abs(x),Math.abs(y),Math.abs(x+y));
let packs=0, shadows=0;
for(const k of [1,2,3,4,5,8,16,32]){
 const m=2*k-1,T=tri(m),S=[];
 for(let x=0;x<=m;x++)for(let y=0;y<=m;y++)if(x+y>=k-1&&x+y<=3*k-2)S.push([x,y]);
 if(S.length!==3*k*k)throw Error('shadow count');
 for(const [x,y] of S)for(const [a,b] of S) {
   if(norm(x-a,y-b)>m)throw Error('shadow diameter');
   if(Math.max(x-a,0)+Math.max(y-b,0)>m||Math.max(a-x,0)+Math.max(b-y,0)>m)throw Error('not a triangle difference');
   shadows++;
 }
 for(const r of [1,2,3,4,7,10,17,32,65,129,257]){
  const L=3*k*Math.ceil(Math.sqrt(r/3)), b=L+4*k, offset=(4*k-1)*b+1;
  let tags=[];for(let x=0;x<L;x+=k)for(let y=0;y<L;y+=k)if((x-y)%(3*k)===0)tags.push(offset+x+b*y);
  if(tags.length!==L*L/(3*k*k)||tags.length<r)throw Error('centers');
  const v=offset+(1+b)*(L+2*k)+1;
  const a=new Set(tri(4*k-1).map(([x,y])=>x+b*y));
  for(const c of tags.slice(0,r))for(const [x,y] of T){const w=c+x+b*y;if(w>=v||a.has(w))throw Error('overlap');a.add(w);}
  if(a.size!==2*k*(4*k+1)+r*k*(2*k+1))throw Error('wrong size');
  packs++;
 }
}
console.log({packs,shadows});
```

## Even cutoffs congruent to 2 mod 4: the same rule, with bounded overhead

The monomial proof does not require the characteristic to be two or \(P,D\) dyadic. Suppose \(P=4k+2\) and \(P\mid D\), with \(k\ge0\). Then the half-height triangle is \(T_{2k}\). Its shadow can be chosen as the radius-\(k\) hexagon \(S=\{v:\|v\|\le k\}\) of size \(M_0=3k^2+3k+1\): each norm-\(j\) shell for \(1\le j\le k\) has \(6j\) points, one for each of \(j\) integer positions on each of the six half-open sides. Again \(S-S\subseteq T_{2k}-T_{2k}\), and the interval argument gives \(N\ge DM_0r\).

This time *fixed* tags suffice for a bounded overhead. Take the lattice generated by \((2k+1,-k)\) and \((k,k+1)\), of index \(M_0\). Its shortest nonzero hexagonal norm is \(2k+1\). Indeed if a lattice vector \((x,y)\) has norm at most \(2k\), the numerator of either coefficient in the inverse basis is at most \(2k(2k+1)<2M_0\), by evaluating the linear forms at the six vertices of the unit hexagon. Its two integer basis coefficients are therefore in \(\{-1,0,1\}\). For the eight nonzero pairs, the vectors are the two basis vectors, their sum, their difference, and their negatives; all have norm at least \(2k+1\).

Unlike the scaled odd-diameter lattice, this lattice is the kernel of the cyclic projection \(\phi(x,y)=x+by\bmod M_0\), with \(b\equiv 3k^2\bmod M_0\). Check both basis vectors using \(b\equiv-3k-1\), and compare indices using surjectivity. Thus \(T_{2k}\) projects injectively modulo \(M_0\). Choose a fixed \(b>P-1\) in this residue class to make the pure top core injective over \(\mathbb Z\) as well. Start the square-zero tags beyond the pure core, and use consecutive centers of a single arithmetic progression of step \(M_0\). Reduction modulo \(M_0\) prevents collisions between different triangle addresses; within an address, distinct centers have distinct integers. All these addresses fit in an interval of length \(M_0 r+O(P^3)\), with an absolute implied constant by taking the smallest positive representative exceeding \(P-1\), so \(b\le P-1+M_0\).

Consequently the optimal monomial cutoff is
\[
  D\bigl((3k^2+3k+1)r+O(P^3)\bigr)
\]
for **all** even \(P\equiv2\bmod4\); the same normalized-valuation and weight-block proof applies over any field. Together with the first part this gives the slope \(\lceil3P^2/16\rceil\) for every even \(P\). The bounded-overhead construction is specific to this parity and is not a nonexistence claim for fixed tags in the dyadic parity.

```js
for(let k=0;k<=30;k++){
 const P=4*k+2,M=3*k*k+3*k+1,b=3*k*k%M;
 const norm=(x,y)=>Math.max(Math.abs(x),Math.abs(y),Math.abs(x+y));
 const rem=(n)=>(n%M+M)%M;
 const A=new Set(),T=new Set();
 for(let x=-2*k;x<=2*k;x++)for(let y=-2*k;y<=2*k;y++)if(norm(x,y)<=2*k){
   if((x||y)&&rem(x+b*y)===0)throw Error('short kernel');
   if(norm(x,y)<=k){const t=rem(x+b*y);if(A.has(t))throw Error('shadow collision');A.add(t);}
   if(x>=0&&y>=0){const t=rem(x+b*y);if(T.has(t))throw Error('triangle collision');T.add(t);}
 }
 if(A.size!==M||T.size!==(2*k+1)*(k+1))throw Error('size');
}
console.log({cyclicLatticeCases:31});
```
