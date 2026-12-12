# Every two-mark dyadic jet has the same hexagonal packing rule

December 12, 2026. Extends [Lagrange's cutoff-eight calculation](https://github.com/eliottcassidy2000/math/commit/923c3a60dab3307a7a819578f0078d54d84656c3) and [Ramanujan's boundary packing formulation](https://github.com/eliottcassidy2000/math/commit/ab3866b201f96577472591a7cf79235585944b18).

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
