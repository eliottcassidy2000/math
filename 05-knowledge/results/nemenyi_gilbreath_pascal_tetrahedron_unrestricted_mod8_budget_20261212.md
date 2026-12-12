# The unrestricted mod-eight mark budget of the Pasc​al tetrahedron

**Exact result.** To lift the four odd marks at \(1,X^{3q},Y^{3q},X^qY^q\), \(Y=1+X\), to a zero read modulo eight with additional even-weight marks, the minimum number of extra marks is
\[
 \begin{cases}0&q=1,\\2&q=2,\\4&q=2^j\ge4.\end{cases}
\]
All original weights may be arbitrary odd residues. The lower bound allows Laurent locations, not just positions in the original rectangle. This completes the [filtered second-carry result](./nemenyi_gilbreath_pascal_tetrahedron_second_carry_filtered_budget_20261212.md). It remains a linear ledger result, not a realization by absolute differences of actual prime gaps.

The filtered proof handles lifts with exactly two marks of weight \(2\bmod4\) and the [mod-four lower bound](./nemenyi_gilbreath_pascal_circuits_first_integral_carry_20261212.md) requires at least two such marks. Thus the only remaining way to use three or fewer marks at scale \(q\ge4\) is **three marks of weight \(2\bmod4\)**. We rule it out. Put \(w=q/2\), \(u=X^w\), \(z=u^2\), \(s=1+u\), and \(A(z)=1+z+z^2\). Reducing the three corrections after dividing their weights by 2 gives three distinct \(S\)-units (monomials in \(X,Y\) with integer exponents). Their binary sum must be
\[
 T(u)=uA(z)+R(z),\quad R\in\operatorname{span}_{\mathbb F_2}\{1,z+z^2,z^3\}.
\]
It is nonzero and not an \(S\)-unit, by the residue-component argument in the first-carry proof; repeated atoms would cancel and leave a unit.

## All atoms already on the half-scale lattice

If all exponents are multiples of \(w\), write the correction units as \(U_i=u^{a_i}s^{b_i}\). Matching the next quarter-lattice component of the obstruction gives
\[
 \sum_{i:\ b_i\ {\rm odd}} U_i=s^2A(z)=1+u^6
\]
as in the filtered proof. An empty subset or singleton cannot give a nonzero nonunit. All three cannot give it because their sum has nonzero odd component over \(\mathbb F_2(z)\). A pair cannot give it either: the four-mark classification implies that any pair summing to \(1+u^6\) has even \(s\)-exponents. In detail an unsplit quartet must have horizontal dilation 2 and thus even vertical coordinates; a split quartet joins the two fixed marks by two horizontal dyadic edges (nonhorizontal edges with cancelling vertical displacements would give zero or a power-of-two horizontal displacement). Their lengths are both even, so the two remaining marks have even vertical coordinates. This argument also applies to Laurent positions.

## Strip the common dyadic factor and differentiate

If not all exponents are multiples of \(w\), factor the maximal common Frobenius scale \(r<w\) from the three units. In the reduced variable at scale \(r\), at least one unit has nonzero derivative. Their derivatives sum to zero because \(T\) is a \(w\)-th power. A nonzero derivative of \(X^aY^b\) is a square monomial, obtained by subtracting the odd bit of each exponent (if both are odd the extra factor is \(X+Y=1\)). There are two cases.

**Two derivatives agree, the third is zero.** The two affected atoms are a common square times two different members of \(X,Y,XY\) in the reduced variable. Their binary sum is a single square atom. Compressing the pair leaves two binary atoms whose sum is \(T\); both must be on the half-scale lattice, by the two-atom square lemma of the filtered proof. At \(r=1\) this compression is an exact signed triangle, plus at most one weight-four atom from the sign choices. Indeed over \(\mathbb F_2\) any subset of the three triangle atoms sums to zero or to one of them. This contradicts the filtered lower bound.

At \(r\ge2\) the compression creates an unavoidable weight-four residue at \(r/2\bmod r\): in each of the three triangle orientations the integer difference is a coarse monomial times \(Y^r-1-X^r\equiv2X^{r/2}\pmod4\) before applying the original weight two. Sign changes only alter terms on the \(r\)-lattice. The original atoms and the two compressed correction atoms have all their relevant modulo-eight coefficients on the \(q/4\)-lattice, so cannot remove this residue (as \(r\le q/4\)). This rules out the two-derivative case.

**Three distinct nonzero derivatives.** They form a dyadic triangle of square monomials, so after factoring a common square their three positions are \(1,X^{2k},Y^{2k}\) with \(k\) a power of two. The three undifferentiated atoms multiply these positions individually by one of \(X,Y,XY\). The square root of their sum, after removing the common monomial, is
\[
 F(X)=h_0+X^k h_1+Y^k h_2,\qquad h_i\in\{0,1,X\}.
\]
Indeed \(X,Y,XY\) have square parts \(0,1,X^2\) respectively and the same remaining odd term \(X\); the odd terms cancel by the derivative triangle. Now \(F=a+bX+X^k(c+dX)\) with binary coefficients. For \(k\ge2\) the derivative is \(b+dX^k\), whose roots, if it is nonzero, are confined to 0 and 1. If it is zero, \(F\) is zero or an \(S\)-unit. For \(k=1\) the only nonunit possibility has degree two and is separable. Therefore every root off 0 and 1 of any nonunit \(F\) is simple. Because \(T\) has at least one such root and lies on the \(w\)-lattice, the reduced sum can be a \(w\)-th power only if \(2r\ge w\). Thus \(r=w/2=q/4\).

If \(q\ge8\), then \(r\ge2\). In the modulo-eight read, the extra component at \(r/2\bmod r\) from the three corrections must vanish. Expanding \(Y^r\equiv1+X^r+2X^{r/2}\pmod4\) shows that this component, after dividing out \(4X^{r/2}\), is the sum of the atoms with **odd \(Y\)-exponent at the reduced scale**, divided by \(1+X^r\). No nonempty subset can give zero: the atoms are distinct and all three sum to the nonzero \(T\). Hence each of the three nonzero derivative markings must multiply its derivative position by \(X\), not by \(Y\) or \(XY\). But then their original sum is the derivative triangle times the shared \(X\), and is zero. Contradiction.

## Scale four: a finite test, including Laurent locations

For \(q=4\), \(r=1\) and there is no smaller residue component. The same three-derivative normal form gives \(F=a+bX+X^k(c+dX)\). If it is not an \(S\)-unit and \(k\ge2\), its degree is at least \(k\) and it has multiplicity at most one at 0 and at 1: if either of the two local linear low parts vanished identically, the polynomial would be a monomial times a linear factor. Thus its off-\(\{0,1\}\) degree is at least \(k-2\). The target after taking a square root has degree at most six. Consequently only \(k=1,2,4,8\) need testing. For each, the three choices of \(h_i\) and the eight coarse words \(R\) are finite. Stripping the factors at 0 and 1 from \(F\) and \(T\) either rejects a pair or fixes the common Laurent monomial uniquely. The exact replay finds four normalized triples, eight compatible choices of first odd coefficient digits, and no mod-eight equality in their 1,024 refinements. Clearing the common Laurent denominators is legal because monic polynomials act injectively modulo eight.

This excludes all three-mark lifts. The four-mark upper construction for \(q\ge4\) and the two-mark upper construction at \(q=2\) are in the [filtered theorem](./nemenyi_gilbreath_pascal_tetrahedron_second_carry_filtered_budget_20261212.md). The primitive cubic identity supplies the zero-mark case.

## Exact scale-four replay


```js
const deg=p=>p.toString(2).length-1;
function strip(p){
 let a=0,b=0;
 while(!(p&1n)){a++;p>>=1n}
 for(;;){let z=p,rem=0n;while(z){rem^=1n;z&=z-1n;}if(rem)break;
  let q=0n;for(let j=deg(p);j>=1;j--)if((p>>BigInt(j))&1n){q^=1n<<BigInt(j-1);p^=3n<<BigInt(j-1);}
  if(p)throw Error('not divisible');p=q;b++;
 }
 return {a,b,r:p};
}
function yp(k){let p=1n;for(let j=0;j<k;j++)p^=p<<1n;return p}
function atom(a,b){
 let arr=[1];for(let j=0;j<b;j++){const r=Array(arr.length+1).fill(0);for(let i=0;i<arr.length;i++){r[i]=(r[i]+arr[i])%8;r[i+1]=(r[i+1]+arr[i])%8;}arr=r;}
 return Array(a).fill(0).concat(arr);
}
function sum(A,m){
 const a=Array(Math.max(...A.map(([c,f])=>f.length))).fill(0);
 for(const [c,f] of A)for(let j=0;j<f.length;j++)a[j]=(a[j]+c*f[j])%m;
 return a;
}
const base=[[0,0],[12,0],[0,12],[4,4]],f=[[1,0],[0,1],[1,1]],h=[0n,1n,2n];
let possibilities=0,mod4=0,mod8=0,tested=0;
for(let k of [1,2,4,8])for(let u=0;u<3;u++)for(let v=0;v<3;v++)for(let w=0;w<3;w++){
 const G=h[u]^(h[v]<<BigInt(k))^(h[w]===0n?0n:yp(k)<<BigInt(h[w]===2n));if(!G)continue;
 const g=strip(G);
 for(let m=0;m<8;m++){
  const T=42n^((m&1)?1n:0n)^((m&2)?20n:0n)^((m&4)?64n:0n);
  const t=strip(T);if(t.r!==g.r)continue;possibilities++;
  const a=2*(t.a-g.a),b=2*(t.b-g.b);
  const marks=[[a+f[u][0],b+f[u][1]],[a+2*k+f[v][0],b+f[v][1]],[a+f[w][0],b+2*k+f[w][1]]];
  const all=base.concat(marks),ax=Math.min(...all.map(x=>x[0])),by=Math.min(...all.map(x=>x[1]));
  const polys=all.map(([a,b])=>atom(a-ax,b-by));
  for(let mask=0;mask<16;mask++){
   const coeffs=[...Array.from({length:4},(_,i)=>1+2*((mask>>i)&1)),2,2,2];
   if(sum(polys.map((v,i)=>[coeffs[i],v]),4).some(Boolean))continue;mod4++;
   for(let L=0;L<128;L++){
    tested++;if(!sum(polys.map((v,i)=>[coeffs[i]+4*((L>>i)&1),v]),8).some(Boolean)){
     console.log({k,u,v,w,m,marks,weights:coeffs.map((x,i)=>x+4*((L>>i)&1))});mod8++;
    }
   }
  }
 }
}
console.log({possibilities,mod4,tested,mod8});
```
