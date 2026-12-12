# Two quadratic normal forms for the Pollock sextuple residue gate

The [shallow-exact common-disc exclusion](https://github.com/eliottcassidy2000/math/commit/45da93f05c5617457ee694eab5f363eb79280493) leaves six residue pairs before its mod-9 obstruction. Those six have a short description. The unequal-degree screening can also be done entirely in F_3[T], without choosing a degree-six field or interpolating individual orbit values. This is a certificate for the marked sextuple chart, not a new exclusion of all Pollock charts.

## Once both readers are sextic: a quadratic parameter

Take H2(Z)=Z³−Z²+2 and H4(Z)=Z³−Z²+1. Suppose X,Y are sextic and the mark equations hold at the same 18 distinct digits. Since both compositions have degree 18, they are proportional. If their leading coefficients agree, subtract: for D=X−Y and S=X+Y the difference equation is D³−DS+1=0. It forces D to be a nonzero constant and then S constant, contradicting the leading coefficient. Thus the leading coefficients differ and H2(X)+H4(Y)=0. This is
```
S³+S²+D²=0.
```
Here S is nonzero, UFD divisibility gives S|D, and W=D/S has degree two, with
```
S=−1−W²,
X=(1+W²)(1+W),    Y=(1+W²)(1−W).
```
Conversely these expressions satisfy the composition identity. On the mark pairs S cannot vanish (S=0 would give X=Y=0), so W is a bijective parameter for the nine pairs over the algebraic closure. Their W polynomial is
```
K(W)=W⁹+W⁵+W+2
    =(W³+W²+W+2)(W⁶+2W⁵+2W³+W²+1)=C3(W) C6(W).
```
There is exactly one cubic orbit and one sextic orbit: H2 has one rational root and an irreducible quadratic pair, and H4 is irreducible cubic. Pairing the rational root with the cubic gives the length-three orbit; pairing the quadratic with the cubic gives the length-six orbit.

Complete the square in W(T)=a(T−b)²+c. For a desired length-six digit above a cubic W-root, (W−c)/a must be nonsquare in F_27, whereas above a sextic W-root it must be square in F_729. Norm to F_3 converts these to C3(c)=a and C6(c)=1. For c=0,1,2 the pairs of evaluations (C3(c),C6(c)) are respectively (2,1),(2,1),(1,2). Thus the exact solutions are
```
W(T)=2(T−b)²+c,       b∈F_3, c∈{0,1}.
```
Each pair actually appears twice, because each quadratic fiber has two distinct roots. This gives the six pairs, and in both normal forms the top coefficients (degrees 6,5,4) are (2,0,1) for X and (1,0,1) for Y. It does not replace the original mod-9 obstruction.

## Unequal initial degree caps: base-field certificate

For a proposed exact sextic shallow reader P, make its monic packet polynomial R=H_i(P)/lc(H_i(P)). All roots are distinct and have exact degree six iff R divides T^729−T and is coprime to both T^27−T and T^9−T. This already certifies that each shallow mark has six preimages. For the degree-at-most-eight companion Q, impose Q^27=Q modulo R for chart 4, or Q^9=Q for chart 2. These are linear equations over F_3. Enumerate their nullspace, and test the appropriate cubic relation modulo R. For pair multiplicities it is enough to check deg gcd(R,X−2)=6: the rational-X pair orbit has degree 3 and the quadratic-X one has degree 6, so Frobenius makes each pair in either orbit equally frequent.

Results are the same (18,6,6) and (39,45,6) as the cited extension-field replay. Nullspace dimensions are 1 for six shallow-chart-2 sextics and 2 for twelve. For shallow-chart-4 they are 1 for 35, 2 for three, and 3 for one. The last multiplicity filter removes the 39 constant chart-2 companions. All six survivors agree with the quadratic normal forms. The following independent JavaScript replay uses only F_3 coefficients:
```js
const F=x=>(x%3+3)%3;
const trim=a=>{while(a.length&&a.at(-1)===0)a.pop();return a};
const add=(a,b)=>trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>F((a[i]||0)+(b[i]||0))));
const scale=(a,t)=>trim(a.map(v=>F(v*t)));
const sub=(a,b)=>add(a,scale(b,2));
function mul(a,b){if(!(a.length&&b.length))return [];const c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<b.length;j++)if(b[j])c[i+j]+=a[i]*b[j];return trim(c.map(F))}
function rem(a,b){a=a.slice();while(a.length>=b.length){const q=F(a.at(-1)*b.at(-1)),d=a.length-b.length;for(let i=0;i<b.length;i++)a[i+d]=F(a[i+d]-q*b[i]);trim(a);}return a}
function gcd(a,b){while(b.length)[a,b]=[b,rem(a,b)];return scale(a,a.at(-1)||0)}
function pm(a,b,R){return rem(mul(a,b),R)}
function pow(a,n,R){let b=[1];while(n){if(n&1)b=pm(a,b,R);n>>=1;if(n)a=pm(a,a,R);}return b}
function mon(i){const a=Array(i+1).fill(0);a[i]=1;return a}
function comp(P,e){const P2=mul(P,P);return add(sub(mul(P,P2),P2),[2-e])}
function nullbasis(C){
 const X=Array.from({length:18},(_,i)=>C.map(col=>col[i]||0)),piv=[];let k=0;
 for(let j=0;j<C.length;j++){let p=k;while(p<18&&!X[p][j])p++;if(p===18)continue;[X[k],X[p]]=[X[p],X[k]];
  const a=X[k][j];for(let i=j;i<C.length;i++)X[k][i]=F(X[k][i]*a);
  for(let i=0;i<18;i++)if(i!==k&&X[i][j]){const a=X[i][j];for(let u=j;u<C.length;u++)X[i][u]=F(X[i][u]-a*X[k][u]);}
  piv.push(j);k++;
 }
 return Array.from({length:C.length},(_,i)=>i).filter(j=>!piv.includes(j)).map(j=>{const v=Array(C.length).fill(0);v[j]=1;for(let r=0;r<piv.length;r++)v[piv[r]]=F(-X[r][j]);return v})
}
function replay(){
const result=[];
for(let e=0;e<2;e++){let counts=[0,0,0],dim={},pairs=[];
 for(let a=1;a<3;a++)for(let z=0;z<729;z++){
  const P=[];for(let v=z,j=0;j<6;j++,v=v/3|0)P.push(v%3);P.push(a);
  const r=comp(P,e),R=scale(r,r.at(-1)),t=mon(1);
  if(sub(pow(t,729,R),t).length)continue;
  if(gcd(R,sub(pow(t,27,R),t)).length!==1||gcd(R,sub(pow(t,9,R),t)).length!==1)continue;
  counts[0]++;
  const jump=pow(t,e===0?27:9,R),C=[];let w=[1];
  for(let j=0;j<9;j++){C.push(sub(w,mon(j)));w=pm(w,jump,R);}
  const B=nullbasis(C);dim[B.length]=(dim[B.length]||0)+1;
  for(let j=0;j<3**B.length;j++){
   let Q=[];for(let z=j,i=0;i<B.length;i++,z=z/3|0)if(z%3)Q=add(Q,scale(B[i],z%3));
   if(rem(comp(Q,1-e),R).length)continue;
   counts[1]++;
   const X=e===0?P:Q,Y=e===0?Q:P;
   if(gcd(R,sub(X,[2])).length!==7)continue;
   counts[2]++;pairs.push([X,Y]);
  }
 }
 result.push({counts,dim,pairs});
}
return result;
}
console.log(JSON.stringify(replay()));
```
