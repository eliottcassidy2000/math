# Ten sites at exact multiplicity nine force the 91 clock

Use the [all-multiplicity torsion exclusion](https://github.com/eliottcassidy2000/math/blob/74c13ea0b50052177372d85c466154347884cc42/research/gilbreath-crown-multiplier-torsion-exclusion-all-multiplicities.md) and [orbit/elementary-divisor sieve](https://github.com/eliottcassidy2000/math/blob/2e0476e30e2ea6b5789231caa4546066175e3b8d/research/gilbreath-odd-shore-crown-classification-11-13-15.md). On odd abelian G with |A|=10 and A^-C=J+9[0], the centered A and C are invariant under multiplier 3. There is only one fixed site (zero). The only candidate type/partition rows are
```
C7 × C13       1+3+6     N=91
C13 × C757     1+9       N=9841
C121 × C121    5+5       N=14641
```
To reproduce the elementary sieve, use the cited compiler with base 3 in the multiplicative orders and rep-order divisibility, require gcd(n,90)=1 for each representative order, and run sieve(10) on odd N. The complementary orbit capacity is unchanged.

For C121², the two order-121 representatives have independent reductions modulo 11 as they generate. Project to C11 isolating one. There are five zeros and one quadratic-residue orbit. Its character sum 5+η has trace 9 and norm 23 (η+ηbar=−1, ηηbar=3). The complementary trace would be 81/23, not integral.

For C13×C757, project to C757. The projected A is 0 plus a full nine-cycle, normalized to the orbit of 1 under 3. Its projected C has nonnegative integer fibers bounded by 13. Work on the 85 multiplier orbits. For each orbit representative x, impose sum_(a∈A) C[x+a]=13+9·1_(x=0). Modulo 1009 the system is invertible and forces C[0]≡186, incompatible with the fiber bound. A reproducible check is below.

At N=91 augmentation forces C=A. The multiplier has four 3-cycles and thirteen 6-cycles. Test the 52 pairs, with zero included: 12 form a difference set, and all are unit multiples of {0,7,21,63,2,6,18,54,71,31}. Thus a single affine class. As a plane this is the [order-nine Singer parameter set](https://doi.org/10.1090/S0002-9947-1938-1501951-4); the all-group restriction is for the exact translation model.

```js
function orbitData(n){
 let O=[],id=new Int32Array(n).fill(-1);
 for(let x=0;x<n;x++)if(id[x]<0){let y=x,S=[];do{id[y]=O.length;S.push(y);y=3*y%n;}while(y!==x);O.push(S);}
 return {O,id};
}
const M=1009,mod=x=>((x%M)+M)%M;
function inv(a){let y=1,e=M-2;while(e){if(e&1)y=y*a%M;a=a*a%M;e>>=1;}return y}
{
 const p=757,{O,id}=orbitData(p),A=[0,...O[id[1]]],n=O.length;
 const H=O.map(([x])=>{let r=new Int32Array(n+1);for(let a of A)r[id[(x+a)%p]]++;r[n]=13+(x===0?9:0);return r;});
 for(let k=0;k<n;k++){let j=k;while(j<n&&!H[j][k])j++;if(j===n)throw Error("singular");
  [H[k],H[j]]=[H[j],H[k]];let u=inv(H[k][k]);
  for(let i=k;i<=n;i++)H[k][i]=H[k][i]*u%M;
  for(let j=0;j<n;j++)if(j!==k){let v=H[j][k];for(let i=k;i<=n;i++)H[j][i]=mod(H[j][i]-v*H[k][i]);}
 }
 if(n!==85||H[0][n]!==186)throw Error("bad fiber");
}
{
 const n=91,{O}=orbitData(n),good=new Set();
 const key=A=>A.slice().sort((x,y)=>x-y).join(',');
 for(const a of O.filter(x=>x.length===3))for(const b of O.filter(x=>x.length===6)){
  let A=[0,...a,...b],D=new Set;
  for(let x of A)for(let y of A)if(x!==y)D.add((x-y+n)%n);
  if(D.size===90)good.add(key(A));
 }
 const A=[0,7,21,63,2,6,18,54,71,31],U=new Set;
 for(let u=1;u<n;u++)if(u%7&&u%13)U.add(key(A.map(x=>u*x%n)));
 if(good.size!==12||U.size!==12||[...U].some(x=>!good.has(x)))throw Error("bad census");
}
```
This classifies even shore sizes 4,6,8,10 at exact multiplicity one less than the shore size. It is not a proof about the infinite Gilbreath prime-gap array.
