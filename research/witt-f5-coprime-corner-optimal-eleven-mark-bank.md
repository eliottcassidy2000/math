# Exactly eleven fixed marks for the coprime quinary Witt corner clock

18 December 2026. [Neményi's exact F5 clock](https://github.com/eliottcassidy2000/abstract-structures/blob/165e3d654b71998561356587b41751add5ce352b/abstract-concepts/witt-f5-corner-all-depth-exact-dimension.md) and [Fermat's 11-witness bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/25e74df7353778315d4d2c5a61361fd9f7bd3a71/sources/fermat-witt-prime-field-corner-exact-f5-all-depths-period840.md) give saving four in all 191 coprime cutoff classes other than a≡1 mod 840, where the saving is zero. The bank size is **optimal**: eleven fixed marked forms are necessary, even if the short relation A,B may be selected after the depth is known.

## A packing that no two depths can share

The following eleven residues are pairwise incompatible:
```
121, 241, 361, 421, 481, 601, 673, 169, 337, 211, 281
```
No marked homogeneous degree-eight F5 form g can witness the degree-two relation at two of them. The census below checks every possible marked g, including repeated roots and a possible root at infinity. Exactly 22 distinct nonempty coverage masks occur. The eleven maximal masks already cover all 191 depths; the displayed packing meets each mask at most once. Fermat's stricter bank (with fixed relations) gives the same upper bound, so that model also needs exactly eleven. Separately, the unique zero class shows the full saving function has least period 840, not merely period dividing 840.

## Why the enumeration is exact

Normalize the leading coefficient of g(z,1) to one, let its degree be d, and set t=8−d, the multiplicity at infinity. Then d≥4, and the affine z^4 coefficient must be nonzero. The resulting 390,625 forms are precisely all possible marked forms up to scalar. At infinity the relation A x^N+B y^N vanishes to order t iff A(1,y) does: N≥25. In the affine chart, solve
```
A(z,1) z^(5^a) mod g(z,1)  has degree at most 2,
deg A(z,1) ≤ 2−t.
```
Those high coefficients are a small linear matrix. A nontrivial kernel is equivalent to a nonzero pair, with B determined by taking the negative of the residue. If 2−t<0, A must vanish and no pair exists. This permits every choice of relation, not just one representative.

The z^4 mark forbids multiplicity five at any geometric root: a fifth power of a linear factor is supported on x^5 and y^5. Thus applying the first Frobenius kills every nilpotent direction of the affine quotient and subsequent checks repeat on a cycle. The orbit length is the lcm of the affine factor degrees, divides 840, and depends only on g. The exhaustive replay treats the orbit by modular arithmetic and resolves every compatible depth. It visits 2,685,250 affine orbit states, never building any cutoff-size matrix.

## Standalone replay (JavaScript)

```js
const P=5,E=840;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const rs=Array.from({length:E},(_,i)=>i).filter(i=>gcd(i,E)===1);
const masks=new Map(); const bindex=new Map(rs.map((r,i)=>[r,1n<<BigInt(i)])); const counts=new Map(rs.map(i=>[i,0]));
const grp=new Map();

function groups(l){
 if(!grp.has(l))grp.set(l,Array.from({length:l},(_,i)=>rs.filter(r=>r%l===i)));
 return grp.get(l);
}
let cases=0,states=0;
function run(){
 for(let d=4;d<=8;d++){
  for(let n=0;n<5**d;n++){
   if(d>4&&Math.floor(n/625)%5===0)continue;
   const g=Array.from({length:d},(_,i)=>Math.floor(n/5**i)%5);cases++;
   const mult=8-d;
   function shift(a){
    const c=a[d-1],b=new Int8Array(d);
    b[0]=(25-c*g[0])%5;
    for(let i=1;i<d;i++)b[i]=(25+a[i-1]-c*g[i])%5;
    return b;
   }
   let x=new Int8Array(d);x[0]=1;
   const pw=[];for(let j=0;j<d;j++){pw.push(x);for(let k=0;k<5;k++)x=shift(x);}
   function F(y){const z=new Int16Array(d);for(let i=0;i<d;i++)for(let j=0;j<d;j++)z[j]+=y[i]*pw[i][j];for(let j=0;j<d;j++)z[j]%=5;return z;}
   const key=y=>y.reduce((s,k)=>5*s+k,0);
   x=new Int8Array(d);x[1]=1;const first=F(x), k0=key(first);let orbit=[first];x=F(first);
   while(key(x)!==k0){if(orbit.length>24)throw Error("not periodic");orbit.push(x);x=F(x);}
   states+=orbit.length;
   function has(X,k){
    if(mult>k)return false;const nc=k-mult+1,nr=d-k-1;
    if(nc>nr)return true;
    const A=Array.from({length:nr},()=>new Int8Array(nc));
    let z=X;
    for(let j=0;j<nc;j++){for(let i=0;i<nr;i++)A[i][j]=z[i+k+1];if(j+1<nc)z=shift(z);}
    let r=0;
    for(let j=0;j<nc;j++){
     let t=r;while(t<nr&&!A[t][j])t++;
     if(t===nr)return true;[A[r],A[t]]=[A[t],A[r]];
     const iv=[0,1,3,2,4][A[r][j]];
     for(let l=r+1;l<nr;l++){const c=A[l][j]*iv%5;if(c)for(let h=j;h<nc;h++)A[l][h]=(25+A[l][h]-c*A[r][h])%5;}
     r++;
    }return false;
   }
   const G=groups(orbit.length);
   let mask=0n;
   for(let j=0;j<orbit.length;j++){
    const R=G[(j+1)%orbit.length];if(!R.length||!has(orbit[j],2))continue;
    for(const a of R){mask|=bindex.get(a);counts.set(a,counts.get(a)+1);}
   }
   if(mask&&!masks.has(mask))masks.set(mask,[...g,1]);
  }
 }
 return {rs,cases,states,masks:[...masks].map(([m,g])=>[m.toString(),g]),counts:[...counts]};
}
const ans=run(), masks=ans.masks.map(([m])=>BigInt(m));
const packing=[121,241,361,421,481,601,673,169,337,211,281];
const B=(a)=>1n<<BigInt(rs.indexOf(a));
const packingBits=packing.reduce((x,a)=>x|B(a),0n);
if(masks.some(m=>{const z=m&packingBits;return (z&(z-1n))!==0n;}))throw Error("packing");
const upper=[0,1,2,3,4,5,6,8,10,11,14];
if(upper.reduce((x,i)=>x|masks[i],0n)!==(1n<<192n)-2n)throw Error("coverage");
if(ans.cases!==390625||ans.states!==2685250||masks.length!==22)throw Error("census");
console.log(ans.cases,ans.states,masks.length,packing,upper.map(i=>ans.masks[i][1]));
```

This concerns the size of a fixed bank of corner witnesses, not optimal graded isomorphism types, actual selected Lean reads, or global descent.
