# Exact quadratic pulse budgets on nondyadic prefixes

The [full-block rank formula](https://github.com/eliottcassidy2000/abstract-structures/commit/4489e1a7593ac8ac7ee4f4dbd7158644bd5ea711) leaves an open seam: separately optimizing dyadic pieces of a prefix can give incompatible affine corrections. Below are an exact two-block criterion and a general prefix algorithm exponential only in the **number of dyadic blocks** and polynomial in the address width for fixed block count. This is conditional on a strip already certified binary.

## Two blocks: one shared radical

Let q be a binary quadratic form with polarization B. For a prefix of length 2^d+2^e with e<d the two blocks are U and v+H, with U the first d free bits, H the first e, and v the next high bit outside U. Allow all affine corrections. The two block Walsh magnitudes are either zero or A=2^(d−rank(B|U)/2) and C=2^(e−rank(B|H)/2), respectively. A≥C because removing d−e variables lowers rank by at most 2(d−e). Write R_U and R_H for the radicals on the two free spaces. The nonvanishing conditions for the linear correction ℓ are its restrictions ℓ=q on R_U and ℓ=q+B(v,·) on R_H. These are affine linear conditions, compatible exactly when

    B(v,h)=0 for every h in R_U ∩ H.

Indeed R_U∩R_H=R_U∩H. In the compatible case ℓ(v), still free since v is outside U, aligns the two nonzero signs, so the sharp total absolute bias is A+C. Otherwise at most one block is nonzero, and the sharp bias is A. Subtract that bias from the length and divide by two for the minimum pulse count. For the earlier six-slot example q=x₀x₂, the shared radical contains x₀'s basis vector and B pairs it with v, giving a one-pulse seam. This formula assumes free affine bits; constrained affine corrections can be handled below.

## Three blocks already require signs as well as nonvanishing

At length seven take q=x₁x₂, with blocks of sizes 4,2,1. Magnitudes 4,2,1 are simultaneously feasible. But getting magnitude 4 requires ℓ₀=ℓ₁=0. The second block then has signed bias 2(−1)^ℓ₂ while the final singleton has bias −(−1)^ℓ₂, with common constant sign omitted. Thus all magnitudes can be attained but their signs cannot agree. The exact maximum total bias is 5, i.e. one pulse, not zero. So a test that merely intersects the nonzero Walsh supports does not solve a general prefix.

## Exact moment inversion for any number of blocks

Let D_i be the k disjoint dyadic pieces as affine flats in the binary time-address cube, and define W_i(ℓ)=Σ_(x∈D_i)(−1)^(q(x)+ℓ·x). Each Z_i=W_i/A_i, with A_i obtained from the rank of the restricted quadratic, belongs to {−1,0,1}. We want the entire table of joint signed phases, not the marginal rank of each block. For each e∈{0,1,2}^k compute the moment Σ_ℓ ∏ Z_i^e_i.

Expand e_i copies of the sum on the i-th flat. Summing over all ℓ kills every tuple except those whose sampled addresses XOR to zero, and contributes 2^m there, where m is the address width. The surviving exponent is the sum of the q values on that affine linear constraint. It is just a binary quadratic Gauss sum on at most 2km variables. Gaussian elimination finds its affine domain; a quadratic pair uv+uL+vM can be summed out as 2(−1)^(LM), leaving a smaller quadratic. An affine residue is immediate. Divide the resulting moment by the required product of A_i. If ℓ is restricted to an affine space a+L, the constraint is that the XOR lies in L-perp, the extra phase is a dotted with that XOR, and the number of ℓ is |L| instead of 2^m. So forbidden singleton marks or other linear restrictions present no problem.

Invert the moments by one three-entry transform per axis: the indicators of phases −1,0,1 are respectively (Z²−Z)/2, 1−Z², and (Z²+Z)/2. The resulting table tells which signed phase vectors occur and how many linear corrections give each. Choose the occurring vector maximizing |Σ_i A_i Z_i|. The global constant bit aligns its sign; if the maximum is zero, both constants tie. This yields both the minimum pulse count and the exact number of minimizers. There are 3^k moment computations and O(k·3^k) scalar work for tensor inversion, in addition to polynomial-size linear algebra per moment. For a horizon with a few set bits this avoids enumerating all 2^m possible corrections or all address-time values. It applies as stated to a disjoint marked union of affine flats too.

## Replay

The unrestricted case is checked against direct enumeration on 2,826 graph/prefix cases through address width five. The proof gives the affine-restricted variant by the same orthogonality calculation.

```js
const pc=x=>{let p=0;while(x){x&=x-1n;p^=1}return p};
function gs(d,F){
 let c=F(0n),u=Array.from({length:d},(_,i)=>F(1n<<BigInt(i))^c);
 const A=Array.from({length:d},()=>new Uint8Array(d));
 for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)
  A[i][j]=A[j][i]=F((1n<<BigInt(i))|(1n<<BigInt(j)))^c^u[i]^u[j];
 let R=Array.from({length:d},(_,i)=>i),w=1n;
 while(true){
  let i=-1,j=-1;
  for(const x of R){const y=R.find(y=>A[x][y]);if(y!==undefined){i=x;j=y;break}}
  if(i<0)return R.some(r=>u[r])?0n:(c?-w:w)*(1n<<BigInt(R.length));
  R=R.filter(r=>r!==i&&r!==j);
  c^=u[i]&u[j];
  for(const k of R)u[k]^=(u[i]&A[j][k])^(u[j]&A[i][k])^(A[i][k]&A[j][k]);
  for(const k of R)for(const l of R)if(k<l){
   const v=(A[i][k]&A[j][l])^(A[j][k]&A[i][l]);
   A[k][l]^=v;A[l][k]^=v;
  }
  w*=2n;
 }
}
function phases(m,N,edges){
 const q=x=>edges.reduce((a,[i,j])=>a^((x>>i&1)&(x>>j&1)),0);
 const U=[];let v=0;
 for(let d=m;d>=0;d--)if(N&(1<<d)){U.push([v,d]);v+=1<<d}
 const k=U.length,L=3**k,digit=(b,i)=>Math.floor(b/3**i)%3;
 const abs=x=>x<0n?-x:x;
 const norm=U.map(([v,d])=>{const s=abs(gs(d,z=>q(v+Number(z))));if(s)return s;
  // A bias outside the support can be zero. Get magnitude by evaluating the polarization rank.
  const rows=Array.from({length:d},()=>0);
  for(const [i,j]of edges)if(j<d){rows[i]|=1<<j;rows[j]|=1<<i;}
  let rank=0;for(let h=0;h<d;h++){const i=rows.findIndex((x,i)=>i>=rank&&(x>>h&1));if(i<0)continue;
   [rows[rank],rows[i]]=[rows[i],rows[rank]];
   for(let j=rank+1;j<d;j++)if(rows[j]>>h&1)rows[j]^=rows[rank];rank++;
  }
  return 1n<<BigInt(d-rank/2);
 });
 let terms=Array(L).fill(0n);
 for(let b=0;b<L;b++){
  const B=[],lists=Array.from({length:m},()=>[]);let target=0;
  for(let i=0;i<k;i++)for(let l=0;l<digit(b,i);l++){
   const [v,d]=U[i], cells=Array(d).fill(0n);B.push([v,cells]);target^=v;
   for(let j=0;j<d;j++)lists[j].push(cells);
  }
  let d=0,possible=true;
  for(let j=0;j<m;j++){
   if(!lists[j].length){if(target>>j&1){possible=false;break}continue}
   for(const C of lists[j].slice(1))C[j]=1n<<BigInt(++d);
   // Bit zero of each affine expression is its constant.
   lists[j][0][j]=lists[j].slice(1).reduce((s,C)=>s^C[j],BigInt(target>>j&1));
  }
  if(!possible)continue;
  const t=gs(d,z=>B.reduce((s,[v,C])=>s^q(C.reduce((x,c,j)=>x+(pc(c&((z<<1n)|1n))<<j),v)),0));
  const a=t*(1n<<BigInt(m)),b0=norm.reduce((s,c,i)=>s*c**BigInt(digit(b,i)),1n);
  if(a%b0)throw Error("moment divisibility");terms[b]=a/b0;
 }
 for(let i=0;i<k;i++){const h=3**i;for(let b=0;b<L;b++)if(digit(b,i)===0){
  const [a,c,d]=[terms[b],terms[b+h],terms[b+2*h]];
  if((d-c)%2n||(d+c)%2n)throw Error("inverse divisibility");
  [terms[b],terms[b+h],terms[b+2*h]]=[(d-c)/2n,a-d,(d+c)/2n];
 }}
 let best=-1n,count=0n;
 for(let b=0;b<L;b++)if(terms[b]>0n){
  const v=abs(norm.reduce((s,c,i)=>s+c*BigInt(digit(b,i)-1),0n));
  if(v===best)count+=terms[b];if(v>best){best=v;count=terms[b]}
 }
 if(!best)count*=2n;
 return [Number((BigInt(N)-best)/2n),Number(count)];
}
function direct(m,N,edges){
 let best=N+1,count=0;
 for(let a=0;a<1<<m;a++)for(let c=0;c<2;c++){
  let w=0;
  for(let x=0;x<N;x++){let y=pc(BigInt(a&x))^c;
   for(const [i,j]of edges)y^=(x>>i&1)&(x>>j&1);w+=y;
  }
  if(w===best)count++;if(w<best){best=w;count=1;}
 }
 return [best,count];
}
for(let m=1;m<=5;m++){
 const E=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)E.push([i,j]);
 for(let G=0;G<(1<<E.length);G+=(m===5?19:1)){
  const edges=E.filter((_,i)=>G>>i&1);
  for(let N=1;N<=1<<m;N++)if(String(phases(m,N,edges))!==String(direct(m,N,edges)))throw Error([m,N,G,phases(m,N,edges),direct(m,N,edges)]);
 }
}

```
