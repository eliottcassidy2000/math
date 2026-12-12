# Exact low-bit law for Gilbreath's phase comparison schedule

This builds on the [phase flag construction](gilbreath_gap18_height_six_second_bit_comparison_mask_20261212.md), Euler's weighted moment/diagonal test and Gauss's dyadic triangle rule. The conclusions concern the comparison **schedule** under a uniform linear phase, not comparison outcomes or the distribution of primes.

Let C be the number of enabled addresses, with all original Pascal multiplicities retained. At the gap-18 board with flat row 92:

- At depth 123, C is always even, with P(C=0 mod 4) = (1+2^(-16))/2.
- At depth 145, C/2 is exactly fair modulo 2. In fact, toggling coordinate 16 (zero-based, starting at dual degree 2) toggles the bit at **every** phase.
- At depth 180, C is always a multiple of 4, even though 52 individual rows take values 2 modulo 4. Its next bit is not constant: P(C=0 mod 8) = (1+2^(-23))/2. The 65 nonzero terms of C/4 mod 2 are all quadratic; its polar form has rank 46. Depth 179, in contrast, has an exactly fair second bit.

## Every row's exact divisor

Write N=T+1-k, d=r+1-k, and q=least power of 2 at least d. The k-th row ranges over i submask N; a flag is the linear form whose coordinates are k+j for j submask i and j<d. The high bits of i never affect a flag, so they give multiplicity 2^popcount(N div q). On the remaining subcube, with low mask l=N mod q, a phase gives a Boolean polynomial in the free shift-address bits. Its coefficients are independent, and Lucas's formula permits exactly the monomials whose index j is a submask of l with j<d.

If l<d, the full monomial is permitted and has weight 1. Otherwise the full monomial is missing, so all weights are even (the XOR of the truth table is its full coefficient). Omitting the largest bit from l gives a permitted monomial, since the sum of all smaller bits is below that largest bit, which is itself below d. Its weight is exactly 2. Thus the gcd of possible row counts is

    2^[popcount(N div q) + 1_(l >= d)].

In particular every row is even at T>=r, matching direct telescoping of the row's XOR to Delta^(T+1)=0.

## Exact Taylor coefficients of the weight

Here Taylor means the unique multilinear polynomial on bits, with integer coefficients. In row k, write x_(k+j) for the phase coefficient at degree k+j. For a nonempty set J of phase coordinates, every member must be at least k. Put U= OR_(u in J)(u-k). The coefficient of prod_(u in J) x_u in the row count is

    (-2)^(|J|-1) 2^[popcount(N)-popcount(U)]     if U submask N,
    0                                         otherwise.

To prove this, as an integer bit function XOR(y_1,...,y_b)=sum_(D nonempty) (-2)^(|D|-1) prod_(i in D)y_i. To see a specified monomial all its offsets must occur in the submask i of N, so i must contain U, leaving popcount(N)-popcount(U) free bits. Add across rows *before* dividing out the common power of two. No estimate is involved. Over the Boolean cube the coefficients and evaluations are related by integral unimodular Möbius inversion. Consequently the minimum coefficient valuation is the exact largest common power of two in the board's possible counts. To work mod 2^m only degrees up to m need ever be generated. Together with [Shannon's two-bank law](gilbreath_gap18_comparison_schedule_two_independent_time_banks_20261212.md), this gives a bounded size coefficient computation at any time depth, even when the count itself has huge high-bit multiplicity.

## Read the first variable bit

For a quadratic q=C/2^v mod 2, compute the alternating bilinear form B(x,y)=q(x+y)+q(x)+q(y). If q is nonzero on a radical vector, its translation pairs every zero with a one. Otherwise split the form into s hyperbolic planes of rank two and the radical. Each plane gives a normalized Gauss sum +1/2 or -1/2 (negative exactly if both chosen basis vectors have q-value 1). Thus P(q=0)=(1+sign*2^(-s))/2. The same argument works on an affine coordinate slice by first subtracting its value at the origin. A Gram rank alone does not give the sign or detect the radical witness.

| Flat row | Depth | Common divisor | Polynomial degree at first variable bit | Polar rank | Signed bias E[(-1)^q] |
|---:|---:|---:|---:|---:|---:|
|93|117|2|2|32|+2^(-16)|
|93|122|2|2|32|+2^(-16)|
|92|123|2|2|32|+2^(-16)|
|92|127|2|2|28|+2^(-14)|
|92|128|2|2|54|+2^(-27)|
|92|145|2|2|20|0|
|92|179|2|1|0|0|
|92|180|4|2|46|+2^(-23)|
|92|182|4|2|42|+2^(-21)|
|92|184|4|2|38|+2^(-19)|
|92|186|4|2|34|+2^(-17)|
|92|188|4|2|32|+2^(-16)|
|92|190|4|2|32|+2^(-16)|
|92|192|4|2|64|+2^(-32)|

A parallel integral check on [the gap-20 844-pivot penalty rows](gilbreath_gap20_two_dial_pivot_detour_matrix_20261212.md): the four nonzero rows have Gram 6I+38J, but reducing that matrix mod 2 hides everything. After dividing the common factor 2 the form is I+J mod 2, invertible. At 3 the original matrix has rank one; the full integral Smith factors are 2,6,6,474. For the latter, the first three determinantal divisors of aI+bJ in this case are gcd(a,b), a*gcd(a,b), a^2*gcd(a,b): minors are zero or a^(j-1)b or a^(j-1)(a+jb) up to sign; all these types are available for j=1,2,3. The determinant is 6^3*158. The common theme is to strip off forced scaling *before* asking for a comparison rank.

## All-order relation basis: one triangle for each nonzero shift

Euler asks for higher-order relations generated by the triangle rule. There is a direct constructive version, valid for all the Pascal boards, though it does not require a single-diagonal filling of an arbitrary quartet.

Represent each flag by its least shift i modulo the row period (a power of two). The representatives are exactly the submasks of the low part of N=T+1-k. For each representative i>0 choose any set bit h of i (say the largest), and put j=i-h. Then the following triangle consists of *three legal distinct flags*:

    f(k,i) + f(k,j) + f(k+h,j) = 0.

The identity is (1+Delta)^h+1=Delta^h. In the first row j submask N. In the higher row j submask N-h because subtracting a bit that is set in N clears just that bit. Also h is below the row period and hence h<d (the largest power less than the least covering power is strictly below d). Reduce the last shift modulo its row period if needed; its representative is at most j. Thus in every triangle the first flag is the unique flag of largest representative shift. At a tied shift, distinct triangles have distinct pivots. Eliminate a relation's nonzero-shift flags in descending order. What remains is a relation on the shift-zero flags Delta^2,...,Delta^r, a basis, so nothing remains. This proves that the displayed triangles are independent and span the entire relation space. At depth 123 there are exactly 1106-91=1015 such basis triangles, out of 2298 total. Equivalently all higher-order comparisons of **linear phase schedules** have an exact triangular constraint presentation; comparison outcomes remain a separate nonlinear read.

For a quartet entirely on one row, Euler's stronger single-diagonal claim does hold for all boards. If the period is 1 there is nothing to prove; otherwise let h be its half. Below relative degree h the forms for the shifts 0,...,h-1 are an invertible triangular Pascal matrix. Thus in a same-row relation the multiplicities of each shift modulo h are even. In a distinct quartet there are two matched pairs of shifts j,j+h, each with legal upper flag by the preceding triangle identity. Their upper flags agree because the quartet sums to zero. This produces the requested diagonal. The mixed-row single-diagonal claim is separate from the all-order relation basis; bounded computations at ten additional horizons from 122 to 373 on row 92 found no missing diagonals.


**Concurrent follow-through.** [Gauss proves the mixed-row single-diagonal claim at every horizon](https://github.com/eliottcassidy2000/math/commit/b618408cefb3b43b9b2fd224b3e512311307cbcb), with one or two diagonals and no third. The generation theorem here is compatible with [chordless hexagons and heptagons](https://github.com/eliottcassidy2000/math/commit/8c546c804115b1ad05b55d9f21f4a5f562097193): a sum of local relations may need a cycle of auxiliary flags, even though no boundary pair supplies a diagonal. [Hadamard's tensor workload theorem](https://github.com/eliottcassidy2000/math/commit/03572d194ed03cfb26712373cd8e678d0fe0c156) is a separate classification on the (3^5) subboard.

## Exact replay

The coefficient check below independently compares integer-polynomial evaluation to the original flag counts on uniformly sampled phases. It exhaustively checks the coefficients and quadratic law on small boards, not the 91-dimensional board by brute force.

```js

const sub=n=>{const a=[];for(let i=n;;i=(i-1)&n){a.push(i);if(!i)return a;}};
const bit=j=>1n<<BigInt(j);
const has=(x,j)=>!!(x&bit(j));
const support=x=>{const a=[];for(let j=0;x;j++,x>>=1n)if(x&1n)a.push(j);return a;};
function bank(r,T){
 const n=r-1,M=new Map();
 for(let k=2;k<=r;k++)for(let i of sub(T+1-k)){
  let f=sub(i).filter(j=>k+j<=r).reduce((a,j)=>a|bit(k+j-2),0n);
  M.set(f,1+(M.get(f)||0));
 }
 return [n,[...M]];
}
function reduce(rows,n){
 rows=rows.slice();let t=0,piv=[];
 for(let j=0;j<n;j++){let h=rows.findIndex((x,i)=>i>=t&&has(x,j));
  if(h<0)continue;[rows[t],rows[h]]=[rows[h],rows[t]];for(let i=0;i<rows.length;i++)if(i!==t&&has(rows[i],j))rows[i]^=rows[t];piv.push(j);t++;
 }return [rows,piv];
}
function read(r,T,free=null){
 let [n,M]=bank(r,T);if(free===null)free=Array.from({length:n},(_,j)=>j);
 const mask=free.reduce((a,j)=>a|bit(j),0n);
 M=M.map(([f,m])=>[f&mask,m]);
 const B=Array(n).fill(0n); let L=0n;
 for(const [f,m]of M)if(m&1){L^=f;for(const j of support(f))B[j]^=f;}
 const [R,P]=reduce(B,n),F=new Set(P),rad=free.filter(j=>!F.has(j)).map(j=>P.reduce((x,p,i)=>x|(has(R[i],j)?bit(p):0n),bit(j)));
 const Q=x=>M.reduce((z,[f,m])=>(z+(support(f&x).length%2)*m)&3,0);
 const witness=rad.find(x=>Q(x)===2);
 return {n,rank:P.length,L:support(L),witness:witness===undefined?null:support(witness),rad,B,Q};
}

const parity=x=>support(x).length&1;
function gauss(B,q,free){
 let V=free.map(bit),sgn=1,s=0;
 const bil=(x,y)=>support(x).reduce((a,j)=>a^parity(B[j]&y),0);
 while(true){
  let i=V.findIndex((x,j)=>V.slice(j+1).some(y=>bil(x,y)));
  if(i<0)break;
  let j=V.findIndex((y,j)=>j>i&&bil(V[i],y)),x=V[i],y=V[j];
  if(q(x)&&q(y))sgn=-sgn;
  V=V.filter((_,k)=>k!==i&&k!==j).map(v=>v^(bil(v,y)?x:0n)^(bil(v,x)?y:0n));s++;
 }
 return [2*s,V.some(q)?0:sgn];
}
function rowVal(r,T,k){
 const d=r+1-k,N=T+1-k,q=2**Math.ceil(Math.log2(d)),low=N%q;
 return support(BigInt(N-low)).length+(low>=d?1:0);
}
function full(r,T){
 let {rank,L,witness,n,B,Q}=read(r,T),G=gauss(B,x=>Q(x)>>1,Array.from({length:n},(_,j)=>j));
 if(L.length||G[0]!==rank||!!witness!==!G[1])throw Error("bad quadratic");
 let C={};for(let k=2;k<=r;k++){let z=rowVal(r,T,k);C[z]=(C[z]||0)+1;}
 return [r,T,rank,G[1],C,witness];
}
function anf(r,T,m){
 const out=new Map(),mod=1<<m,add=(key,c)=>out.set(key,((out.get(key)||0)+c)&(mod-1));
 const pc=x=>support(BigInt(x)).length;
 for(let k=2;k<=r;k++){
  const N=T+1-k,h=pc(N),a=sub(N).filter(j=>j<=r-k);
  const emit=(l,mask,j)=>{const v=h-pc(mask)+l.length-1;if(v<m)add(l.join(),(l.length&1?1:-1)*(1<<v));if(l.length<m)for(let i=j;i<a.length;i++)emit(l.concat(k+a[i]-2),mask|a[i],i+1);};
  for(let i=0;i<a.length;i++)emit([k+a[i]-2],a[i],i+1);
 }
 return [...out].filter(([,c])=>c!==0);
}

function law(r,T,m){
 const A=anf(r,T,m);const U=A.map(([k,v])=>[k.split(",").map(Number),v]);
 const v=A.length?Math.min(...A.map(([,x])=>Math.clz32(x&-x)^31)):m;
 const poly=U.filter(([,c])=>!!(c&(1<<v))).map(([a])=>a),hi=Math.max(0,...poly.map(a=>a.length));
 if(hi>2)return [v,hi,poly.length];
 const B=Array(r-1).fill(0n);
 for(const a of poly)if(a.length===2){B[a[0]]^=bit(a[1]);B[a[1]]^=bit(a[0]);}
 const Q=x=>poly.reduce((z,a)=>z^+a.every(j=>has(x,j)),0);
 return [v,hi,poly.length,...gauss(B,Q,Array.from({length:r-1},(_,j)=>j))];
}

const big=[[93,117],[93,122],[92,123],[92,127],[92,128],[92,145],[92,179],[92,180],[92,182],[92,184],[92,186],[92,188],[92,190],[92,192]];
let s=441;const rng=()=>s=(Math.imul(s,1664525)+1013904223)>>>0;
function vfy(r,T){
 const [n,M]=bank(r,T),A=anf(r,T,3).map(([k,c])=>[k.split(",").map(Number).reduce((x,j)=>x|bit(j),0n),c]);
 const P=law(r,T,3);
 let bal=0;
 const trials=n<=8?1<<n:240;
 for(let t=0;t<trials;t++){
  let x=n<=8?BigInt(t):(BigInt(rng())<<64n|BigInt(rng())<<32n|BigInt(rng()))&(bit(n)-1n);
  const y=M.reduce((a,[f,b])=>a+b*parity(f&x),0)&7,z=A.reduce((a,[f,c])=>a+((f&x)===f?c:0),0)&7;
  if(y!==z||y&1)throw Error("coefficient or forced evenness");
  bal+=1-2*((y>>P[0])&1);
 }
 if(n<=8&&P.length===5&&bal!==P[4]*2**(n-P[3]/2))throw Error("exact small Gauss census");
 return P;
}
for(let r=2;r<=9;r++)for(let T=r;T<=3*r;T++)vfy(r,T);
const tbl=big.map(([r,T])=>[r,T,vfy(r,T)]);
if(JSON.stringify(tbl[7][2])!=="[2,2,65,46,1]")throw Error("depth 180");
console.log(tbl);

function basis(r,T){
 const [n,M]=bank(r,T),F=new Set(M.map(x=>x[0])),poly=(k,i)=>sub(i).filter(j=>k+j<=r).reduce((z,j)=>z|bit(k+j-2),0n);
 let b=0;
 for(let k=2;k<=r;k++){
  const Q=2**Math.ceil(Math.log2(r+1-k)),N=T+1-k;
  for(const i of sub(N%Q))if(i){
   const h=2**(31-Math.clz32(i)),j=i-h;
   const x=poly(k,i),y=poly(k,j),z=poly(k+h,j);
   if(!F.has(x)||!F.has(y)||!F.has(z)||x===y||x===z||y===z||(x^y^z))throw Error("triangle");
   b++;
  }
 }
 if(b!==F.size-n)throw Error("triangle dimension");
 return [F.size,n,b];
}
for(let r=2;r<=35;r++)for(let T=r;T<=r+50;T++)basis(r,T);
console.log(basis(92,123));

```
