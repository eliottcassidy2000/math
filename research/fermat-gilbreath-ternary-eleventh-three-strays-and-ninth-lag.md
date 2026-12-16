# Three stray pairs are necessary for the ternary eleventh Newton correction

The [two-residue Ferrers obstruction](https://github.com/eliottcassidy2000/math/blob/46ecdda2702931491d3701b80740952ed31e1ac2/research/gilbreath-two-residue-newton-exact-ferrers-denominator.md) excludes pure opposite residues at minimal phase support. The next question is how many stray matched pairs must use the third residue. At grade eleven, even **two** such pairs cannot repair it. Thus any distinct-site payment prime to 3 needs **at least 492 flips**, up from the 486 phase floor and the 488 pure-residue exclusion. Three third-residue pairs suffice in the relaxed *signed coefficient lattice*, not necessarily as actual positive distinct-site lists. At grade nine, one pair passes the relaxed test, but its positive site minus its negative site must be **162 mod 243** in the normalized orientation, forcing an aperture of at least 81 just for the two stray sites.

## Why a few extra flips have such a particular form

Let each sign have N sites, and let A_0,A_1,A_2 be signed counts by residue mod 3, summing to zero. Evaluate the signed polynomial at a primitive cube root w. For grade 2k+1 with payment prime to 3, the valuation in w−1 is exactly 2k+1; (w−1)^2 is −3w. In the coordinates (A_0−A_2)+(A_1−A_2)w, both coordinates are divisible by 3^k and their sum is divisible by 3^(k+1). The sum is −3A_2, so all three A_i are divisible by 3^k. Up to permuting residues they must be (3^k,−3^k,0) when N<2·3^k. Translate and, if needed, reflect addresses to make the positive class 0 and the negative class 1. Each extra pair then has equal unsigned counts by residue; pairs put at residues 0 or 1 are absorbed into the arbitrary signed jet coefficients there. Only pairs in class 2 can affect the quotient below. Thus an obstruction with at most two class-2 pairs excludes every physical support through 2(243+2)=490 at grade eleven.

## Quotient calculation and independently checkable rows

In x=z−1 coordinates take coefficients of degrees 1 through L. The lattice columns are the jets of z^r(z³−1)^j for r=0,1 and 1≤j≤L. The constants fix the target to 3^(L/2) times the jet of z−1 (L=8 or 10). Each outlier address x_0=2+3u contributes the vector with entries binom(x_0,i), i=1,…,L. The four row functionals in the replay annihilate all lattice columns modulo their listed moduli. In both cases their reductions mod 3 have rank four (use columns 1,2,5,L for L=8 and 1,2,5,8 for L=10, one-based). Thus the product of the four moduli is the index of their common kernel. For L=8 the first eight alternating columns have determinant 14·3^15; for L=10 the first ten have determinant 143·3^21. Their 3-valuations match those products. The r=0 triangular columns alone have determinant a pure power of 3, so the kernel of the four characters is *exactly* the integer lattice, not merely a relaxation of that lattice.

The replay needs only u mod 243 for L=8, and u mod 19,683 for L=10. Vandermonde's identity makes binom(x+3^b,i) periodic mod 3^(b−floor(log_3 L)) for i≤L: use binom(3^b,j)=(3^b/j)binom(3^b−1,j−1). The stated periods on u shift x_0 by 3^6 and 3^10 respectively.

In grade eleven the 243 distinct single-address outputs give only 7,533 distinct two-address sums. The target (0,0,0,3888) belongs to neither the single-output difference nor the two-sum difference; it does belong to the three-sum difference, which has a witness by the exact join. In grade nine the target is (0,0,0,81). Its one-pair solutions have u−v≡54 mod 81, as asserted. Allowing repeated address residues in these sumsets is intentional; this can only make the physical lower bound stronger as a certificate, and repeated representatives can be separated by full periods in a signed model.

```js
const data={
 8:{d:[9,27,243,243],U:243,R:[[0,0,0,0,0,0,0,1],[0,0,0,0,25,12,12,3],[0,89,219,48,27,207,135,72],[172,214,57,159,78,27,153,9]]},
 10:{d:[27,81,729,6561],U:19683,R:[[0,0,0,0,0,0,0,1,18,18],[0,0,0,0,77,24,78,33,0,27],[0,1,726,6,189,279,513,18,648,405],[70,6141,1050,4671,2142,378,3294,2511,3726,3645]]}
};
const C=(x,k)=>{let y=1n;for(let j=1;j<=k;j++)y=y*(BigInt(x)-BigInt(j-1))/BigInt(j);return y;};
const mod=(x,d)=>Number((x%BigInt(d)+BigInt(d))%BigInt(d));
function replay(L){
 const {d,R,U}=data[L],F=v=>R.map((r,i)=>mod(r.reduce((s,c,j)=>s+BigInt(c)*v[j],0n),d[i]));
 const f=x=>F(Array.from({length:L},(_,i)=>C(x,i+1)));
 for(let r=0;r<2;r++)for(let j=1;j<=L;j++){
  const col=Array.from({length:L},(_,i)=>Array.from({length:j+1},(_,k)=>BigInt((j-k)&1?-1:1)*C(j,k)*C(3*k+r,i+1)).reduce((a,b)=>a+b,0n));
  if(F(col).some(Boolean))throw Error("annihilator");
 }
 const target=f(1).map((x,i)=>x*3**(L/2)%d[i]);
 const add=(a,b)=>a.map((x,i)=>(x+b[i])%d[i]),key=a=>a.reduce((q,x,i)=>q*d[i]+x,0);
 let V=new Map();const all=Array.from({length:U},(_,i)=>f(2+3*i));
 all.forEach((v,i)=>V.set(key(v),[v,i]));
 if(L===8){
  const buckets=new Map(),lags=new Set();let count=0;
  all.forEach((v,i)=>{const k=key(v),a=buckets.get(k)??[];a.push(i);buckets.set(k,a);});
  all.forEach((v,j)=>{for(const i of buckets.get(key(add(v,target)))??[]){count++;lags.add((i-j+U)%81);}});
  if(count!==729||lags.size!==1||!lags.has(54))throw Error("ninth lag");
 }
 if(L===10){
  let S=new Map([[0,[[0,0,0,0],[]]]]);
  for(let t=1;t<=3;t++){
   const B=new Map;for(const [x,i] of V.values())for(const [y,j] of S.values()){
    const z=add(x,y),k=key(z);if(!B.has(k))B.set(k,[z,[...j,i]]);
   }
   S=B;let witness=null;
   for(const [x,j] of S.values()){const q=S.get(key(add(x,target)));if(q){witness=[q[1],j];break;}}
   if(S.size!==[243,7533,21546][t-1]||Boolean(witness)!==(t===3))throw Error("eleventh support");
  }
 }
}
replay(8);replay(10);
```

No distinct-site 492-flip witness is asserted. This is an integer constraint on signed repair masks, not a consecutive-prime argument.
