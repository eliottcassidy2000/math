# The Gilbreath comparison tape needs a third moment at width six

Extending [Kaczynski's width-four signed tape and first-moment repair](https://github.com/eliottcassidy2000/math/blob/b18e4d543ae9a26c9fc45a313bd85bc25c4ae89c/research/gilbreath-complete-sign-masks-hidden-prefix-moment.md), pin the first and last gap and the total span. Width means the number of successive gaps. Keep the signs, including zero, of every comparison at every row of the absolute-difference triangle. At widths 4, 5, and 6 respectively, the first **1, 2, and 3** cumulative-offset power sums are sufficient, and one fewer is not sufficient even with the full comparison tape. The last two failures can retain **all** residues to any preassigned finite wheel precision, including multiplicities, and are jointly admissible templates. They are not claimed as unconditional prime windows.

## Explicit width five and six examples

Each displayed sequence includes the initial offset 0:

    width 5: (0,1,3,12,14,20) vs (0,1,4,11,14,20).
    width 6: (0,14,16,29,32,51,52) vs (0,14,17,26,34,51,52).

The width-five free pair has common sum 15, and the two apices are 3 and 1. In width six the free triples are (16,29,32) and (17,26,34), each with sum 77 and square sum 2121. Their apices are 4 and 1. The signs by row, both windows, are

    - + - + - / - - + + / 0 + - / + - / -.

The first counterexample with **no ties anywhere** in width six has span 54:

    (0,4,6,21,25,53,54) vs (0,4,7,18,27,53,54).

The free triples have common sum 52 and square sum 1102. The apices are 1 and 6; both complete sign rows are

    - + - + - / + - + + / - + - / + - / -.

For example the top of the strict comparison triangle is (9,11,10) → (2,1) → 1 versus (1,9,7) → (8,2) → 6. Exhaustively checking ascending spans gives first width-six failure at 52 (two pairs there), or 54 with strict comparisons only (four pairs there). The minima are for integer templates with pinned endpoints, not for prime windows.

## Why the stated number of moments is sufficient

Let x_i be the sorted cumulative offsets, x_0=0. Knowing x_1, x_(w−1), x_w leaves w−3 unknowns. After subtracting the pinned contributions, their first w−3 power sums determine all elementary symmetric coefficients by Newton identities over the integers. The roots, sorted, recover every gap, so the signs are not needed on the sufficient side. The examples show two or fewer exact moments can miss the apex. At width four, even no moments with full signs fails: (0,1,3,12,13) and (0,1,4,12,13) give apices 5 and 1.

## Comparison to primes and to finite wheels

Fix any finite bank of moduli and choose an even M divisible by all of them and all primes≤14. Multiply every offset by M. All offset residues at every named modulus are now literally the same, with multiplicity, and the indicated equal moments remain equal; apices multiply by M. Put the two templates at origins separated by a multiple of M larger than their span. Their joint 14-point set is admissible: modulo the primes≤14 all marks coincide, and larger primes see at most 14 sites. In either separate span one can force all **unmarked** sites to be composite by assigning each a different guard prime exceeding the total span and using CRT for the overall origin. None of these guards divides a marked difference. Dickson's conjecture would therefore realize both as consecutive-prime windows with the same marked residue data. This is conditional; a direct sieve of all 788,053 width-six windows of odd primes through 12,000,000 found no pair matching the pinned data, first two exact moments and complete sign tape with different apex, even before imposing a named wheel bank.

The structural distinction is between a polynomial statistic and the actual marked offsets. First and second moments can leave different unordered triples even when every comparison is recorded. A third moment recovers the omitted cubic coefficient. This is the same reason a sum plus square sum does not completely specify three marked roots.

## Exact normalized-span replay

~~~js
const H=54, buckets=new Map;
for(let a=2;a<=H-4;a++)for(let b=a+1;b<=H-3;b++)for(let c=b+1;c<=H-2;c++){
 const k=[a+b+c,a*a+b*b+c*c].join();
 if(!buckets.has(k))buckets.set(k,[]);buckets.get(k).push([a,b,c]);
}
function signed(x){
 let y=x.slice(1).map((v,i)=>v-x[i]),s=0,ties=0;
 while(y.length>1){const z=[];for(let i=1;i<y.length;i++){
  const d=y[i]-y[i-1];s=s*3+1+Math.sign(d);ties+=Number(!d);z.push(Math.abs(d));
 }y=z;}
 return [s,y[0],ties];
}
function minSpan(strict){
 for(let S=6;S<=H;S++){
  const out=[];
  for(const B of buckets.values())for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++){
   const a=B[i],b=B[j],R=Math.max(a[2],b[2]),L=Math.min(a[0],b[0]);
   for(let x=1;x<L;x++)for(let y=R+1;y<S;y++){
    const u=[0,x,...a,y,S],v=[0,x,...b,y,S],A=signed(u),C=signed(v);
    if(A[0]===C[0]&&A[1]!==C[1]&&(!strict||!A[2]&&!C[2]))out.push([u,v,A[1],C[1]]);
   }
  }
  if(out.length)return [S,out];
 }
 throw Error("no example");
}
const [S,A]=minSpan(false),[T,B]=minSpan(true);
if(S!==52||A.length!==2||T!==54||B.length!==4)throw Error(JSON.stringify({S,A,T,B}));
~~~
