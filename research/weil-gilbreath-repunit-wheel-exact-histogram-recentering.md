# Exact local recentering on the nine cap-42 wheel addresses

The [sharp two-block variation law](https://github.com/eliottcassidy2000/math/blob/9b519b4aceea64e9121c759321771777ee4fbfb8/research/hardy-mersenne-sharp-total-variation-constant-and-carry-variance.md) explains why the balanced histogram need not be the best address selector. Here is an exact, finite counterpart at the specific spacing-150 Gilbreath wheel, not an asymptotic application of that law.

Write n=512U+1 where U consists of two 12-bit blocks (leading zeros allowed). The nine compatible start addresses mod 4095 are 449,659,1289,1814,2024,2654,3179,3389,4019. The fixed suffix absorbs all sixteen shifts; at each fixed upper weight the sixteen binary histograms are determined. For each address r and weight w, let C(r,w) count the corresponding words, with a second table C11(r,w) additionally requiring all sixteen marked positions to be nonzero mod 11. This is an integer sieve only.

The most even **single** weight on the nine addresses is w=13 before and after the prime-11 gate, not the balanced w=12. Its total variation from uniform is `3824/91836` before the gate and `648/16524` after it (about 0.04164 and 0.03922). More strongly, a positive mixture of weights lying in [5,14] gives an **exactly uniform** distribution on the nine addresses, separately before and after the gate (the mixtures are different). No nonnegative mixture supported in an interval of span at most eight can do so. The mixture means assigning the listed weight to **each word** of a given weight class, then normalizing on the words that pass. It gives up one fixed histogram; the component histograms may be named and kept separately. It does not assert that the *same* mixture works before and after the extra gate.

For an address r, the sum of the two chunks is (r−1)·8 modulo 4095, since 512·8≡1. For every first chunk x, at most two values of the second chunk meet this condition. Enumerate these and accumulate their combined popcount. For the width bound, every interval of span≤8 can be padded to one of the eleven nine-weight runs in 3,…,21; all other columns are zero. In each run the nine-by-nine exact count matrix is nonsingular, and its solution for the flat vector has a negative coefficient. The positive integer certificates for the interval [5,14] and all 22 exact infeasibility checks are below.

This is the local CRT counterpart of [switching the observation basis](https://github.com/eliottcassidy2000/abstract-structures/blob/a3a8dcfe7134995c37b5a4f6453b9d5573ec55be/abstract-concepts/mersenne-histogram-rank-one-error-cancellation.md) before charging bias. The [cap-42 gap collision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-actual-tied-sharp-gap-42.md) supplies the marked shapes, while the [seven-chunk veto](https://github.com/eliottcassidy2000/math/blob/f9d1b256aec39c217c0d4b61347b52221c4239bc/research/weil-gilbreath-seven-chunk-inventory-prime-veto.md) is an independent demonstration that a uniform wheel never supplies a prime realization by itself.

```js
const H=[0,2,42,54,68,80,120,144,150,152,194,200,222,228,270,294],q=4095;
const wheel=Array.from({length:q},(_,i)=>i).filter(r=>[3,5,7,13].every(p=>H.every(h=>(r+h)%p!==0)));
const pc=Array.from({length:q+1},(_,i)=>i.toString(2).replace(/0/g,"").length);
const C=Array.from({length:25},()=>wheel.map(()=>[0,0]));
for(let j=0;j<wheel.length;j++){
 const s=((wheel[j]-1)*8%q+q)%q;
 for(let x=0;x<=q;x++){let y=(s-x+q)%q;do{
  const n=512*(x+4096*y)+1,w=pc[x]+pc[y];
  C[w][j][0]++;
  if(H.every(h=>(n+h)%11!==0))C[w][j][1]++;
  y+=q;
 }while(y<=q);}
}
const specs=[[[5,6,7,8,9,10,12,13,14],["511199953241","19842535264","207682078247","48297311096","209026271980","52071567024","75449117120","157338755264","13073952640"],"276368123058176"],[[5,6,7,8,9,10,11,12,14],["62780979004","10780020523","17746197074","8425784262","2330492159","13997496144","7355256104","5304766917","2100451145"],"3608932288142"]];
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
const rat=(a,b=1n)=>{let g=gcd(a,b);if(b<0n)g=-g;return[a/g,b/g]};
const mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),sub=(a,b)=>rat(a[0]*b[1]-b[0]*a[1],a[1]*b[1]),div=(a,b)=>rat(a[0]*b[1],a[1]*b[0]);
for(let m=0;m<2;m++){
 const [I,P,D]=specs[m];
 for(let j=0;j<9;j++)if(I.reduce((s,w,i)=>s+BigInt(C[w][j][m])*BigInt(P[i]),0n)!==BigInt(D))throw "balance";
 for(let z=3;z<=13;z++){
  const A=Array.from({length:9},(_,j)=>[...Array.from({length:9},(_,i)=>C[z+i][j][m]),1].map(x=>rat(BigInt(x))));
  for(let k=0;k<9;k++){
   let b=k;while(b<9&&!A[b][k][0])b++;if(b===9)throw "singular";
   [A[k],A[b]]=[A[b],A[k]];const pivot=A[k][k];A[k]=A[k].map(x=>div(x,pivot));
   for(let i=0;i<9;i++)if(i!==k){const f=A[i][k];A[i]=A[i].map((x,j)=>sub(x,mul(f,A[k][j])));}
  }
  if(A.every(row=>row[9][0]>=0n))throw "shorter mix";
 }
}

for(let m=0;m<2;m++){
 let best=-1,nr=0,dr=1;
 for(let w=0;w<=24;w++){
  const v=C[w].map(x=>x[m]),s=v.reduce((a,b)=>a+b,0);
  if(!s)continue;
  const n=v.reduce((a,b)=>a+Math.abs(9*b-s),0),d=18*s;
  if(best===-1||n*dr<nr*d){best=w;nr=n;dr=d;}
 }
 if(best!==13)throw "single-weight optimum";
}
```
