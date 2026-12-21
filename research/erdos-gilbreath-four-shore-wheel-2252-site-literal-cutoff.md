# Four shores on the 5,7,11,13 wheel: sharp raw and literal widths

Extending [Hadamard's three-shore CRT and literal transfer](https://github.com/eliottcassidy2000/math/blob/d77080ae4378a206db0332c57b1ca4a974307147/research/hadamard-gilbreath-three-shore-wheel-crt-permutation-cap.md), take the four labels 0,1,2,3 and the measured primes 5,7,11,13, all coprime to the affine half-gap drift s. The sharp four-wheel widths are **4,006** with only site admissibility and **2,252** with a nonzero literal binary third row. The respective drift classes mod 5,005 are **±1434** and **±731**. The extremal literal tape at s=4274 and root phase 3838 has 1,413 ones in its third row.

## CRT permutation and height conditions

Divide positions by two mod the odd wheel and absorb the root as a translation of the starting index. For transformed index u=s i, each wheel prime forbids at most one label, namely the least nonnegative residue of −u at that prime if it is less than four. A site is blocked precisely when all four forbidden labels occur. As there are exactly four primes, the blocked sites are the 24 permutations of these labels under CRT. For a fixed s, multiply the twenty-four residues by s^(-1) mod 5,005 and take the largest gap between consecutive blockers, subtracting one. Taking every unit inverse enumerates every drift/root regime exactly, with no prime search.

To test the physical third row, set A_i=s i+b_i and choose a positive drift representative greater than 3. The offsets then increase strictly. The first differences are signed positive and the second absolute differences are |b_(i+2)−2b_(i+1)+b_i|. Hence appending d after labels a,b,c produces height ||d−2c+b|−|c−2b+a||. Track the last three labels and whether a one has occurred. For each such state retain only the longest eligible suffix: future legality and the nonzero flag depend only on the state. At every site seed every legal length-three suffix; extend lengths only if the new height is at most one. This optimizes over all subwindows, not just maximal raw gaps. No gap shorter than the best literal witness can improve it.

## Standalone replay and witness

```js
const ps=[5,7,11,13], M=5005;
const gcd=(x,y)=>y?gcd(y,x%y):x;
const good=new Uint8Array(M), blocked=[];
for(let i=0;i<M;i++){
 let m=15;
 for(const p of ps){const b=(p-i%p)%p;if(b<4)m&=~(1<<b)}
 good[i]=m;if(!m)blocked.push(i);
}
const inv=[];
for(let u=1;u<M;u++)if(gcd(u,M)===1)
 for(let s=1;s<M;s++)if(u*s%M===1){inv[u]=s;break}
const raw=[];
for(let u=1;u<M;u++)if(inv[u]){
 const z=blocked.map(x=>x*u%M).sort((a,b)=>a-b);
 for(let i=0;i<z.length;i++){
  const a=z[i]+1,L=(i+1===z.length?z[0]+M:z[i+1])-a;
  raw.push([u,a,L]);
 }
}
raw.sort((a,b)=>b[2]-a[2]);
const maxima=raw.filter(r=>r[2]===raw[0][2]).map(r=>inv[r[0]]);
const delta=(a,b,c,d)=>Math.abs(Math.abs(d-2*c+b)-Math.abs(c-2*b+a));
const T=Array.from({length:64},(_,q)=>Array.from({length:4},(_,r)=>delta(q>>4,(q>>2)&3,q&3,r)));
let win=0, slopes=new Set, inspected=0;
for(const [u,a,L] of raw){
 if(L<win)break;
 inspected++;
 let x=new Int32Array(64),y=new Int32Array(64),X=x.slice(),Y=y.slice(),m1=0,m2=0,best=0;
 let j=a*inv[u]%M;
 for(let t=0;t<L;t++){
  let m=good[j]; X.fill(0); Y.fill(0);
  for(let q=0;q<64;q++)if(x[q]||y[q])for(let r=0;r<4;r++)if(m>>r&1){
   const n=((q<<2)&63)|r,e=T[q][r];
   if(e>1)continue;
   if(e===0&&x[q])X[n]=Math.max(X[n],x[q]+1);
   if(y[q])Y[n]=Math.max(Y[n],y[q]+1);
   if(e===1&&x[q])Y[n]=Math.max(Y[n],x[q]+1);
  }
  for(let b=0;b<4;b++)if(m1>>b&1)for(let c=0;c<4;c++)if(m2>>c&1)
   for(let r=0;r<4;r++)if(m>>r&1)X[16*b+4*c+r]=Math.max(X[16*b+4*c+r],3);
  for(const n of Y)if(n>best)best=n;
  [x,X]=[X,x];[y,Y]=[Y,y];m1=m2;m2=m;j=(j+inv[u])%M;
 }
 if(best>win){win=best;slopes.clear()}
 if(best===win)slopes.add(inv[u]);
}
if(blocked.length!==24||raw[0][2]!==4006||win!==2252||inspected!==76||
   [...slopes].sort((a,b)=>a-b).join()!=="731,4274")throw Error("wrong maxima");
console.log({rawWidth:raw[0][2],rawSlopes:maxima,literalWidth:win,literalSlopes:[...slopes]});
const word="01002201010010100221200123311330021201022100133101000122100221001001220022120011001133002200102010212001101002210010010100212001132312120212010022001121101330022001221001000110112120011001110000101002211010012223221200123311331011001020100133112200213120100101002212010221123332112113231132311213321100012332110001100102200110012233211000122322120011001222111100212002120100221001000122112120033002120100100012210010001220021201013321101002210022100100111002212021200101000112111233223200110010221001011010021200113231132312133221200110012331001000122111100011002212110100111000010001331001001222100220012211010001221112210010001101021312010010100221200232311323112201022010100113300212001233211331122002120011001133100100102031312002120021312120021200212010022100100012210022001100101002132311233113300213300221132311010001221002210010011100133200330021201001000122100133112211222100100213312010011323113231213300220101001013300220012332232001100102200113311233211000122100100122211212001223223310010010201011000110022331001001010022121133211233321100102201022010100012200123321100011010022001100102010010010221101000110012221001002120021200102212132311221002200110010100001001122100100011211323113231122010022100221001001110013320011001010021200102031312001100102211110010100212211233321100011002212010100101330022001221001000122112120011002120100100012210010022120021201022110100011211123311323121330033100101101002212001221123332210010220101001133002200102010110001100221211010010201001000133110100111001332001331201000122002233101000122100220011001010000100122211010001100102211323112201022010022100133112200212001100101000010010201001331122002331002211110021220023231132311233221200110010133211000122322120011001022001100111000010100221001001222112120102211010000100102210010001220021312010021201002200122113323121201022010100101000112111233223200110010220011011123321100012211010022100122210010021330022001022111100012210022100100101000010001331001002120010220102201010001221112210010021201021200110010100001001022110133112200233100100112332110011323223231123322120011001013300220102010010001121121312132311233211000122100100122210022001331101002120010203131200110012331011001010022121112211233321100133211010010100011000133100100012200212001100";
if(word.length!==2252)throw Error("witness length");
let weight=0;
for(let j=0;j<word.length;j++){
 if(!ps.every(p=>(3838+2*4274*j+2*Number(word[j]))%p))throw Error("blocked witness");
 if(j+3<word.length){const h=delta(...word.slice(j,j+4).split("").map(Number));if(h>1)throw Error("nonbinary");weight+=h}
}
if(weight!==1413)throw Error("witness weight");
```

The explicit tape is admissible for the four specified wheel primes only. The width exclusion applies to actual consecutive-prime blocks in the specified four-shore model with all sites above 13; the attaining examples are not asserted to be prime blocks.
