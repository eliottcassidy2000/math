# Full order-36 Williamson residues by ternary sign fibers

The seven normalized Williamson quadruples with block length 9
have integer permanents **0, 18, 18, 18, 18, 18, 18 modulo 243**,
in the table below. This evaluates the full 36-row matrices,
not the twelve-row comparison in the
[previous lift note](WILLIAMSON-TERNARY-LIFT.md). Six therefore
have 3-adic valuation exactly two; one remains blind at this
precision. That blind residue is not a zero-permanent claim.

## Enumerate the image, then its sign fibers

Use the full Glynn sum with all signs x∈{−1,1}^n, weighting by
the product of the input signs and the entries of Hx, then
divide by 2^n. The seminar's
[zero-free support observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796888622718989)
lets us restrict modulo 27 when n≡0 mod3. More generally if
HᵀH=0 mod3, y=Hx has zero norm over F_3. If n≡0 mod3 then the
number of zero output coordinates is a multiple of three.
At modulus 27 every term with any such zero vanishes.

Rather than traverse 2^n input signs, row-reduce Hᵀ over F_3.
Its row space is the image of H; in a systematic basis a
full-support output y is determined by the signs on r pivot
coordinates, where r=rank mod3. Fix the first sign to +1
and count the other half by x→−x, which preserves each
Glynn summand. Reject output patterns with any zero outside
the pivot coordinates. For each retained y, solve Hx=y by
row reduction of H itself: choose signs on its n−r free
coordinates and keep the solution precisely when every
pivot coordinate is also a sign. Ternary bitsets update
these two Gray-code loops exactly. This enumerates every
contributing full-support state once up to global sign,
without requiring any special Paley form.

## Keep two more ternary digits using cyclic symmetry

For an actual length-nine cyclic Williamson matrix, rotate
all four packets simultaneously. The Glynn term is invariant
and the rotation has order nine. At modulus 243, terms
with six or more zeros already vanish. Terms with exactly
three zeros have valuation at least three, so all orbits
of size nine vanish after summation. A fixed state has all
entries constant in each nine-cycle; its output zeros are
a multiple of nine, not three. Therefore the only possible
three-zero correction comes from states fixed by rotation
by three positions, which are determined by twelve signs.
Those states are all tested separately. They give no
three-zero states for any of these seven matrices.

This yields the full mod-243 calculation, not merely an
extrapolation from the mod-27 count. For larger original
Williamson matrices of block length 3^e the same 36-row
calculation can be used as the index-nine quotient modulo 27,
but does not give their full mod-243 residues.

## Exact census

A column label is a four-bit mask for the positive entries
at distances 1,2,3,4 of a symmetric circulant with first
entry +1. The replay exhausts all sorted quadruples of the
16 masks against the four nontrivial autocorrelation equations,
rather than assuming the list. Row and column sign equivalence
does not change the valuation.

| Block masks | rank F_3 | half full-support outputs | half retained inputs | permanent mod 243 |
|---|---:|---:|---:|---:|
| 1,2,4,8 | 16 | 176 | 276984 | 0 |
| 1,5,6,13 | 18 | 228 | 50040 | 18 |
| 1,6,6,14 | 18 | 444 | 105336 | 18 |
| 2,6,7,12 | 18 | 336 | 65880 | 18 |
| 2,12,12,13 | 18 | 444 | 105336 | 18 |
| 5,5,7,8 | 18 | 444 | 105336 | 18 |
| 5,8,12,14 | 18 | 228 | 50040 | 18 |

For independent controls, the same image-fiber method gives
18 modulo 27 at Paley orders 12 and 24 and agrees with
direct subset DP in both cases. The replay below is exact integer
arithmetic at each specified modulus (run under Node).

```js
const mod=(a,p=3)=>(a%p+p)%p;
const W=[[1,2,3,4],[-2,1,-4,3],[-3,4,1,-2],[-4,-3,2,1]];
const tr=A=>A[0].map((_,j)=>A.map(r=>r[j]));
function rref(A,track=false){
 const n=A.length,P=[],M=A.map(r=>r.map(x=>mod(x))),T=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
 for(let j=0;j<M[0].length&&P.length<n;j++){
  let i=P.length,k=i;while(k<n&&!M[k][j])k++;
  if(k===n)continue;
  [M[i],M[k]]=[M[k],M[i]];[T[i],T[k]]=[T[k],T[i]];
  const q=M[i][j];if(q===2){M[i]=M[i].map(x=>2*x%3);if(track)T[i]=T[i].map(x=>2*x%3);}
  for(let h=0;h<n;h++)if(h!==i&&M[h][j]){
   const c=M[h][j];M[h]=M[h].map((x,k)=>mod(x-c*M[i][k]));
   if(track)T[h]=T[h].map((x,k)=>mod(x-c*T[i][k]));
  }
  P.push(j);
 }
 return {M,P,T};
}
const pats=[[1,2,4,8],[1,5,6,13],[1,6,6,14],[2,6,7,12],[2,12,12,13],[5,5,7,8],[5,8,12,14]];
const build=(masks,n=9)=>{
 const rows=masks.map(i=>Array.from({length:n},(_,j)=>j?((i>>(Math.min(j,n-j)-1))&1?1:-1):1));
 return Array.from({length:4*n},(_,i)=>Array.from({length:4*n},(_,j)=>{
  const t=W[Math.floor(i/n)][Math.floor(j/n)];
  return Math.sign(t)*rows[Math.abs(t)-1][mod(j%n-i%n,n)];
 }));
};
const mask=a=>{let z=0,o=0;for(let i=0;i<a.length;i++){const q=mod(a[i]);if(q===0)z|=1<<i;else if(q===1)o|=1<<i;}return [z,o];};
const dots=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
function solve(A, modulus=243, periodThree=false){
 const n=A.length;
 const Y=rref(tr(A)),X=rref(A,true),r=X.P.length;
 if(Y.P.length!==r)throw Error("rank mismatch");
 const QY=Array.from({length:n},(_,i)=>i).filter(i=>!Y.P.includes(i)), QX=Array.from({length:n},(_,i)=>i).filter(i=>!X.P.includes(i));
 if(QY.length>30||QX.length>30)throw Error("mask width");
 if(A.some((_,i)=>A.some((_,j)=>mod(A.reduce((s,row)=>s+row[i]*row[j],0)))))throw Error("isotropic outputs required");
 if(n%3)throw Error("dimension must be a multiple of three");
 const scan=(initial,changes,visit)=>{
  let [z,o]=mask(initial), neg=0, counts=0;
  const Full=(1<<initial.length)-1;
  const P=changes.map(row=>row.reduce((s,v,j)=>s|(mod(v)===1?1<<j:0),0));
  const Q=changes.map(row=>row.reduce((s,v,j)=>s|(mod(v)===2?1<<j:0),0));
  for(let t=0;t<1<<changes.length;t++){
   if(t){
    const b=t&-t,i=31-Math.clz32(b);
    const p=neg&b?Q[i]:P[i],q=neg&b?P[i]:Q[i];
    const zz=z,oo=o,tt=Full&~(z|o);
    z=(zz&~(p|q))|(p&tt)|(q&oo);
    o=(oo&~(p|q))|(p&zz)|(q&tt);
    neg^=b;
   }
   if(!z){counts++;if(visit)visit(neg,o);}
  }
  return counts;
 };
 const Yrows=Y.M.slice(0,r).map(row=>QY.map(j=>row[j]));
 const Xcols=QX.map(j=>X.M.slice(0,r).map(row=>-row[j]));
 const groups=Array.from({length:Math.ceil(n/9)},(_,i)=>Math.min(9,n-i*9));
 const L=groups.map((k,g)=>Array.from({length:1<<k},(_,z)=>
   A.map(row=>{let s=0;for(let i=0;i<k;i++)s+=(z>>i&1?-1:1)*row[9*g+i];return s;})));
 let np=0,ans=0;
 const ny=scan(QY.map((_,i)=>Yrows.reduce((s,v)=>s+v[i],0)),Yrows.slice(1),(yn,yo)=>{
  const y=Array(n);
  for(let i=0;i<r;i++)y[Y.P[i]]=i>0&&(yn>>(i-1)&1)?-1:1;
  QY.forEach((j,i)=>y[j]=yo>>i&1?1:-1);
  const rhs=X.T.slice(0,r).map(v=>dots(v,y));
  const off=rhs.map((z,i)=>Xcols.reduce((s,v)=>s+v[i],z));
  np+=scan(off,Xcols,(xn,xo)=>{
   const sub=Array(groups.length).fill(0); let parity=0;
   for(let i=0;i<QX.length;i++)if(xn>>i&1){const j=QX[i];sub[Math.floor(j/9)]|=1<<(j%9);parity^=1;}
   for(let i=0;i<r;i++)if(!(xo>>i&1)){const j=X.P[i];sub[Math.floor(j/9)]|=1<<(j%9);parity^=1;}
   const v=sub.map((z,j)=>L[j][z]);
   let w=parity?-1:1;
   for(let i=0;i<n;i++){
     let q=0;for(let j=0;j<v.length;j++)q+=v[j][i];
     if(mod(q-y[i]))throw Error("fiber");
     w=mod(w*q,modulus);
   }
   ans=mod(ans+w,modulus);
  });
 });
 // one input sign is not fixed; halve the image via y vs -y.
 // two times sum, then normalize the complete sign sum by 2^-n.

 let correction=0, triples=0;
 if(modulus>81){
  if(modulus!==243||n!==36||!periodThree)throw Error("need order-nine rotations");
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){
   const rot=k=>9*Math.floor(k/9)+(k+1)%9;
   if(A[i][j]!==A[rot(i)][rot(j)])throw Error("rotation");
  }
  for(let bits=0;bits<4096;bits++){
   const x=Array.from({length:36},(_,j)=>bits>>(3*Math.floor(j/9)+j%3)&1?-1:1);
   const y=A.map(row=>dots(row,x));
   if(y.reduce((s,q)=>s+(mod(q)===0),0)!==3)continue;
   triples++;
   const w=y.reduce((s,q)=>mod(s*q,modulus),x.reduce((s,q)=>s*q,1));
   correction=mod(correction+w,modulus);
  }
 }
 ans=mod(2*ans+correction,modulus);
 for(let i=0;i<n;i++)ans=mod(((modulus+1)/2)*ans,modulus);
 return {rank:r,halfImage:ny,halfTerms:np,triples,residue:ans};
}

const sets=Array.from({length:16},(_,i)=>build([i,i,i,i],9)[0].slice(0,9));
const ac=sets.map(r=>[1,2,3,4].map(d=>r.reduce((s,x,j)=>s+x*r[(j+d)%9],0)));
const exact=[];
for(let a=0;a<16;a++)for(let b=a;b<16;b++)for(let c=b;c<16;c++)for(let d=c;d<16;d++){
 const row=[a,b,c,d];
 if(ac[0].every((_,j)=>row.reduce((s,k)=>s+ac[k][j],0)===0))exact.push(row);
}
if(JSON.stringify(exact)!==JSON.stringify(pats))throw Error("Williamson census");
const checked=[];
for(const n of [12,24]){
 const q=n-1,sq=new Set(Array.from({length:q-1},(_,i)=>(i+1)**2%q));
 const H=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>
   i===j?1:i===0?1:j===0?-1:sq.has(mod(i-j,q))?1:-1));
 const d=new Uint8Array(1<<n);d[0]=1;
 for(let S=1;S<1<<n;S++){
  let i=-1,z=0;for(let s=S;s;s&=s-1)i++;
  for(let s=S;s;s&=s-1){const b=s&-s;z+=H[i][31-Math.clz32(b)]*d[S^b];}
  d[S]=mod(z,27);
 }
 const x=solve(H,27);
 if(x.residue!==d.at(-1))throw Error("direct DP mismatch");
 console.log({control:n,...x});
}
for(const p of pats){const x=solve(build(p),243,true);checked.push(x.residue);console.log({p,...x});}
if(checked.join()!=="0,18,18,18,18,18,18")throw Error("mod-243 census");

```
