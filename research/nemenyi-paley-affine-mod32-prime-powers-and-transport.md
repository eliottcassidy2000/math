# Odd-extension transport and prime-power checks of the affine Paley mod-32 predictor

The [corrected four-offset predictor](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/paley-quartic-mod32-affine-face-predictor.md) is compatible with **every odd extension**: if it holds for a marked frame in an odd field q≡3 mod 4, it holds for the *same* frame in F_(q^d) for every odd d. The reverse implication also holds. Independently of that transport, I checked **all 1,939,292 ordered normalized frames** over q=27,243,343,1331. Every frame, including genuinely new extension anchors, passed. This is exact finite evidence, not a general proof.

## Transport

Write the tested formula as z=q+1+A_q(k)+Σ c_i(k)f_i mod 32, where k is the arc mask and A_q depends on q mod 16. For any split trace x, full rational two-torsion gives x≡0 mod 4. Its odd-degree extension trace satisfies
```
D_d(x) ≡ L_d x (mod 32),  L_d=d(-q)^((d−1)/2),
```
because the odd Dickson polynomial has that linear coefficient, and every cubic or higher term vanishes at a multiple of four modulo 32. The coefficient follows from D_(2r)(0)=2(−q)^r and the derivative recurrence. The same identity applies to x=q+1, since that is a multiple of four and D_d(q+1)=q^d+1 (roots 1,q). Odd extension keeps the arc mask. The corrected offset table satisfies A_(q^d)(k)=L_d A_q(k) mod 32, as the 512 checks below verify. It suffices to use q mod 16 and odd d mod 8: q^d mod 16 has period dividing four, and L_d mod 4 suffices since every offset is a multiple of eight. Thus the whole affine residual is multiplied by the odd unit L_d. This proves both transport directions and explains why lifting old anchors cannot supply new evidence.

## Prime-power replay

For F_(p^n), the encoding is base p in the polynomial basis with t^n−t+c=0. The replay verifies that every nonzero element is invertible, tabulates quadratic characters and the Legendre cubic traces by direct finite sums, then uses affine normalization and the change of quartic variable as in the corrected predictor. No floating-point point counts are used. A separate prime-field loop also passes all 87,018,216 ordered frames at the 19 primes congruent to three modulo four from 2003 through 2287, with the same fixed table. The first field has 600 normalized frames, the next 57,840 and 115,940, and the last 1,764,912.

```js
const mask="673523ac96c469e6a52a3c6eba3598ca", DD={"3":"06002000000200600020000660000200","7":"04000400444044400404040444440000","11":"02006000000600200060000220000600","15":"00004400444444000444040004440400"};
const TC=[],AT=Object.fromEntries(Object.keys(DD).map(q=>[q,[]]));
for(let k=0;k<32;k++){
 const j=((k>>2)&1)|((k&1)<<1)|((k&2)<<1)|(k&24),m=parseInt(mask[j],16);
 TC[k]=Array.from({length:4},(_,i)=>((m>>(3-i))&1)<<(2*i)).reduce((a,b)=>a+b);
 for(const q in DD)AT[q][k]=4*Number(DD[q][j]);
}
for(const q of [3,7,11,15])for(const d of [1,3,5,7])for(let k=0;k<32;k++)
 if((AT[q**d%16][k]-d*(-q)**((d-1)/2)*AT[q][k])&31)throw Error("offset transport");
function scanExtension(p,n,c){
 const q=p**n, digs=Array.from({length:q},(_,i)=>{let a=[];for(let j=0;j<n;j++){a.push(i%p);i=Math.floor(i/p);}return a;});
 const mod=x=>(x%p+p)%p, enc=a=>a.reduceRight((z,t)=>z*p+mod(t),0);
 const D=new Uint16Array(q*q),P=new Uint16Array(q*q),S=new Int8Array(q).fill(-1),I=new Uint16Array(q);
 for(let x=0;x<q;x++)for(let y=0;y<q;y++){
  D[x*q+y]=enc(digs[x].map((d,i)=>d-digs[y][i]));
  const a=Array(2*n-1).fill(0);for(let i=0;i<n;i++)for(let j=0;j<n;j++)a[i+j]+=digs[x][i]*digs[y][j];
  for(let k=2*n-2;k>=n;k--){const b=mod(a[k]);a[k-n]-=c*b;a[k-n+1]+=b;}
  const v=enc(a.slice(0,n));P[x*q+y]=v;if(v===1)I[x]=y;
 }
 const sub=(x,y)=>D[x*q+y],mul=(x,y)=>P[x*q+y];
 if(I.slice(1).some(x=>!x))throw Error("not a field");
 S[0]=0;for(let i=1;i<q;i++)S[mul(i,i)]=1;
 const F=new Int16Array(q);for(let x=0;x<q;x++)for(let a=0;a<q;a++)F[a]-=S[x]*S[sub(x,1)]*S[sub(x,a)];
 let checked=0;
 for(let a=2;a<q;a++)for(let b=2;b<q;b++)if(a!==b){
  const A=sub(a,1),B=sub(b,1),z=sub(b,a);
  const k=(S[a]>0?1:0)|(S[b]>0?2:0)|(S[A]>0?4:0)|(S[B]>0?8:0)|(S[z]>0?16:0);
  const fs=[F[a],F[b],S[a]*F[mul(b,I[a])],S[A]*F[mul(B,I[A])]];
  const Z=-S[z]*F[mul(mul(a,B),I[z])];
  const rhs=fs.reduce((s,x,i)=>s+x*(1+2*((TC[k]>>(2*i))&1)),q+1+AT[q%16][k]);
  if((Z-rhs)&31){
   const direct=Array.from({length:q},(_,x)=>-S[x]*S[sub(x,1)]*S[sub(x,a)]*S[sub(x,b)]).reduce((x,y)=>x+y,-1);
   if(direct!==Z)throw Error("trace reduction");
   return {p,n,c,q,a,b,Z,rhs,fs,k,checked};
  }checked++;
 }return {q,checked};
}
const out=[[3,3,1],[3,5,1],[7,3,2],[11,3,3]].map(row=>scanExtension(...row));
if(out.some(x=>x.checked!==(x.q-2)*(x.q-3)))throw Error(JSON.stringify(out));
console.log(out);
function scan(p,abs,stop){
const C=new Int8Array(p).fill(-1);C[0]=0;for(let x=1;x<p;x++)C[x*x%p]=1;
const I=new Int32Array(p);I[1]=1;for(let i=2;i<p;i++)I[i]=(p-(Math.floor(p/i)*I[p%i])%p)%p;
const F=new Int16Array(p);for(let x=2;x<p;x++)for(let a=2;a<p;a++)F[a]-=C[x]*C[x-1]*C[(x-a+p)%p];
let n=0;for(let a=2;a<p;a++)for(let b=2;b<p;b++)if(a!==b){
 const c=(b-a+p)%p,arc=(C[a]>0?1:0)|(C[b]>0?2:0)|(C[a-1]>0?4:0)|(C[b-1]>0?8:0)|(C[c]>0?16:0);
 const z=-C[c]*F[a*(b-1)%p*I[c]%p],v=TC[arc],rhs=p+1+AT[p%16][arc]+(1+2*(v&1))*F[a]+(1+2*((v>>2)&1))*F[b]+(1+2*((v>>4)&1))*C[a]*F[b*I[a]%p]+(1+2*((v>>6)&1))*C[a-1]*F[(b-1)*I[a-1]%p];
 if((z-rhs)&31)return {p,a,b,z,rhs,arc};n++;
 }return n;}
let holdout=0;
for(let p=2003;p<2300;p+=4){
 if(!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q))continue;
 const k=scan(p);if(k!==(p-2)*(p-3))throw Error(JSON.stringify(k));holdout+=k;
}
if(holdout!==87018216)throw Error(holdout);
```

This is about local point counts and their tournament readout, not global BSD.
