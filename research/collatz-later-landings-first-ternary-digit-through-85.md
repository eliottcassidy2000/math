# The first live ternary digit selects the later Collatz landing

For the genuine fixed length-(32,32) pair, the third fresh raw-square join from a smaller positive source is excluded through **85 inverses at every later block**, namely j=3q+r with q≥2 and r=1,2 on the initial repeated 110 ascent. This does not exclude the first eligible landing past 76 or other marked pairs. Landing 5 has its own [86-layer certificate](https://github.com/eliottcassidy2000/math/blob/c555a67a59a2ec3f92e32823201b5240490b5cb8/research/collatz-landing-five-excluded-through-86.md). The full-ascent conclusion comes from overlaying the early and late checks, not from using the greater of their cutoffs.

## A disjoint landing selector, not a table seam

In the established affine reverse expression put g=2q+r, j=3q+r, D=2^j, and keep h odd inverses and offset c. Its necessary numerator congruence is

    c ≡ −3^g · 2^l · B₀ / D (mod 3^min(h,g+22)),

where B₀ is the pinned value of the seed in the corresponding ternary quotient. It is a 3-adic unit in every chart. Thus, while c is divisible by 3^h, every possible landing has g≥h. An even inverse doubles c and reveals no new ternary digit. An odd inverse takes c to 2c−3^h and h to h+1. If this first exposes a nonzero digit, exactly g=h is possible. It names q=(h−r)/2, if that is an eligible integer, and through every later inverse this finite valuation of c stays unchanged. If the digit is zero, keep all g≥h+1 together. A terminal still in the shared state is not discarded: all remaining q are priced separately. After the first nonzero digit continue checking the rest of the original congruence; a correct location alone does not certify feasibility.

The height bound is the usual affine reverse lower bound, with the slope ratio increasing by 9/8 at each step in q. Thus a shared branch can be cut if the smallest unresolved q fails the height/continuation test. Integer slope equality uses the intercept, not a strict slope shortcut. The old upper limit 9^q·2^L < 2·8^q·3^L on landing blocks is retained. For the lengths here all affine offsets and denominators in the comparisons are tiny compared with the certified B>2^(10^14) of the fixed family; a strict slope gap dominates the offset. The independent need for a dyadic square, and then for the exact linked-prime filters, is unchanged. As a final fallback, within each common base exponent class the replay intersects shared congruence masks until no further pruning is possible. A removed state cannot be supplied by the other mask on their common gcd, so this fallback is a necessary test as well.

This compresses the later-landing search by not repeating the prefix once for every q. It uses the first nonzero ternary digit, not a signed modular-multiplication seam. The construction covers the no-seam cases too.

| Reverse length | height and ternary | dyadic | final unresolved |
|---:|---:|---:|---:|
|75|7562|53|0|
|76|12874|99|0|
|77|14373|104|0|
|78|108124|1363|0|
|79|125579|1533|0|
|80|143241|1645|0|
|81|953647|15831|0|
|82|1129171|18481|0|
|83|4924167|96551|0|
|84|8056966|167692|0|
|85|9606660|193407|0|

Length 75 reproduces the [published later-block counts](https://github.com/eliottcassidy2000/math/blob/6610e56ecb71de5d9506eb987185a5796a653db5/research/collatz-third-square-join-later-blocks-excluded-through-75.md), which also covers the smaller lengths. For the attached function use the arithmetic declarations `J` through `test3` and the `v_*` / `exactVeto` block of the [56-state replay](https://github.com/eliottcassidy2000/math/blob/750df17c0e51605c179e3a1833191d54df71d439/research/collatz-third-square-join-early-landings-shared-56-state-bank.md). The code below needs neither the 56-state C++ scan nor its existing file driver. For the same count ordering use the prime list length 10003 as in the original linked bank, and append 13121.

```js
function allLater(L,emit) {
 const P2=Array.from({length:1200},(_,i)=>2n**BigInt(i)), P3=Array.from({length:1200},(_,i)=>3n**BigInt(i));
 const counts=[0,0],J=3n**20n,K=92064214136n,P=14755320499n,B=30838685117n;
 let data=[[],[]],last=1;
 for(let q=2;9n**BigInt(q)*P2[L]<2n*8n**BigInt(q)*P3[L];q++){
  last=q;
  for(let r=1;r<=2;r++){
   const j=3*q+r,g=2*q+r,A=P3[g],D=P2[j],d=r===1?7n:10n,k0=Math.max(7,q+1), top=Math.min(L,g+22),M=P3[top],
    B0=mod((32n*J+K)*inv(P,M),M), C=mod(-A*B0*inv(D,M),M), want=Array.from({length:L+1},(_,l)=>mod(C*P2[l],M));
    const cut=Array.from({length:L+1},(_,l)=>Array.from({length:l+1},(_,h)=>A*P2[L]>D*P3[h+L-l]?1:A*P2[L]<D*P3[h+L-l]?-1:0));
    data[r-1][q]={j,g,A,D,d,k0,want,cut,q};
  }
 }
 function prune(T,l,h,c){const z=T.cut[l][h];return z>0||z===0&&(c+P3[h])*P2[L-l]>=-4n*P3[h+L-l];}
 for(let r=1;r<=2;r++){
  const ds=data[r-1],d=r===1?7n:10n;
  function terminal(l,h,c,w,T){
   if(prune(T,l,h,c))return;counts[0]++;
   const H=P3[h],co=c-d*H,ca=T.A*(P2[l]+H);
   let v=0,x=co;while(x%2n===0n){v++;x/=2n;}
   for(let k=T.k0;k<=Math.max(T.k0,Math.floor((v+T.j+5)/3));k++){
     const t=3*k-T.j,N=t+3,n=mod(ca*P2[t]+co,P2[N]);
     let z=n,y=0;if(n!==0n)while(z%2n===0n){y++;z/=2n;}
     if(!n||!(y%2)&&z*H%P2[Math.min(3,N-y)]===1n){counts[1]++;emit([T.j,l,h,String(c),w,T.k0,String(ca),String(co)]);break;}
   }
  }
  function fixed(l,h,c,w,T){
   if(prune(T,l,h,c))return;
   if(l===L){terminal(l,h,c,w,T);return;}
   const m=P3[Math.min(h+1,T.g+22)],c1=2n*c-P3[h];
   fixed(l+1,h,2n*c,w+'0',T);
   if(mod(c1-T.want[l+1],m)===0n)fixed(l+1,h+1,c1,w+'1',T);
  }
  function generic(l,h,c,w){
   const qmin=Math.max(2,Math.ceil((h-r)/2));if(qmin>last||prune(ds[qmin],l,h,c))return;
   if(l===L){
    for(let q=qmin;q<=last;q++){const T=ds[q];if(prune(T,l,h,c))break;terminal(l,h,c,w,T);}
    return;
   }
   generic(l+1,h,2n*c,w+'0');
   let c1=2n*c-P3[h];
   if(c1%P3[h+1]===0n)generic(l+1,h+1,c1,w+'1');
   else if((h-r)%2===0){
    const q=(h-r)/2,T=ds[q];
    if(T&&mod(c1-T.want[l+1],P3[h+1])===0n)fixed(l+1,h+1,c1,w+'1',T);
   }
  }
  generic(1,0,-2n*d,'0');
 }
 return counts;
}


function crt2(a,m,b,n){
 const g=v_gcd(m,n);
 if((a-b)%g)return null;
 const f=n/g, step=f===1n?0n:v_mod((b-a)/g*v_inv(m/g,f),f);
 return [v_mod(a+m*step,m*f),m*f];
}
const orbitBanks=new Map;
function orbit(z){
 let Z=orbitBanks.get(z);if(Z)return Z;
 let x=1,y=1,A=[];const sq=new Uint8Array(z);for(let a=0;a<z;a++)sq[a*a%z]=1;
 do{A.push(y*y%z);[x,y]=[(5*x+12*y)%z,(2*x+5*y)%z];}while(x!==1||y!==1);
 Z=[A,sq];orbitBanks.set(z,Z);return Z;
}
function jointClock(t,ceiling){
 const [F,A,B,phase]=v_classes(t),bases=[];
 for(let ep of v_E)for(let e2 of v_ES)for(let er of phase){
 const u=crt2(ep,v_P-1n,e2,131072n),v=u&&crt2(...u,...er);if(v)bases.push(v);}
 const open=[];
 for(const [e,M] of bases){
 let G=[];
 for(const p of primes){if(p===3||p>ceiling)continue;
  const [v,sq]=orbit(p),d=v.length,g=Number(v_gcd(M,BigInt(d))),span=d/g;
  const a=Number(v_mod(A*F,BigInt(p))),b=Number(v_mod(B*F,BigInt(p)));
  const e0=Number(e%BigInt(d)),step=Number(M%BigInt(d)),mask=new Uint8Array(span);
  for(let z=e0,h=0;h<span;h++,z=(z+step)%d)mask[h]=sq[(a*v[z]+b)%p];
  if(!mask.some(Boolean)){G=[{p,span,mask}];break;}
  if(mask.includes(0))G.push({p,span,mask});
 }
 let proof=null, changed=true;
 while(changed&&!proof){
 changed=false;
 for(let i=0;i<G.length&&!proof;i++){
  let a=G[i];if(!a.mask.some(Boolean)){proof={at:a.p};break;}
  for(let j=0;j<i;j++){
   let b=G[j];const g=gd(a.span,b.span);if(g===1)continue;
   const U=new Uint8Array(g),V=new Uint8Array(g);
   for(let k=0;k<a.span;k++)if(a.mask[k])U[k%g]=1;
   for(let k=0;k<b.span;k++)if(b.mask[k])V[k%g]=1;
   for(let k=0;k<a.span;k++)if(a.mask[k]&&!V[k%g]){a.mask[k]=0;changed=true;}
   for(let k=0;k<b.span;k++)if(b.mask[k]&&!U[k%g]){b.mask[k]=0;changed=true;}
   if(!a.mask.some(Boolean)||!b.mask.some(Boolean)){proof={pair:[a.p,b.p],g};break;}
  }
 }
 }
 if(!proof)open.push([e.toString(),M.toString(),G.length]);
 }
 return [bases.length,open];
}

primes.push(13121);
for(let L=75;L<=85;L++){
 const open=[], counts=allLater(L,t=>{
  let z=check(t); if(z==="open")z=test3(t,3000)||"open";
  if(z==="open" && t[2]>2*Math.floor(t[0]/3)+t[0]%3+20){
    z=exactVeto(t,13121);
    if(z==="open" && !jointClock(t,1000)[1].length)z="joint";
  }
  if(z==="open")open.push(t);
 });
 console.log(L,counts,open.length);
}
```
