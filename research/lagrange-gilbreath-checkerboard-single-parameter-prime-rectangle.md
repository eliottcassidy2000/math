# One admissible 48-tuple carries all four Gilbreath checkerboard corners

**FINITE-EXACT certificate, conditional occurrence.** Start from [the span-22 arithmetic checkerboard](https://github.com/eliottcassidy2000/abstract-structures/blob/948870c4bee2be3ae58046c0a98786f67cbb78dc/concepts/marked-path-jet-comparison/gilbreath-span22-checkerboard-prime-lifts.md), at root class 452 mod 1155 with full preceding four-gap history 2453. Its four corners have prefixes 15 or 33 and suffixes 13534 or 13354, with the same terminal driver state. Separate admissibility certificates do not by themselves force joint occurrence. Here all four are on **one common integer parameter**, with their roots forming an additive rectangle.

Use the same additional composite-guard primes **13, 17, 23** for all four corners. The residue mod 13 is 10 in every corner and excludes the shared skipped site −10. The mod-17 phase is 8 or 4 depending solely on the suffix; it excludes 26 or 30, respectively. The mod-23 phase is 17 or 21 depending solely on the prefix; it excludes 6 or 2, respectively. All other skipped odd sites are already eliminated by 3, 5, 7 or 11. Thus each named varying prime depends on one coordinate, not their XOR: the CRT root choices themselves form a rectangle even though the selected fourth-row word is a checkerboard.

Choose the same permitted residue for all four corners at the other primes through 47. This is possible by the common 14-site envelope. One resulting choice is
```
W  = 614889782588491410
r0 = 80941709186873987
dx = 1176310888430157480
dy = 2025519283820912880
```
The four roots are `W n + r0 + x dx + y dy` for x,y in {0,1}; the blocks are physically disjoint. The 48 affine forms are the twelve selected offsets at each root:
```
-28,-24,-16,-6,0,2,12,14,20,30,36,44
-28,-24,-16,-6,0,2,12,14,20,26,36,44
-28,-24,-16,-6,0,6,12,14,20,30,36,44
-28,-24,-16,-6,0,6,12,14,20,26,36,44
```

For p dividing W every form is a fixed nonzero residue by construction; larger primes exceed 48 and therefore cannot be covered by the 48 roots of the affine forms modulo p. This proves joint Dickson admissibility. If Dickson's conjecture holds, infinitely many single n values realize all four consecutive-prime blocks, with fixed displacements and the same preceding marked history. This does not assert an actual prime occurrence.

## Minimal common prime menu in this fixture

A menu allows different residues in each corner; it is not one common residue bank. Four skipped sites remain in each corner and only 13 can cover two with one residue (it covers −10 and the suffix-dependent site). Thus two new primes cannot suffice. The displayed menu attains three; exhaustively, with maximum prime at most 23 the only attaining menus are {13,17,23} and {13,19,23}. In particular, requiring the coordinate-separable phases does not increase the minimum size. The exact CRT witness and the minimality check are independent of any prime search.

## Replay

```js
const R={out:[{p:452,h:"2453",A:[[-28,-24,-16,-6,0,2,12,14,20,30,36,44],[-28,-24,-16,-6,0,2,12,14,20,26,36,44],[-28,-24,-16,-6,0,6,12,14,20,30,36,44],[-28,-24,-16,-6,0,6,12,14,20,26,36,44]]}]};
const gp=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,j)=>j+2).every(q=>n%q);
const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
const m=(x,p)=>(x%p+p)%p;
function solve(row){
 const {p,h,A}=row,H=A.map(a=>Array.from({length:(a.at(-1)-a[0])/2+1},(_,j)=>a[0]+2*j).filter(x=>!a.includes(x)&&[3,5,7,11].every(q=>m(p+x,q))));
 const U=Array.from({length:100},(_,p)=>p).filter(p=>p>11&&gp(p));
 const ops=A.map((a,i)=>U.map(q=>{let z=new Set(a.map(x=>m(-x,q))),r=new Map([[0,0]]);
  for(let j=0;j<q;j++)if(!z.has(j)){let b=H[i].reduce((b,x,k)=>m(x+j,q)?b:b|1<<k,0);if(b&&!r.has(b))r.set(b,j);}return r;}));
 const P=U.map((p,j)=>j).filter(j=>ops.some(a=>[...a[j].keys()].some(x=>pop(x)>=2)));
 const D=A.map(()=>new Set([0]));let best=Infinity,records=[];
 function rec(j,V,menu){
  if(j===P.length){
   let deficits=V.map((a,i)=>H[i].length-Math.max(...[...a].map(pop))),wide=Math.max(...deficits),s=menu.length+wide,rec={small:menu.map(i=>U[i]),wide,deficits};
   if(s<best){best=s;records=[];}if(s===best)records.push(rec);return;
  }
  rec(j+1,V,menu);const idx=P[j];
  rec(j+1,V.map((a,i)=>new Set([...a].flatMap(x=>[...ops[i][idx].keys()].map(b=>x|b)))),menu.concat(idx));
 }
 rec(0,D,[]);
 return {p,h,H,P:P.map(i=>U[i]),best,records};
}
function limit(row,goal){
 const {p,h,A}=row,H=A.map(a=>Array.from({length:(a.at(-1)-a[0])/2+1},(_,j)=>a[0]+2*j).filter(x=>!a.includes(x)&&[3,5,7,11].every(q=>m(p+x,q))));
 const U=Array.from({length:180},(_,p)=>p).filter(p=>p>11&&gp(p));
 const op=A.map((a,i)=>U.map(q=>{let z=new Set(a.map(x=>m(-x,q))),r=new Map([[0,0]]);
  for(let j=0;j<q;j++)if(!z.has(j)){let b=H[i].reduce((b,x,k)=>m(x+j,q)?b:b|1<<k,0);if(b&&!r.has(b))r.set(b,j);}return r;}));
 const full=H.map(h=>(1<<h.length)-1);
 function cover(I,one){
  let L=new Map([[0,[]]]);
  for(let j of I){let M=new Map;for(let [x,a] of L)for(let [y,r] of one[j])if(!M.has(x|y))M.set(x|y,a.concat([[U[j],r]]));L=M;}
  return L;
 }
 for(let a=goal-1;a<U.length;a++){
  let W=[];
  function rec(j,I){
   if(I.length===goal){let v=op.map((o,i)=>cover(I,o).get(full[i]));if(v.every(x=>x))W.push({P:I.map(j=>U[j]),v});return;}
   for(let k=j;k<=a-(goal-I.length)+1;k++)rec(k+1,I.concat(k));
  }
  rec(0,[]);
  if(W.length)return {p,h,goal,L:U[a],count:W.length,w:W[0]};
 }
 throw Error("no finite menu");
}
const row=R.out.find(x=>x.p===452&&x.h==="2453"),P=Array.from({length:48},(_,i)=>i+1).filter(gp);
const W=P.reduce((s,p)=>s*BigInt(p),1n);
const table=[[452,0,0]];
const phase=new Map;
for(let q of P){
 const fixed=[3,5,7,11].includes(q)?452%q:q===2?1:undefined;
 let a=fixed??Array.from({length:q},(_,i)=>i).find(r=>row.A.every(A=>A.every(x=>m(x+r,q)!==0)));
 let u=q===23?4:0,v=q===17?13:0; // suffix switch 8 -> 4 mod 17
 if(q===13)a=10;if(q===17)a=8;if(q===23)a=17;
 phase.set(q,[a,u,v]);if(a==null)throw Error("common");
}
function crt(j){
 let s=0n,M=1n;for(const [p,r] of phase){let q=BigInt(p),v=BigInt(r[j]);while(s%q!==v)s+=M;M*=q;}return s;
}
const root=crt(0),dx=crt(1)+W,dy=crt(2)+3n*W;
let N=[];
for(let x=0;x<2;x++)for(let y=0;y<2;y++){
 const a=root+BigInt(x)*dx+BigInt(y)*dy,I=row.A[2*x+y];
 for(const p of P)for(const t of I)if((a+BigInt(t))%BigInt(p)===0n)throw Error("retained");
 for(let t=I[0];t<=I.at(-1);t+=2)if(!I.includes(t)&&!P.some(q=>(a+BigInt(t))%BigInt(q)===0n))throw Error("skipped");
 N.push(...I.map(t=>a+BigInt(t)));
}
if(new Set(N).size!==48)throw Error("overlap");
const opt=solve(row),lim=limit(row,opt.best);
if(opt.best!==3||lim.L!==23||lim.count!==2||
 [W,root,dx,dy].map(String).join()!=="614889782588491410,80941709186873987,1176310888430157480,2025519283820912880")throw Error("joint");
```
