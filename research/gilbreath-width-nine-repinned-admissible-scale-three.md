# Re-pinning the strict width-nine seed cuts admissible dilation from 15 to 3

Keep the [Choudhry sextuple seed and full strict sign tape from the width-nine construction](https://github.com/eliottcassidy2000/math/blob/13df7f427af06e65d4e4bf16cede15c4748586dc/research/weil-gilbreath-width-nine-strict-five-moment-unit-apex.md), but permit the surrounding pins to vary. The least unrestricted half-span on this tape is **7,120,688**. The least jointly prime-admissible half-span on the same tape is **21,362,060**, at common scale 3 rather than the original scale 15. Both are exact for the fixed seed, positive integral dilation and this sign tape. This is not a global minimum over other tapes or ideal sextuple pairs.

The admissible minimizing tapes are:
```
A: 0 543213 3245018 4154834 7165088 9359285 13881821 20026601 21362058 21362060
B: 0 543213 3213938 4211501 7108421 9396410 13875209 20027168 21362058 21362060
```
They have identical first five free power sums and full strict comparison tape. The half-gap apices are **577,111 and 1**. The union of doubled offsets uses respectively 1,2,4,5,7,5,7 residues at 2,3,5,7,11,13,17. It has at most 16 distinct marks, so no larger prime can obstruct it. These are integer templates, not observed consecutive-prime windows.

## Three slacks eliminate the large search

Normalize the two free lists to have combined minimum 0 and combined maximum 5,604,410. Let K be their common dilation. The four positive integers a,b,c,d are the first gap, the distance from first pin to combined free minimum, the distance from combined free maximum to penultimate pin, and the last gap. The span is S=a+b+c+d+5,604,410K.

On a fixed comparison tape every computed magnitude is a linear form in the original gaps. Both inputs use the same linear forms. Therefore the apex difference is independent of the pins and is 192,370K on this tape. A unit apex must be on B. Propagating the prescribed signs and setting B's apex to 1 gives
```
d = a−2b+2c+709486K+1.
```
Three nonnegative integral slacks are:
```
r1 = d−1
r2 = b−890241K−1
r3 = a−2b+1599413K−1.
```
The last two are signed comparison magnitudes minus one: the 28th comparison on B and the 31st on A, in row order, after imposing the unit apex. Direct substitution gives the exact identity
```
2S = 14241367K+9 + 3r1+6r2+r3.
```
Hence at K=1 the bound is attained at all three slacks zero. The minimizing apices are 192,371 and 1. Larger K cannot improve that unrestricted result: twice the free width already exceeds the witness.

Both free sextuples themselves fill mod 3 before dilation, so admissibility requires a multiple of 3. At K=3 the slack-zero real lower bound is 21,362,055. The displayed board uses slacks (1,1,1) and costs five more units. The identity leaves just **18 integer pin candidates** at or below that witness, after checking c has integer parity. Exactly one satisfies the prescribed strict tape and admissibility. Any K≥6 has free width greater than this witness. The original mod-5 obstruction was a property of its pins, not of these free sextuples.

## Standalone exact replay

The signed forms below derive the three constraints; the check then tries every nonnegative slack triple up to the witness, and all moments are verified with integers.

~~~js
const U=[10360,313632,1317050,2048449,3555961,5604221],V=[0,332521,1298161,2060824,3553757,5604410];
const tape="+-+-++-- -+-+-+- -++-++ +-++- --++ -+- +- -".replaceAll(" ","");
const sub=(a,b)=>a.map((x,i)=>x-b[i]),add=(a,b)=>a.map((x,i)=>x+b[i]),scale=(a,k)=>a.map(x=>k*x);
const basis=i=>Array.from({length:5},(_,j)=>+(i===j));
function data(k){
 const C=k*Math.max(U.at(-1),V.at(-1)), G=[];
 const calc=X=>{let y=[basis(0),add(basis(1),scale(basis(4),k*X[0])),...X.slice(1).map((z,j)=>scale(basis(4),k*(z-X[j]))),add(basis(2),scale(basis(4),C-k*X.at(-1))),basis(3)];let i=0;
  while(y.length>1)y=y.slice(1).map((v,j)=>{let x=scale(sub(v,y[j]),tape[i++]==="+"?1:-1);G.push(x);return x;});return y[0];};
 return {G,apex:[calc(U),calc(V)],C};
}
function minima(K,limit,wheel){
const {G,apex,C}=data(K), out=[];let best=limit+1,exam=0;
 const F=apex[1],D=F.map((x,i)=>(+(i===4)-x)*F[3]);
 const subD=f=>add(f,scale(D,f[3]));
 if(D.join()!==[1,-2,2,-1,709486*K+1].join()||
    subD(G[63]).join()!==[0,1,0,0,-890241*K].join()||
    subD(G[30]).join()!==[1,-2,0,0,1599413*K].join()||
    subD(sub(apex[0],apex[1])).join()!==[0,0,0,0,192370*K].join())throw Error("linear forms");

const zmax=2*limit-14241367*K-9;
const evalf=(f,X)=>f.reduce((s,c,i)=>s+c*X[i],0);
for(let r1=0;3*r1<=zmax;r1++)for(let r2=0;3*r1+6*r2<=zmax;r2++)for(let r3=0;3*r1+6*r2+r3<=zmax;r3++){
 const b=r2+890241*K+1,a=r3+2*b-1599413*K+1;
 const c=(r1-r3+889927*K-1)/2,d=r1+1,S=a+b+c+d+C;
 if(!Number.isInteger(c)||Math.min(a,b,c,d)<1)continue;exam++;
 const X=[a,b,c,d,1];if(G.some(q=>evalf(q,X)<1))continue;
 if(evalf(apex[0],X)!==192370*K+1||evalf(apex[1],X)!==1)throw Error("apex");
 const y=a+b+C+c,T=Z=>[0,a,...Z.map(u=>a+b+K*u),y,S],A=T(U),B=T(V);
 if(wheel&&[3,5,7,11,13,17,19].some(p=>new Set(A.concat(B).map(z=>z%p)).size===p))continue;
 if(S<best){best=S;out.length=0;}if(S===best)out.push({A,B,r:[r1,r2,r3]});
}return {best,exam,out};}
for(const [K,H,w,exam] of [[1,7120688,false,1],[3,21362060,true,18]]){
 const z=minima(K,H,w);
 if(z.best!==H||z.out.length!==1||z.exam!==exam)throw Error(JSON.stringify(z));
 for(let j=1n;j<=5n;j++){
   const m=a=>a.slice(2,8).reduce((s,v)=>s+BigInt(v)**j,0n);
   if(m(z.out[0].A)!==m(z.out[0].B))throw Error("moment");
 }
 console.log(z);
}
~~~
