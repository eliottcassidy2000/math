"use strict";
const ck=(x,s)=>{if(!x)throw Error(s)};
const mod=(a,p)=>((a%p)+p)%p;
const prime=n=>n>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(d=>n%d);
function pow(a,n,p){let b=1;for(a=mod(a,p);n>0;n=Math.floor(n/2),a=a*a%p)if(n%2)b=b*a%p;return b}
let primeTests=0,fibers=0,hostTests=0,splitHost=0,examples={};
for(let p=7;p<10000;p+=6)if(prime(p)){
  let s=1;while(s*s%p!==p-3)s++;
  ck(s<p,"degree-one sqrt -3");
  const w=mod((s-1)*pow(2,p-2,p),p);
  ck(pow(w,3,p)===1&&w!==1,"Eisenstein cube root");
  const a=pow(-4,(p-1)/3,p);
  ck(pow(a,3,p)===1,"Kummer Frobenius multiplier");
  const split=pow(2,(p-1)/3,p)===1;
  ck((a===1)===split,"cubic field and theta torsor have the same identity label");
  const tr=mod(a+a*a,p);
  ck(tr===mod(split?2:-1,p),"residue trace 2 or -1");
  const inv12=pow(12,p-2,p);
  let roots=0, r0=0,r1=0;
  for(let r=1;r<p;r++)if(r*r%p*r%p===p-4){
    ++roots;
    const slope=mod((s-1)*pow(r,p-2,p),p);
    const x=mod(slope*slope-r,p),y=mod(slope*(r-x)-s,p);
    ck(x===w*r%p&&y===s,"translation by P is the deck generator");
    const rr0=pow(3*r*r%p,p-2,p),rr1=r*rr0%p;
    ck(rr0===mod(-r*inv12,p)&&rr1===mod(-r*r*inv12,p),"explicit theta residues");
    r0=mod(r0+rr0,p);r1=mod(r1+rr1,p);fibers++;
  }
  ck(roots===(split?3:0)&&r0===0&&r1===0,"three-point fiber and residue cancellation");
  primeTests++;
  if(p%48!==1)continue;
  for(const d of [23,71,167,263].filter(prime))if(p!==d&&pow(p,(d-1)/2,d)===d-1){
    examples[split?"split":"nonsplit"]??={d,p};
    for(let t=0;t<=9;t++){
      const q=48*2**t;
      let g=1,f=0,hasC=false;do{
        g=g*p%q;f++;if(f%2&&g===q-1)hasC=true;
      }while((f%2||g!==1)&&f<=2**(t+1));
      ck(!hasC&&g===1&&f%2===0&&(f&(f-1))===0,"dyadic host splits the unitary pair");
      ck((pow(a,f,p)===1)===split&&mod(pow(a,f,p)+pow(a,2*f,p),p)===tr,"norm pullback preserves cubic return, including conjugate label");
      hostTests++;if(split)splitHost++;
    }
  }
}
const I=[[1n,0n],[0n,1n]],U=[[-1n,-1n],[1n,0n]],V=[[0n,1n],[-1n,-1n]];
const plus=(A,B)=>A.map((row,i)=>row.map((x,j)=>x+B[i][j]));
const scl=(A,z)=>A.map(row=>row.map(x=>x*z));
const minus=(A,B)=>plus(A,scl(B,-1n));
const mm=(A,B)=>A.map(row=>row.map((_,j)=>row.reduce((s,x,k)=>s+x*B[k][j],0n)));
const trans=A=>A.map((row,i)=>row.map((_,j)=>A[j][i]));
const eq=(A,B)=>A.every((row,i)=>row.every((x,j)=>x===B[i][j]));
const met=[[2n,1n],[1n,2n]];
for(const [i,G] of [I,U,V].entries()){
  ck(eq(mm(trans(G),mm(met,G)),met),"pure-unitary Gram loses label");
  for(const p of [5n,7n,13n,31n,601n])for(let m=1n;m<=5n;m++){
    const q=p**m,c=q-1n,H=plus(I,scl(G,c));
    const rho=i===0?q*q:1n+c*c-c;
    ck(eq(mm(trans(H),mm(met,H)),scl(met,rho)),"mixed Gram exact local size");
    const det=H[0][0]*H[1][1]-H[1][0]*H[0][1];
    ck(det===rho&&det%p===(i===0?0n:3n),"split valuation versus nontrivial unit");
    ck(rho<=q*q,"mixed operator norm cap");
  }
}
console.log({primeTests,fibers,hostTests,splitHost,examples});
