"use strict";
const eq=(t,label)=>{if(!t)throw Error(label);};
const O=x=>x*(2n*x*x+1n)/3n;
function floorIndex(N){let l=0n,h=1n;while(O(h)<=N)h*=2n;while(h-l>1n){let a=(h+l)/2n;if(O(a)<=N)l=a;else h=a;}return l;}
function sqrt(N){let l=0n,h=1n;while(h*h<=N)h*=2n;while(h-l>1n){let a=(h+l)/2n;if(a*a<=N)l=a;else h=a;}return l;}
const L=340000n,C=11579n;
const exceptions=[17,35,55,61,73,79,80,200,206,213,225,309];
const shifts=[];for(let i=1n;O(i)<=L;i++)shifts.push(O(i));
let f=1n; const mask=(1n<<(L+1n))-1n;
for(let j=1;j<=7;j++){
 const g=f; for(const x of shifts)f|=g<<x;f&=mask;
 if(j<5)continue;
 const bits=f.toString(2).padStart(Number(L)+1,"0");
 const E=[]; for(let i=0;i<=Number(L);i++)if(bits[Number(L)-i]==="0")E.push(i);
 if(j===5)eq(E.length===180&&BigInt(E.at(-1))===C,"five census");
 if(j===6)eq(String(E)===String(exceptions),"six census");
 if(j===7)eq(!E.length,"seven census");
}
const G=a=>O(a)-O(a-1n), a0=floorIndex(L+1n), A=405n;
eq(a0===79n&&G(a0)>C&&G(A+1n)-1n<=L&&G(A)+C<=L,"six-term lift");
const U=O(A+1n)-1n, n=512n;
const boxes=[[6n,2n,336n,1156n],[7n,4n,505n,1833n],[10n,2n,1381n,2690n]];
const good=new Set([1n,2n,3n,5n,6n]);
for(const [k,d,lo,hi] of boxes){
 const B=2n*O(k*n)+6n*O(n), V=O(4n*n);
 eq(lo*n**3n-B-V>=16n*k*n&&hi*n**3n-B<=4n*k**3n*n**3n,"shell endpoints");
 eq(2n*d*k*k*n+d*d*k<=n*n,"quadratic gap");
 for(let S=0n;S<8n;S++){
  const x=good.has(S)?0n:k!==7n||S!==7n?1n:2n;
  eq(good.has((S-k*x*x+32n)%8n),"local square phase");
 }
}
eq(boxes[0][3]>=boxes[1][2]&&boxes[1][3]>=boxes[2][2]&&boxes[2][3]>=8n*boxes[0][2],"shell overlaps");
const shell=336n*n**3n, w=floorIndex(shell-1n);
const W=[shell-1n-O(w),G(w)-1n].reduce((a,b)=>a>b?a:b);
eq(U===44615745n&&W===33186804n&&W<=U,"connectivity below shell");
for(let k=9;k<=45;k++){
 const q=1n<<BigInt(k), b=1n, V=q*q-110n*b*b, s=sqrt(V/2n);
 const a=2n*V>(2n*s+1n)**2n?s+1n:s;
 const idx=[q+9n*b,q+5n*b,q+b,q-8n*b,q-7n*b,2n*q+a,2n*q-a];
 const N=idx.reduce((sum,x)=>sum+O(x),0n);
 eq(N===14n*q**3n+3n*q+4n*q*(110n*b*b+2n*a*a),"unequal identity");
 eq(idx.every(x=>x>0n)&&N% (4n*q)===3n*q&&N-18n*q**3n<=9n*q*q&&18n*q**3n-N<=9n*q*q,"unequal height");
 for(let c=1n;c<=2n*q;c*=2n){
  const maxT=floorIndex(N), B=6n*O(c), cap=B+12n*c**3n;
  const t0=c===q?3n*q:c===q/2n?0n:2n*c;
  eq((N-B-O(t0))%(4n*c)===0n||c>q,"port");
  if(maxT<t0||N<B)continue;
  const t=t0+4n*c*((floorIndex(N-B)-t0)/(4n*c));
  if(O(t)+B>N)continue;
  eq(O(t)+cap<N,"equal-center obstruction");
 }
 if(k===9) console.log("first separated height:",String(N),idx.map(String).join(","));
}
console.log({seed:String(L),sixEndpoint:String(U),shell:String(shell),worstResidual:String(W),sixExceptions:exceptions});
const L7=4796639237271682143n,A8=1548650902n;
eq(2n*A8*(A8+1n)<=L7&&2n*(A8+1n)*(A8+2n)>L7,"eight lift");
eq(O(A8+1n)-1n===2476106562805790335636126518n,"eight endpoint");
const D=x=>(x**3n+5n*x)/6n,T=x=>x*(x+1n)/2n;
const g=new Set([1n,2n,3n,5n,6n]); const n0=4096n;
for(const [k,lo,hi] of [[7n,463n,1833n],[11n,1780n,7102n]]){
 const b=2n*O(k*n0)+6n*O(n0);
 eq(lo*n0**3n-b>=16n*k*n0&&hi*n0**3n-b<=4n*k**3n*n0**3n,"even endpoints");
 eq(lo*3n>4n*(k**3n+3n)&&hi*3n<=16n*k**3n+12n,"even leading margins");
 eq(8n*k*k*n0+16n*k<=n0*n0,"even residual cap");
 for(let s=0n;s<8n;s++){
  let x=g.has(s)?0n:s===7n?2n:1n;eq(g.has((s-k*x*x+64n)%8n),"even phase");
 }
}
const n1=4097n;
for(const [k,lo,hi] of [[9n,127n,490n],[13n,371n,1468n],[7n,63n,232n],[11n,227n,891n],[15n,568n,2253n]]){
 const b=6n*O(n1)+D(k*n1);
 eq((b/n1)%4n===(k+2n)%4n&&b%n1===0n,"odd port");
 eq(lo*n1**3n-b>=4n*n1*k*T(15n)&&hi*n1**3n-b<=4n*n1*k*T((k*n1-1n)/2n),"odd endpoints");
 eq(lo*6n>24n+k**3n&&hi*3n<=12n+2n*k**3n,"odd leading margins");
 eq(8n*k*k*n0+136n*k<=n0*n0,"odd residual cap");
}
eq(new Set(Array.from({length:16},(_,i)=>String(T(BigInt(i))%8n))).size===8,"triangular phases");
console.log("eight-term finite endpoint:",String(O(A8+1n)-1n));
