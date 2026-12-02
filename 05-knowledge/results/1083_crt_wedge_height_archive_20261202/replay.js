'use strict';
const ok=(x,m)=>{if(!x)throw Error(m);};
const mod=(x,n)=>(x%n+n)%n;
const squares=new Set(Array.from({length:18},(_,i)=>(i+1)**2%19));
let p=1,steps=new Set();
do {steps.add(p);p=mod(-2*p,57);} while(p!==1);
ok(steps.size===9&&[...steps].every(x=>x%3===1&&squares.has(x%19)),'CRT orbit');
const seen=new Set(),pairs=new Set();let free=0;
for(let x=0;x<57;x++)for(let y=x+1;y<57;y++){
 const d=y-x;if(steps.has(d)||steps.has(57-d))continue;
 free++;
 const a=mod(x+19,57),b=mod(y+19,57),key=(a,b)=>Math.min(a,b)*57+Math.max(a,b);
 pairs.add(Math.min(key(x,y),key(a,b),key(mod(a+19,57),mod(b+19,57))));
}
ok(free===1083&&pairs.size===361,'free edges and layer orbits');
const CRT=(x,b)=>Array.from({length:57},(_,i)=>i).find(i=>i%19===mod(x,19)&&i%3===mod(b,3));
const invX=Array.from({length:57},(_,i)=>CRT(-i,i));
const invB=Array.from({length:57},(_,i)=>CRT(i,-i));
function strides(m){
 const S=new Set();
 const A=new Set([1]);if(m&1)A.add(0);if(m&2)A.add(2);
 for(let j=1;j<57;j++){
  const x=j%19,b=j%3;
  if(x===0?b===(m&4?2:1):squares.has(x)?A.has(b):!A.has(mod(-b,3)))S.add(j);
 }
 ok(S.size===28&&[...S].every(j=>!S.has(57-j)&&S.has(mod(-2*j,57)))&&[...steps].every(j=>S.has(j)),'affine completion');
 return S;
}
function cycle4(S){
 let v=Array(57).fill(0);v[0]=1;
 for(let i=0;i<4;i++){
  const t=Array(57).fill(0);for(let j=0;j<57;j++)for(const d of S)t[(j+d)%57]+=v[j];
  v=t;
 }
 return 57*v[0]/4;
}
const expect=[190323,190323,157491,161595,178011,178011,157491,161595],S=expect.map((_,i)=>strides(i));
for(let i=0;i<8;i++)ok(cycle4(S[i])===expect[i],'four-cycle count');
for(const [a,b,P] of [[0,1,invX],[4,5,invX],[2,6,invB],[3,7,invB]])
 for(let i=0;i<57;i++)for(let j=0;j<57;j++)
  ok(S[a].has(mod(j-i,57))===S[b].has(mod(P[j]-P[i],57)),'explicit isomorphism');
function H(r){
 const n=r.length,N=1<<n,D=new Int32Array(N*n);
 for(let i=0;i<n;i++){
  ok(!(r[i]>>i&1),'no loops');for(let j=i+1;j<n;j++)ok((r[i]>>j&1)+(r[j]>>i&1)===1,'tournament');
  D[(1<<i)*n+i]=1;
 }
 for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(D[s*n+i])for(let a=r[i]&~s;a;a&=a-1){
  const j=31-Math.clz32(a&-a);D[(s|1<<j)*n+j]+=D[s*n+i];
 }
 return D.slice((N-1)*n).reduce((a,b)=>a+b,0);
}
const r=[18,488,27,49,290,261,61,381,77];
ok(H(r)===1083,'exact base');r[2]^=1<<8;r[8]^=1<<2;ok(H(r)===1085,'exact upper');
const T=n=>n*(n+1)*(n+2)/6;
for(const [h,want] of [[203,[0,0,2]],[1083,[0,0,2]],[1299,[6,5,7]]]){
 const got=[0,0,0];
 for(let n=0;2*T(n)<=h;n++)for(let e=0;e<=2;e++)for(let a=0;a<=n;a++)for(let b=0;b<=n+e;b++){
  const q=h-T(n-a)-T(n+a)-T(n+e-b)-T(n+e+b);
  for(let t=0;T(t)<=q;t++)if(T(t)===q)got[e]++;
 }
 ok(got.every((v,i)=>v===want[i]),'center-gap inverse');
}
console.log('1083 free pairs, 361 layer orbits, four affine classes; exact 1083 to 1085 arc and Pollock replay passed.');
