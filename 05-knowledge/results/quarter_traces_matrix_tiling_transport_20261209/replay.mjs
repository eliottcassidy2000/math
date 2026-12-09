// node replay.mjs
const ck=(x,s)=>{if(!x)throw Error(s);},eq=(a,b)=>String(a)===String(b);
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n));
const mul=(a,b)=>{const o=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>o[i+j]+=x*y));return o;};
for(let r=0n;r<=9n;r++){
 const C=-28n-9n**r, u=3n**r, A=[C,0n,1n];
 const B=add(mul(A,A),[16n*C]),G=add(mul(B,B),[4096n*C,-16384n]);
 const cub=S=>[-C*(S+4n)-64n,C-4n*S-16n,-S,1n];
 ck(eq(mul([C,-4n,1n],mul(cub(-2n-u),cub(-2n+u))),G),"dynatomic factorization");
 if(r){const im=x=>((x*x+Number(C%3n))%3+3)%3;for(let x=0;x<3;x++)ck(im(im(im(x)))!==x,"mod-3 odd obstruction");}
}
const mm=(A,B)=>A.map(row=>row.map((_,j)=>row.reduce((s,x,k)=>s+x*B[k][j],0)));
const E=[[1,0],[0,2]],O=[[3,1],[0,2]];
ck(eq(mm(O,O),[[9,5],[0,4]])&&eq(mm(O,E),[[3,2],[0,4]])&&eq(mm(E,O),[[3,1],[0,4]]),"Collatz affine products");
const P=[[1,1],[0,1]],Q=[[1,0],[1,1]],PQ=mm(P,Q),QP=mm(Q,P);
ck(PQ[0][1]===QP[0][1]&&PQ[1][0]===QP[1][0]&&mm(PQ,P)[0][1]!==mm(QP,P)[0][1],"diagonal counterexample");
function scores(m){
 const e=[[0,2],[0,3],[1,3]],s=[0,0,0,0];
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)s[j===i+1||m>>e.findIndex(([a,b])=>a===i&&b===j)&1?i:j]++;
 return s.sort();
}
ck(eq(scores(1),[1,1,2,2])&&eq(scores(2),[1,1,2,2]),"same strong endpoint class");
const traceContribution=(U,L)=>2*(U&L).toString(2).split("1").length-2;
ck(traceContribution(1,1)===2&&traceContribution(1,2)===0,"trace overlap");
const gcd=(a,b)=>b?gcd(b,a%b):a;
function *perm(m,s=[]){if(s.length===m)yield s;else for(let i=0;i<m;i++)if(!s.includes(i))yield*perm(m,[...s,i]);}
function lens(p){const seen=new Set(),L=[];for(let i=0;i<p.length;i++)if(!seen.has(i)){let k=i,l=0;while(!seen.has(k)){seen.add(k);l++;k=p[k];}L.push(l);}return L;}
function cells(p,t){
 const m=p.length,S=new Set();let c=0;
 for(let i=0;i<m;i++)for(let j=0;j<m;j++)if(i!==j&&!S.has(i*m+j)){
  c++;let a=i,b=j;
  while(!S.has(a*m+b)){S.add(a*m+b);[a,b]=t?[p[b],p[a]]:[p[a],p[b]];}
 }return c;
}
const target=[[1,1],[3,3],[16,13],[218,144],[9608,5158],[1540944,778084]];
for(let m=1;m<=6;m++){
 let u=0n,w=0n,n=0n;
 for(const pi of perm(m)){
   n++;const L=lens(pi);let a=0,b=0;
   L.forEach((l,i)=>{a+=l-1;b+=l%2?(l-1)/2:l-2+gcd(l,l/2+1);
     for(let j=i+1;j<L.length;j++){const g=gcd(l,L[j]);a+=2*g;b+=g*gcd(2,l*L[j]/g);}
   });
   ck(cells(pi,0)===a&&cells(pi,1)===b,"cell orbit formula");
   u+=1n<<BigInt(a);w+=(1n<<BigInt(a))+(1n<<BigInt(b));
 }
 ck(eq([u/n,w/(2n*n)],target[m-1]),"Burnside table");
}
console.log("quadratic trace factorization and affine products, diagonal memory, and transpose Burnside replay passed");
