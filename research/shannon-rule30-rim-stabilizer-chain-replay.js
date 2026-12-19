function run(k){
 const N=1<<k,id=Uint16Array.from({length:N},(_,i)=>i);
 const comp=(a,b)=>{const c=new Uint16Array(N);for(let x=0;x<N;x++)c[x]=a[b[x]];return c;};
 const inv=a=>{const b=new Uint16Array(N);for(let x=0;x<N;x++)b[a[x]]=x;return b;};
 function letter(r){return Uint16Array.from(id,x=>{let y=x;const B=j=>j===0?1:j===-1?0:x>>(j-1)&1;for(let j=1;j<=k;j++){
 const u=B(j-1),v=B(j-2);y^=((u*(1^(r>>(j-1)&1)))^(v*(1^(r>>j&1)))^(u*v))<<(j-1);}return y;});}
 const G=[],g=letter(0),letters=Array.from({length:1<<(k+1)},(_,i)=>letter(i));const original=letters.flatMap(a=>[comp(a,g),comp(g,a)]);
 function chains(){const T=[];for(let i=0;i<N;i++){const s=G.filter(x=>x.l>=i).map(x=>x.p),p=[],q=[],O=[i];p[i]=q[i]=id;
 for(let j=0;j<O.length;j++){const x=O[j];for(const u of s){const y=u[x];if(!p[y]){O.push(y);p[y]=comp(u,p[x]);q[y]=inv(p[y]);}}}
 T.push({s,p,q,O});}return T;}
 let T=chains();
 function sift(p,start){for(let i=start;i<N;i++)if(p[i]!==i){const q=T[i].q[p[i]];if(!q)return {p,l:i};p=comp(q,p);}return null;}
 for(const p of original){const fail=sift(p,0);if(fail){G.push(fail);T=chains();}}
 check:while(true){for(let i=0;i<N;i++){const {s,p,q,O}=T[i];
 if(O.length===1)continue;
 for(const x of O)for(const a of s){const y=a[x];const h=comp(q[y],comp(a,p[x]));const fail=sift(h,i+1);if(fail){G.push(fail);T=chains();continue check;}}}break;}
 const sizes={};let log2=0;for(const {O} of T){if(O.length>1)sizes[O.length]=(sizes[O.length]??0)+1;log2+=Math.log2(O.length);}
 return {k,log2,sizes};
}
for(let k=3;k<=7;k++){const r=run(k);if(r.log2!==[6,12,24,46,89][k-3])throw Error(JSON.stringify(r));console.log(r);}
