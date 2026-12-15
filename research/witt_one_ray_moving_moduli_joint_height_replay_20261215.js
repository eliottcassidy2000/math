// node witt_single_ray_interval_replay.js
const mod=(x,m)=>(x%m+m)%m;
function merge(a){
 a.sort((x,y)=>x[0]-y[0]||x[1]-y[1]);
 const b=[];
 for(const [l,u] of a){const e=b.at(-1);if(e&&l<=e[1]+1)e[1]=Math.max(e[1],u);else b.push([l,u]);}
 return b;
}
function arc(l,u,m){
 if(l>u)return [];
 if(u-l+1>=m)return [[0,m-1]];
 const p=mod(l,m), q=p+u-l;
 return q<m?[[p,q]]:[[0,q-m],[p,m-1]];
}
function intersect(a,b){
 const out=[];let i=0,j=0;
 while(i<a.length&&j<b.length){
 const l=Math.max(a[i][0],b[j][0]),u=Math.min(a[i][1],b[j][1]);
 if(l<=u)out.push([l,u]);
 if(a[i][1]<b[j][1])i++;else j++;
 } return merge(out);
}
function solve(q,M,marks){
 let suffix=null;
 for(let i=marks.length-1;i>=0;i--){
 const [e,r,L,U]=marks[i],m=q**(e+1);
 let a=M,b=m,u=1,v=0;
 while(b){const h=Math.floor(a/b);[a,b]=[b,a-h*b];[u,v]=[v,u-h*v];}
 if(a!==1)throw Error("not coprime");
 const inv=mod(u,m);
 const lo=Math.ceil((L-r)/M),hi=Math.floor((U-r)/M);
 const A=arc(r*inv+lo,r*inv+hi,m);
 suffix=suffix?intersect(A,merge(suffix.flatMap(([l,u])=>arc(l,u,m)))):A;
 const circular=suffix.length-(suffix.length>=2&&suffix[0][0]===0&&suffix.at(-1)[1]===m-1?1:0);
 if(circular>marks.length-i)throw Error("component estimate");
 }
 return !!suffix?.length;
}
function brute(q,M,marks,i=0,prev=0){
 if(i===marks.length)return true;
 const [e,r,L,U]=marks[i];
 for(let x=L;x<=U;x++)if(mod(x-r,M)===0&&(!i||mod(x-prev,q**(marks[i-1][0]+1))===0)&&brute(q,M,marks,i+1,x))return true;
 return false;
}

// Vary the modulus by mark. Eagerly branch only per mark, never over combinations.
const gcd=(a,b)=>b?gcd(b,a%b):a;
function moving(q,marks) {
 const M=marks.reduce((l,v)=>l/gcd(l,v[4])*v[4],1);
 let suffix=null, cap=0;
 for(let i=marks.length-1;i>=0;i--){
 const [e,r,L,U,M_i]=marks[i],m=q**(e+1);
 let a=M,b=m,u=1,v=0;
 while(b){const h=Math.floor(a/b);[a,b]=[b,a-h*b];[u,v]=[v,u-h*v];}
 if(a!==1)throw Error("not coprime");
 const inv=mod(u,m), lo=Math.ceil((L-r)/M_i),hi=Math.floor((U-r)/M_i);
 const J=M/M_i, ar=[];
 for(let j=lo;j<=Math.min(hi,lo+J-1);j++){
   const base=mod((r+M_i*j)*inv,m),len=Math.floor((hi-j)/J);
   ar.push(...arc(base,base+len,m));cap++;
 }
 const A=merge(ar);
 suffix=suffix?intersect(A,merge(suffix.flatMap(([l,u])=>arc(l,u,m)))):A;
 const count=suffix.length-(suffix.length>=2&&suffix[0][0]===0&&suffix.at(-1)[1]===m-1?1:0);
 if(count>cap)throw Error("arc cap");
 }
 return !!suffix?.length;
}
function exact(q,marks,i=0,prev=0){
 if(i===marks.length)return true;
 const [e,r,L,U,M]=marks[i];
 for(let x=L;x<=U;x++)if(mod(x-r,M)===0&&(!i||mod(x-prev,q**(marks[i-1][0]+1))===0)&&exact(q,marks,i+1,x))return true;
 return false;
}
let rand=1,checks=0;
const R=m=>((rand=(Math.imul(rand,1664525)+1013904223)>>>0)>>>8)%m;
for(const q of [2,3,5])for(let s=0;s<7000;s++){
 const m=q===5?[1,7,11,77]:[1,5,7,35];let k=1+R(4), e=0;const marks=[];
 while(k--){const M=m[R(m.length)],L=R(49)-25;marks.push([e,R(M),L,L+R(55),M]);e+=1+R(2);}
 if(moving(q,marks)!==exact(q,marks))throw Error(JSON.stringify([q,marks]));
 checks++;
}
console.log({checks});
