function search(){
const mem=new Map;
function win(l,a,r,q){
 if(l+a+r<=1)return true;
 if(q<1 || l+r+(q+1)*a>2**q)return false;
 if(a===0)return l+r<=2**q;
 if(q===1)return false;
 if(l>r)[l,r]=[r,l];
 const key=((l*8192+a)*8192+r)*32+q;
 if(mem.has(key))return mem.get(key);
 const P=2**(q-1),k=q-1;
 let ok=false;
 const lo=Math.max(0,Math.ceil((r+q*a-P)/k)),hi=Math.min(a,Math.floor((P-l-a)/k)),mid=(lo+hi)>>1;
 for(let u=0;mid-u>=lo||mid+u<=hi;u++){
  const p=mid-u,q1=mid+u;
  if(p>=lo&&win(l,p,a-p,q-1)&&win(p,a-p,r,q-1)){ok=true;break;}
  if(u&&q1<=hi&&q1>=lo&&win(l,q1,a-q1,q-1)&&win(q1,a-q1,r,q-1)){ok=true;break;}
 }
 if(!ok)for(const [x,y] of [[l,r],[r,l]]){
  const h=Math.min(x,P-a);
  if(h>=Math.max(1,x+y+q*a-P)&&win(x-h,a,y,q-1)){ok=true;break;}
 }
 mem.set(key,ok);return ok;
}
function cap(q){let l=1,r=Math.floor(2**q/(q+1));while(l<r){let m=Math.floor((l+r+1)/2);if(win(0,m,0,q))l=m;else r=m-1;}return l;}
return {win,cap,mem};}

const {win,cap}=search();
const expected=[1,1,1,2,2,4,7,12,22,40,76,142,268];
for(let q=0;q<expected.length;q++)if(cap(q)!==expected[q])throw Error("capacity "+q);
if(!win(0,1,4,3)||win(2,1,2,3))throw Error("ordered histogram distinction");

// Independent exact replay using literal candidate mismatch costs.
function plain(N,q){
 const M=new Map;
 function solve(A,d){
  if(A.filter(x=>x<2).length<=1)return true;
  if(!d)return false;
  const k=A.join("")+"/"+d;
  if(M.has(k))return M.get(k);
  for(let t=1;t<N;t++) if([0,1].every(b=>solve(A.map((x,i)=>Math.min(2,x+Number((i<t)!==Boolean(b)))),d-1))){
   M.set(k,true);return true;
  }
  M.set(k,false);return false;
 }
 return solve(Array(N).fill(0),q);
}
for(let q=0;q<=8;q++)for(let N=1;N<=10;N++)if(plain(N,q)!==win(0,N,0,q))throw Error("literal replay");
