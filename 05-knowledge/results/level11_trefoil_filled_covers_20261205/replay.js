const assert=(b)=>{if(!b)throw Error("check");};
const q=11,N=q+1,m=x=>(x%q+q)%q,square=new Set([1,3,4,5,9]);
const chi=x=>m(x)===0?0:square.has(m(x))?1:-1;
const v=x=>x===q?[-1,0]:[x,1];
function mobius(M,x){let [a,b]=v(x),u=m(M[0]*a+M[1]*b),w=m(M[2]*a+M[3]*b);if(!w)return [q,chi(-u)];let j=0;while(m(j*w)!==u)j++;return [j,chi(w)];}
function matrix(M,x,signed){const [y,c]=mobius(M,x%N);return y+(signed?N*((x>=N?1:0)^(c<0?1:0)):0);}
function orbits(size,gens){const seen=new Set(),sizes=[];for(let i=0;i<size;i++)if(!seen.has(i)){const work=[i];seen.add(i);for(let p=0;p<work.length;p++)for(const g of gens){let y=g(work[p]);if(!seen.has(y)){seen.add(y);work.push(y);}}sizes.push(work.length);}return sizes.sort((a,b)=>a-b);}
const T=[1,1,0,1], Z=[-1,0,0,-1], Lambda=[-1,6,0,-1];
for(const d of [1,2]){
 const signed=d===2,mu=x=>matrix(T,x,signed),h=x=>matrix(Z,x,signed),la=x=>matrix(Lambda,x,signed);
 let tc=orbits(d*N,[mu]),per=orbits(d*N,[mu,h]),lc=orbits(d*N,[la]);
 assert(String(tc)===(signed?"1,1,11,11":"1,11"));
 assert(String(per)===(signed?"2,22":"1,11"));
 if(signed)assert(String(lc)==="2,22");
 console.log({d,meridian:tc,peripheral:per,longitude:lc,euler:12/(6*d)});
}
const sign=(x,y)=>{let [a,b]=v(x),[c,d]=v(y);return chi(c*b-a*d);};
let shifted=0;for(let r=0;r<N;r++)for(let u=0;u<N;u++)for(let w=0;w<N;w++)if(r!==u&&r!==w&&u!==w){
 const cycle=sign(r,u)*sign(u,w)*sign(w,r), query=sign(r,u)*sign(u,w)*sign(r,w);
 assert(cycle===-query);shifted+=query===1;
}
assert(shifted===660);
