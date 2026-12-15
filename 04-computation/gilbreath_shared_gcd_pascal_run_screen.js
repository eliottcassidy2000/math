function windows(xs,w,op,put) {
 let front=[],back=[];
 for(let i=0;i<xs.length;i++){
   if(i>=w){
      if(!front.length)while(back.length){const a=back.pop()[0];front.push([a,front.length?op(a,front.at(-1)[1]):a]);}
      front.pop();
   }
   const a=xs[i];back.push([a,back.length?op(back.at(-1)[1],a):a]);
   if(i>=w-1)put(i-w+1,front.length?op(front.at(-1)[1],back.at(-1)[1]):back.at(-1)[1]);
 }
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const val=a=>a?31-Math.clz32(a&-a):Infinity;
const vals=(a,b)=>a[0]<b[0]?a:a[0]>b[0]?b:[a[0],a[1]^b[1]];
const caps=(a,b)=>[gcd(a[0],b[0]),Math.max(a[1],b[1])];
function all(z,n){
 if(n>=z.length)return [];
 let Y=z.map(a=>a?[val(a),1]:[Infinity,0]);
 for(let i=0,t=n;t;i++,t>>>=1){
   if(!(t&1))continue;
   let e=0;while(t&1){e++;t>>>=1;}const stride=2**i,w=2**e, p=new Array(Y.length-(w-1)*stride);
   for(let r=0;r<stride&&r<p.length;r++){
     const x=[];for(let j=r;j<Y.length;j+=stride)x.push(Y[j]);windows(x,w,vals,(j,v)=>p[r+j*stride]=v);
   }
   Y=p;i+=e-1;t<<=1;
 }
 let Z=[];
 windows(z.map(a=>[a,a]),n+1,caps,(i,[g,H])=>{
   const b=g&&val(g)===Y[i][0]?Y[i][1]:0;
   Z.push(g?[g*b,H-g*((H/g-b)&1),g]:[0,0,0]);
 });
 return Z;
}
function direct(z,i,n) {
 let g=0,H=0;for(let j=0;j<=n;j++){g=gcd(g,z[i+j]);H=Math.max(H,z[i+j]);}if(!g)return [0,0,0];
 let b=0;for(let j=n;;j=(j-1)&n){b^=(z[i+j]/g)&1;if(!j)break;}return [g*b,H-g*((H/g-b)&1),g];
}
function test(){
 let k=0,checks=0;const N=300000, a=new Uint8Array(N+1);a.fill(1,2);for(let i=2;i*i<=N;i++)if(a[i])for(let j=i*i;j<=N;j+=i)a[j]=0;
 let p=[];for(let i=3;i<=N;i++)if(a[i])p.push(i);
 let g=p.slice(1).map((x,i)=>(x-p[i])/2), z=g.slice(1).map((x,i)=>Math.abs(x-g[i]));
 const check=(z,n)=>{const q=all(z,n);for(let i=0;i<q.length;i++){const d=direct(z,i,n);if(q[i].some((a,j)=>a!==d[j]))throw Error([i,n]);checks++;}k++;};
 for(let n of [0,1,2,3,4,6,7,8,10,14,15,21,30,31,45,63,64,93,127,255,511,1023])check(z,n);
 let state=86753;const rand=()=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state;};
 for(let j=0;j<120;j++){const x=Array.from({length:131},()=>{let m=rand(),v=(m>>>10)&15;return v*(1<<((m>>>25)&7));});check(x,(rand()>>>12)%131);}
 return {checks,k};
}
console.log(test());
