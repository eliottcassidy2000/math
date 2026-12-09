'use strict';
function ok(p){if(!p)throw Error("certificate failed");}
const sq=x=>x>=0&&Number.isInteger(Math.sqrt(x));
const E=(x,y)=>x!==y&&sq(x+y);
function common(n,N) {
 if(4*n+1>N)return [];
 const y=[];
 for(let a=2;a*a-1<=N;a++){
  let c=a*a-1;
  if(E(1,c)&&E(c,4*n+1))y.push(c);
 }
 return y;
}
function div(n){let out=[];for(let a=1;a*a<n;a++)if(n%a===0)out.push(a);return out;}
function prime(n){if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;}
let primes=0,composites=0;
for(let n=3;n<=2001;n+=2){
 const D=div(n).map(a=>(n/a-a)**2-1).sort((a,b)=>a-b), C=common(n,Math.max(4*n+1,n*n-2*n));
 ok(JSON.stringify(D)===JSON.stringify(C));
 for(const y of C){
  const a=Math.sqrt(y+1),b=Math.sqrt(y+1+4*n);
  ok((b-a)/2*(b+a)/2===n);
 }
 if(n>=7){
  const P=!E(1,n-1)&&common(n,Math.max(4*n+1,Math.floor(n*n/9))).length===0;
  ok(P===prime(n));if(P)primes++;else composites++;
 }
}
ok(!E(1,14)&&E(1,3)&&E(3,61));
ok(E(1,15)&&E(15,66));
ok(common(65,261).join(',')==='63'&&common(65,4095).join(',')==='63,4095');
ok(common(63,3843).join(',')==='3,323,3843'&&common(61,3599).join(',')==='3599');
const cycle=[50,31,18,46,54,27,37,63,58,42,22,59,41,23,26,55,9,40,60,61,39,10,6,3,33,16,48,52,12,13,51,30,19,45,36,64,17,32,49,15,34,47,53,28,8,1,24,25,56,65,35,29,20,44,5,4,21,43,57,7,2,62,38,11,14];
ok(cycle.length===65&&new Set(cycle).size===65&&cycle.every((x,i)=>x>=1&&x<=65&&E(x,cycle[(i+1)%65])));
for(const t of [2,3,4,9,27])for(let i=1;i<=65;i++)for(let j=i+1;j<=65;j++)
 ok(E(i,j)===E(t*t*i,t*t*j));
function perm(v){if(!v.length)return [[]];return v.flatMap((x,i)=>perm(v.filter((_,j)=>i!==j)).map(p=>[x,...p]));}
const M=[1,2,3,4,5,6], caps=[0,7], arc=(a,b)=>(a===0&&b===7)||(a===7&&b===0)?a===7:a<b;
const paths=perm([0,...M,7]).filter(p=>p.every((x,i)=>!i||arc(p[i-1],x)));
ok(paths.length===65);
const bits=s=>Array.from({length:6},(_,i)=>(s>>i)&1);
const load=b=>[b[0]+b[1],b[2]+b[3],b[4]+b[5]];
const cube=new Map(),bars=new Map();
for(let s=0;s<64;s++){
 const b=bits(s), r=load(b), key=r.join('');
 cube.set(key,(cube.get(key)||0)+1);
 ok(r.slice().reverse().map(x=>2-x).join('')===load(b.slice().reverse().map(x=>1-x)).join(''));
 for(let i=0;i<3;i++){
  let up=0,down=0;for(let j=2*i;j<2*i+2;j++){if(b[j])down++;else up++;}
  ok(up===2-r[i]&&down===r[i]);
 }
 if(!b.some((x,i)=>x&&i&&b[i-1])){
  let a=r.join('');bars.set(a,(bars.get(a)||0)+1);
 }
}
ok(cube.size===27&&[...cube.values()].reduce((a,b)=>a+b,0)===64);
for(const [s,weight] of cube){
 const r=[...s].map(Number);
 for(let i=0;i<3;i++)if(r[i]<2){
  const u=r.slice();u[i]++;
  ok(weight*(2-r[i])===cube.get(u.join(''))*(r[i]+1));
 }
}
let legal=0;
for(const [s,n] of bars){
 const runs=s.match(/1+/g)||[];
 ok(n===runs.reduce((v,w)=>v*(w.length+1),1));
 legal+=n;
}
ok(legal===21);
const result={primes,composites,totalHamiltonian:paths.length,ternaryStates:cube.size,legalFibonacciWords:legal,cycle};
if(typeof console!=="undefined")console.log(JSON.stringify(result));
