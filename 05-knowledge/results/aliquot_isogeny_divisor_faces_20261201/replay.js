
function ok(b){if(!b)throw Error("verification failed");}
function eq(a,b){ok(JSON.stringify(a)===JSON.stringify(b));}
const primes=[2,3,5,7], levels=[11,15,17,19,21,27,37,43,67,163];
const allowed=new Set([...Array.from({length:19},(_,i)=>i+1),21,25,27,37,43,67,163]);
const divs=n=>Array.from({length:n},(_,i)=>i+1).filter(x=>n%x===0);
const F=n=>divs(n).filter(d=>d>1&&d<n).reduce((a,b)=>a+b,0);
const validSupports=[];
for(let i=1;i<16;i++){
 const a=primes.filter((_,j)=>i>>j&1),d=a.reduce((u,v)=>u*v,1);
 if(allowed.has(d))validSupports.push(d);
}
eq(validSupports.sort((a,b)=>a-b),[2,3,5,6,7,10,14,15,21]);
eq(divs(420).filter(d=>allowed.has(d)),[1,2,3,4,5,6,7,10,12,14,15,21]);
eq(divs(420).filter(d=>levels.includes(d)),[15,21]);
eq([60,84,140,315].map(n=>divs(n).filter(d=>levels.includes(d))),[[15],[21],[],[15,21]]);
eq(divs(420).filter(d=>d>1&&d*F(d)===420),[20,35]);
eq([20,21,10,7].map(F),[21,10,7,0]);
eq([35,12,15,8,6,5].map(F),[12,15,8,6,5,0]);
const cut=[];
function admissibleRoots(a,b,c){
 if(a===0&&b===0)return c===0?["all"]:[];
 if(a===0)return c%b===0&&-c/b>=5?[-c/b]:[];
 const D=b*b-4*a*c;
 if(D<0)return [];
 const root=Math.floor(Math.sqrt(D));
 if(root*root!==D)return [];
 return [...new Set([-b-root,-b+root].filter(v=>v%(2*a)===0&&v/(2*a)>=5).map(v=>v/(2*a)))];
}
for(let i=0;i<=2;i++)for(let j=0;j<=1;j++)for(let k=0;k<=1;k++)for(let l=0;l<=1;l++){
 const f=t=>(2**(i+1)-1)*4**j*(t+1)**k*(t+3)**l
           -2**i*3**j*t**k*(t+2)**l-1
           -2**(2-i)*3**(1-j)*t**(1-k)*(t+2)**(1-l);
 const C=f(0),A=(f(2)-2*f(1)+C)/2,B=f(1)-A-C;
 const r=admissibleRoots(A,B,C);
 if(r.length)cut.push([[i,j,k,l],[A,B,C],r]);
}
eq(cut,[[[0,0,1,1],[0,2,-10],[5]],[[2,0,1,0],[0,0,0],["all"]]]);

console.log('Verified rational faces, divisor intersections, aliquot orbits and all 24 complementary transports.');
