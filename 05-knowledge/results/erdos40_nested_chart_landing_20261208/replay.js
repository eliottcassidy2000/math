const p=3,B=5n, mod=x=>(x%3+3)%3;
const F9={
 size:9,
 mul(a,b){const x=a%3,y=(a/3)|0,u=b%3,v=(b/3)|0;return mod(x*u+2*y*v)+3*mod(x*v+y*u);},
 add(a,b){return mod(a%3+b%3)+3*mod((a/3|0)+(b/3|0));}
};
const sqSet=new Set(Array.from({length:9},(_,a)=>F9.mul(a,a)));
let d=1;while(sqSet.has(d))d++;
const F81={
 size:81,
 mul(a,b){const x=a%9,y=(a/9)|0,u=b%9,v=(b/9)|0;return F9.add(F9.mul(x,u),F9.mul(d,F9.mul(y,v)))+9*F9.add(F9.mul(x,v),F9.mul(y,u));}
};
const digit=(z,t)=>Math.floor(z/3**t)%3;
function run(dims,schedule,signs){
 const ans=[];
 for(let w=0;w<3**(dims[0]+dims[1]);w++){
  const z=[w%3**dims[0],Math.floor(w/3**dims[0])];
  const sq=z.map((x,i)=>dims[i]===1?mod(x*x):dims[i]===2?F9.mul(x,x):F81.mul(x,x));
  let n=0n;
  for(let k=0;k<schedule.length;k++){
   const [i,j]=schedule[k];
   n+=B**BigInt(2*k)*BigInt(digit(z[i],j)+5*mod(signs[i][j]*digit(sq[i],j)));
  }
  ans.push(n);
 }
 return ans;
}
const stages=[
 [[1,1],[[0,0],[1,0]],9,2],
 [[2,1],[[0,0],[1,0],[0,1]],27,2],
 [[2,2],[[0,0],[1,0],[0,1],[1,1]],81,2],
 [[4,2],[[0,0],[1,0],[0,1],[1,1],[0,2],[0,3]],729,2]
];
let old=new Set(),oldLen=0;
for(const [dims,sched,total,cap] of stages){
 const a=run(dims,sched,[[1,-1,1,-1],[1,1]]);
 if(new Set(a).size!==total)throw Error('not injective');
 if(old.size&&JSON.stringify(a.filter(x=>x<B**BigInt(2*oldLen)).map(String).sort())!==JSON.stringify([...old].map(String).sort()))throw Error('old prefix changed');
 const m=new Map();
 for(let i=0;i<a.length;i++)for(let j=i;j<a.length;j++){
  let s=a[i]+a[j],n=(m.get(s)??0)+1;if(n>cap)throw Error('cap exceeded');m.set(s,n);
 }
 const profile=Array.from({length:sched.length+1},(_,h)=>a.filter(x=>x<B**BigInt(2*h)).length);
 if(dims[0]===4&&profile[5]!==135)throw Error('wrong plateau profile '+profile);
 console.log({dims,total,cap,profile});old=new Set(a);oldLen=sched.length;
}
