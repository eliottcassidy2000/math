const check=(b)=>{if(!b)throw Error("replay");};
function kids(x){const out=[[2n*x,1]];if(x!==2n&&x%3n===2n)out.push([(2n*x-1n)/3n,2]);return out;}
const MAX=26, stack=[[1n,0,0]], a=Array(MAX+1).fill(0), b=a.slice(), seen=new Set();
while(stack.length){
 const [x,d,e]=stack.pop();check(!seen.has(x));seen.add(x);a[d]++;if(e<=MAX)b[e]++;
 if(d<MAX)for(const [y,w] of kids(x))stack.push([y,d+1,e+w]);
}
function forward(n,raw){return n%2===0?n/2:raw?3*n+1:(3*n+1)/2;}
function split(n,raw){return raw?n!==4&&n%6===4:n!==2&&n%3===2;}
function exactD(n,raw){let k=0;while(n!==1&&!split(n,raw)){n=forward(n,raw);k++;}return n===1?Infinity:k;}
function forecast(n,raw){
 if((raw?[1,2,4,8]:[1,2,4]).includes(n))return Infinity;
 if(split(n,raw))return 0;
 if(n%3===0){let k=1;while(n%2===0){n/=2;k++;}return k;}
 if(!raw)return 1;
 return n%4===2?2:1;
}
for(let n=1;n<=1e5;n++)for(const raw of [false,true])check(exactD(n,raw)===forecast(n,raw));
function root(f){let l=1,r=2;for(let i=0;i<50;i++){let m=(l+r)/2;if(f.map(t=>m**(-t)).reduce((x,y)=>x+y)>1)l=m;else r=m;}return(l+r)/2;}
console.log({a,b,seen:seen.size,lambda:root([4,5,6]),mu:root([5,6,6])});
