const assert=require("node:assert/strict");
const mod=(a,m)=>(a%m+m)%m;
const mul=([a,b],[c,d],m)=>[mod(a*c+b*d,m),mod(a*d+b*c+b*d,m)];
const units=m=>Array.from({length:m},(_,i)=>i).filter(i=>gcd(i,m)===1);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const primeRadical=m=>[2,3,7].filter(p=>m%p===0);
function proj(v,m){return units(m).map(t=>v.map(x=>mod(t*x,m)).join(",")).sort()[0];}
function periods(m){let v=[0,1],k=1,scal=0;while(true){if(v[1]===0&&!scal)scal=k;if(v[0]===1&&v[1]===0)return [k,scal];v=mul(v,[0,1],m);k++;}}
assert.deepEqual([2,8,4,3,7,84].map(periods),[[3,3],[12,6],[6,6],[8,4],[16,8],[48,24]]);
function phases(m){
 let V=new Set();for(let a=0;a<m;a++)for(let b=0;b<m;b++)if(gcd(gcd(a,b),m)===1)V.add(proj([a,b],m));
 let seen=new Set(),cycles=[];
 for(let s of V)if(!seen.has(s)){let x=s,N=0;do{assert.ok(!seen.has(x));seen.add(x);N++;x=proj(mul(x.split(",").map(Number),[0,1],m),m);}while(x!==s);cycles.push(N);}
 return cycles;
}
assert.deepEqual([2,8,4,3,7,84].map(phases),[[3],[6,6],[6],[4],[8],Array(8).fill(24)]);
const aliases=Array.from({length:84},(_,d)=>d).filter(d=>mod((d-3)*(d-7),84)===0);
assert.equal(aliases.length,8);
const F=[1,2];while(F.at(-1)<500)F.push(F.at(-1)+F.at(-2));
for(let n=0;n<500;n++){
 let rem=n,word=[];
 for(let j=F.length-1;j>=0;j--)if(F[j]<=rem){rem-=F[j];word[j]=1;}
 let a=0,b=0;for(let j=word.length-1;j>=0;j--)[a,b]=[b+(word[j]||0),a+b];
 assert.equal(a+2*b,n);
}
console.log({aliases,clockFull:48,clockProjective:24,projectiveCycles:8});

assert.deepEqual(aliases,[3,7,21,31,45,49,63,73]);
const rail=aliases.filter(x=>x%7===0);
assert.deepEqual(rail.map(d=>(d-3)*(d-7)/84),[0,3,23,40]);
assert.deepEqual(rail.map(d=>mod(10-d,84)),[3,73,45,31]);
const L=[2,3];while(L.length<6)L.push(3*L.at(-1)-L.at(-2));
assert.deepEqual(L,[2,3,7,18,47,123]);
