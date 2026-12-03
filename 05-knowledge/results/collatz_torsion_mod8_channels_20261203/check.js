// Node.js
const ck=(x,s)=>{if(!x)throw Error(s)},mod=(x,p)=>(x%p+p)%p;
const s1=m=>m%4===1?1:-1,s2=m=>[1,7].includes(m%8)?1:-1;
for(let m=3;m<10000;m+=2){const e=s1(m),n=(m-e)/4,y=3*n+e,i=(m-1)/2;ck((n%2===0?1:-1)===s2(m),"parity");ck([n,y].includes(mod(i*i,m))&&[n,y].includes(mod(i*(i+1),m))&&n+y===m,"center");}
const pow=(x,n,p)=>{let r=1;while(n--)r=r*x%p;return r;},chi=(x,p)=>{let a=pow(mod(x,p),(p-1)/2,p);return a===p-1?-1:a;};
const expected={7:[1,-1],11:[-1,-1],19:[-1,1],23:[1,1]};
for(const l of [3,7,11,19,23,31,43,47]){
 ck(chi(-1,l)===-1&&chi(2,l)===s2(l),"sheet swap");
 if(expected[l])ck(JSON.stringify([chi(2,l),chi(6,l)])===JSON.stringify(expected[l]),"shortcut signs");
 for(let x=0;x<l;x++)for(let e of [-1,1]){
 const z=(l+1)/2;
 ck(mod((3*x+e)*z-(3*x-e)*z,l)===mod(e,l),"gate translation");
 }
}
console.log("Odd table centers, source parities and the marked torsion gates: PASS");
