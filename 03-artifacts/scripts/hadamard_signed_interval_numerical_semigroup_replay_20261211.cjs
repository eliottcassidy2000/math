const assert=require("node:assert/strict");
let windowsChecked=0,polynomials=0;
const tables=[];
for(let c=2;c<=11;c++){
 const byS=new Map();
 for(let mask=0;mask<1<<(c-2);mask++){
   const t=[1,...Array.from({length:c-2},(_,i)=>(mask>>i)&1),0];
   const T=j=>j<0?0:j>=c?1:t[j];
   const s=t.map((_,n)=>+t.every((t,j)=>!t||T(j+n)));
   const f=Array.from({length:c+1},(_,j)=>T(j)-T(j-1));
   const F=f.slice().reverse(),S=s.join("");
   const direct=(a,n)=>{
      let z=0;
      for(let j=0;j<a.length+n-1;j++){z+=(a[j]||0)-(a[j-n]||0);if(z<0||z>1)return 0;}
      return 1;
   };
   for(let n=1;n<=c+1;n++){
      const expected=n>=c?1:s[n];
      assert.equal(direct(f,n),expected);assert.equal(direct(F,n),expected);
      windowsChecked+=2;
   }
   assert.equal(s.at(-1),0);
   for(let a=0;a<c;a++)for(let b=0;a+b<c;b++)if(s[a]&&s[b])assert(s[a+b]);
   for(let a=0;a<c;a++)assert(!s[a]||T(a)); 
   for(let a=0;a<c;a++)if(T(a))assert(!s[c-1-a]);
   byS.set(S,(byS.get(S)||0)+1);polynomials++;
 }
 for(const [s,n] of byS){
   const sym=[...s].every((x,i)=>x!==s[c-1-i]);
   if(sym)assert.equal(n,1);else assert(n>=2);
 }
 tables.push([c,byS.size]);
}
console.log({polynomials,windowsChecked,tables});
