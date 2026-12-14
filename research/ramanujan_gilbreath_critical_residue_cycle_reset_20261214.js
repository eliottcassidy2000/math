const r=(()=>{
const mod=(x,q)=>(x%q+q)%q,tag=(x,q)=>Math.min(mod(x,q),mod(-x,q));
let folds=0,rows=0,means=0;
for(let q=2;q<=12;q++)for(let C of [20*q,31*q]){
 for(let k=1;k<=8;k++)for(let x=k;x<=C-k;x++){
  const bank=Array.from({length:k+1},(_,i)=>x-k+2*i);
  let actual={},theory={};
  for(let e=0;e<=C;e+=q){
   const out=[...new Set(bank.map(y=>Math.abs(y-e)))].sort((a,b)=>a-b);
   if(out.length===bank.length)continue;
   const d=[out.length-1,tag((out.at(-1)+out[0])/2,q)].join();actual[d]=(actual[d]??0)+1;folds++;
  }
  for(let d=1-k;d<k;d++)if(mod(d+tag(x,q),q)===0){
   const key=[Math.floor((k+Math.abs(d))/2),tag(Math.ceil((k+Math.abs(d))/2),q)].join();
   theory[key]=(theory[key]??0)+1;
  }
  if(Object.keys({...actual,...theory}).some(z=>actual[z]!==theory[z]))throw Error('jump');
  rows++;
 }
}
for(let q=2;q<=30;q++)for(let r=0;r<q;r++)for(let lambda of [1,2,4]){
 const f=x=>1+mod(x,q)*(q-mod(x,q))/lambda;
 if(lambda*(f(r+1)+f(r-1)-2*f(r))/2-(r===0?q*f(0):0)!==-1)throw Error('mean');
 means++;
}
return {folds,rows,means};
})();
if(r.rows!==30008||r.folds!==32836||r.means!==1392)throw Error("incomplete replay");
console.log(r);
