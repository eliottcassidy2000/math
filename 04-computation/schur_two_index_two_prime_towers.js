// node schur_two_index_two_prime_towers.js
const cards={
  "11": "01.+ 10+. 11++ / 10-. 11+- 01.-",
  "12": "02.+ 02.- 01.+ / 01.- 11++ 10+. / 11+- 11-+ 10-. / 12++ 12+- 11--",
  "22": "02.+ 02.- 01.+ / 01.- 11++ 10+. / 11+- 11-+ 10-. / 12++ 12+- 11-- / 12-+ 20+. 22++ / 20-. 22+- 12-- / 21++ 21+- 21-+ / 22-+ 22-- 21--",
  "02": "02.+ 02.- 01.+"
};
const need=(p,msg)=>{if(!p)throw Error(msg);};
for(const [ab,card] of Object.entries(cards)){
 const a=+ab[0],b=+ab[1],T=card.split(" / ").map(s=>s.split(" "));
 need(T.length===Math.floor((2*a+2*b+4*a*b)/3),"cardinality");
 need(new Set(T.flat()).size===3*T.length,"reused color");
 for(const [k,h,p] of [[0,a,7],[1,b,23]]){
  const g=p**h, R=new Set(Array.from({length:p-1},(_,j)=>(j+1)**2%p));
  const color=Array.from({length:h+1},()=>({"+":[],"-":[],".":[]}));
  color[0]["."].push(0);
  for(let u=1;u<g;u++){
   let j=h,x=u;while(x%p===0){x/=p;j--;}
   color[j][R.has(x%p)?"+":"-"].push(u);
  }
  for(const row of T){
   const [A,B,C]=row.map(z=>color[+z[k]][z[k+2]]), S=new Set(C);
   need(A.some(u=>B.some(v=>S.has((u+v)%g))),"no Schur lift: "+row);
  }
 }
}
