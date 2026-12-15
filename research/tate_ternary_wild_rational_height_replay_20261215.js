// Run with node. Check square-orbit precision and constructive collisions.
const mod=(x,p)=>(x%p+p)%p;
const v3=x=>{if(x===0)return Infinity;let t=0;while(x%3===0){t++;x/=3;}return t;};
let checks=0,collisions=0;
for(let n=1;n<=5;n++) {
 const N=3**n; const squares=[...new Set(Array.from({length:N},(_,a)=>a).filter(a=>a%3).map(a=>a*a%N))];
 for(let v=0;v<n;v++){
 const m=3**v,units=squares.filter(s=>mod((s-1)*m,N)===0);
 for(let w=0;w<N;w++){
  const orbit=new Set(units.map(s=>s*w%N));
  const moduli=3**Math.min(n,n-v+v3(w));
  for(let y=0;y<N;y++){
   if(orbit.has(y)!==(mod(w-y,moduli)===0))throw Error("orbit");
   checks++;
  }
 }
 }
}
for(let k=2;k<=26;k++){
 const P=3**k;let a=Math.floor(Math.sqrt(P));while(a%3===0)a--;
 let d=Math.floor(P/a);while(![2,4,5,7].includes(d%9))d--;
 const b=P-a*d;
 if(Math.min(a,b,d)<=0||[a,b,d].some(x=>x%3===0)||a*d===b||Math.max(a,b,d)>4*Math.sqrt(P))throw Error("collision");
 if(mod(a*d+b,P)!==0||mod(a*d-b,P)===0)throw Error("wrong sign");
 collisions++;
}
console.log({checks,collisions});
