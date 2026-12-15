// node project11_rank_cover_scalar_reads.js
const X = Array.from({length:16}, (_,i)=>i);
const parity = n => n.toString(2).split("1").length%2 ^ 1;
const det = n => (n&1)*(n>>3&1) ^ (n>>1&1)*(n>>2&1);
const safe = (xs,C) => C.some(c=>xs.every(x=>det(x^c)===0));
let covers=0, fixed=0, adaptive=0;
for(let a=1;a<16;a++) for(let b=a+1;b<16;b++){
  const C=[0,a,b];
  if(!X.every(x=>safe([x],C))) continue;
  covers++;
  for(let d=1;d<16;d++) if(X.every(x=>safe([x,x^d],C))) fixed++;
  for(let f=1;f<16;f++){
    if([0,1].every(r=>X.some(g=>[0,1].every(s=>
      safe(X.filter(x=>parity(x&f)===r&&parity(x&g)===s),C))))) adaptive++;
  }
}
if(covers!==45||fixed||adaptive) throw Error(JSON.stringify({covers,fixed,adaptive}));
console.log({covers,fixed,adaptive});
let tests=0;
for (const p of [2,3,5,7,11,13,17,19,23,29,31]) {
  const mod=x=>(x%p+p)%p;
  for(let a=0;a<p;a++)for(let b=0;b<p;b++){
    if(!a&&!b)continue;
    for(let c=0;c<p;c++)for(let d=0;d<p;d++){
      const s=mod(a*d-b*c);
      let u=0,v=0;
      if(a){while(mod(a*v)!==s)v++;}
      else{while(mod(-b*u)!==s)u++;}
      if(u&&v||mod(a*(d-v)-b*(c-u)))throw Error("adaptive chart");
      tests++;
    }
  }
}
console.log({tests});
