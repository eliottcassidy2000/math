// node: verify each projective incidence and the predicted exact exponent.
const plans=[[4,7,2],[4,7,4],[8,11,2],[16,19,2],[16,19,4],[16,19,16]];
function check(q,f,s){
 const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=f;}return z;};
 const pow=(a,k)=>{let b=1;for(;k;k>>=1,a=mul(a,a))if(k&1)b=mul(b,a);return b;};
 const norm=a=>{const b=pow(a.find(Boolean),q-2);return a.map(x=>mul(x,b));};
 const key=a=>a.join(',');
 const points=[...Array.from({length:q*q},(_,i)=>[1,Math.floor(i/q),i%q]),...Array.from({length:q},(_,i)=>[0,1,i]),[0,0,1]];
 const D=new Map();for(let x=0;x<q;x++)for(let t=0;t<q;t++)if((x||t)&&pow(t,s)===t){const a=norm([x,pow(x,s),t]);D.set(key(a),a);}
 const tang=new Set();let g=q,min=Infinity;
 function gcd(a,b){return b?gcd(b,a%b):a}
 for(const l of points){
  const L=[...D.values()].filter(a=>!a.reduce((v,x,i)=>v^mul(x,l[i]),0));
  if(!L.length)throw Error('not blocking');min=Math.min(min,L.length);
  if(L.length===1)tang.add(key(L[0]));
  g=gcd(g,L.length-1);
 }
 if(min!==1||tang.size!==D.size||g!==s)throw Error([q,s,g]);
 return {q,s,points:D.size,exponent:q*q/g};
}
console.log(plans.map(a=>check(...a)));
